"""Independent reference of the generation in one enrollment stream per
simulated trial (src/trial_rng.h, src/trial_algo.h; simdata_fast() with
adaptable = TRUE, and adapt_fast()), written from the rules in the comments of
those headers and in ?simdata_fast: the generator, the entry times, the
permuted and the simple allocation, the subgroup cells, the event times and
the dropout times (the piecewise exponential or, added in 2.1.0, the
distribution of d.dist), and the stages that change a trial after an interim
analysis.

A specification is a dict (see random_spec() in trial_cases.py). trial() gives
the rows of one simulated trial in the output order (groups, then the order
of enrollment within a group) as a list of dicts, or the tuple
("error", stage, code) when a stage cannot be applied to the trial.

The accrual of a stage is written here as a chain of functions (each stage
calls the inverse of the accrual of the stage before it), and in the header as
one piecewise linear function, so that the two are written differently.
"""
import math

from scipy.special import ndtri_exp

from idsubject_reference import invcum, subject, observe

M64 = (1 << 64) - 1
DRAWS = 16


def splitmix64(state):
    """One step of splitmix64: returns (new state, output)."""
    state = (state + 0x9E3779B97F4A7C15) & M64
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return state, z ^ (z >> 31)


def mix(h, v):
    return splitmix64((h ^ v) & M64)[1]


def rotl(x, k):
    return ((x << k) | (x >> (64 - k))) & M64


class Xoroshiro128pp:
    def __init__(self, seed, stream, sim, purpose):
        h = mix(0x46617374537276, seed & M64)
        h = mix(h, stream & M64)
        h = mix(h, sim)
        h = mix(h, purpose)
        x, self.s0 = splitmix64(h)
        x, self.s1 = splitmix64(x)
        if self.s0 == 0 and self.s1 == 0:
            self.s1 = 1

    def next(self):
        a, b = self.s0, self.s1
        r = (rotl((a + b) & M64, 17) + a) & M64
        b ^= a
        self.s0 = rotl(a, 49) ^ b ^ ((b << 21) & M64)
        self.s1 = rotl(b, 28)
        return r

    def unif(self):
        return (self.next() >> 11) * (1.0 / 9007199254740992.0)


def rexp(u):
    return -math.log1p(-u)


def entry_time(k, u, a_time, acc_cum):
    """A^{-1}(k + u) for the piecewise linear A through (a_time, acc_cum)."""
    x = k + u
    n_int = len(a_time) - 1
    i = 0
    while i < n_int - 1 and x >= acc_cum[i + 1]:
        i += 1
    t = a_time[i] + (x - acc_cum[i]) / (acc_cum[i + 1] - acc_cum[i]) * \
        (a_time[i + 1] - a_time[i])
    return min(t, a_time[n_int])


def fixed_counts(m, p):
    base = [int(math.floor(m * q + 1e-8)) for q in p]
    rem = m - sum(base)
    for c in range(len(p)):
        if rem <= 0:
            break
        base[c] += 1
        rem -= 1
    return base


def dist_time(e, dist, shape, scale):
    if dist == 1:
        return scale * e ** (1.0 / shape)
    if dist == 2:
        z = -float(ndtri_exp(-e))       # log P(Z > z) = -e
        return scale * math.exp(shape * z)
    return scale * math.expm1(e) ** (1.0 / shape)


def rank_split(keys, counts):
    """Labels 0, 1, ... in the order of the keys: the counts[0] smallest keys
    get label 0, the next counts[1] label 1, and so on (ties by position)."""
    order = sorted(range(len(keys)), key=lambda i: (keys[i], i))
    lab = [0] * len(keys)
    pos = 0
    for j, n in enumerate(counts):
        for i in order[pos:pos + n]:
            lab[i] = j
        pos += n
    return lab


def largest_remainder(n, w):
    """accrual_cell_counts() of R: floor of n w / sum(w), the rest one each to
    the largest fractional parts (ties: the lower index first)."""
    tot = sum(w)
    target = [n * x / tot for x in w]
    base = [int(math.floor(t)) for t in target]
    rem = n - sum(base)
    order = sorted(range(len(w)), key=lambda i: (-(target[i] - base[i]), i))
    for i in order[:rem]:
        base[i] += 1
    return base


class Accrual0:
    """The accrual of the call: A through (a_time, acc_cum), continued after
    its end with the slope of its last interval."""

    def __init__(self, a_time, acc_cum):
        self.a, self.x = a_time, acc_cum
        self.slope = (acc_cum[-1] - acc_cum[-2]) / (a_time[-1] - a_time[-2])
        self.n = acc_cum[-1]
        self.t_n = a_time[-1]

    def fwd(self, t):
        if t >= self.a[-1]:
            return self.x[-1] + self.slope * (t - self.a[-1])
        i = max(j for j in range(len(self.a) - 1) if self.a[j] <= t)
        return self.x[i] + (t - self.a[i]) * (self.x[i + 1] - self.x[i]) / \
            (self.a[i + 1] - self.a[i])

    def inv(self, x):
        if x >= self.x[-1]:
            return self.a[-1] + (x - self.x[-1]) / self.slope
        i = max(j for j in range(len(self.x) - 1) if self.x[j] <= x and
                self.x[j + 1] > self.x[j])
        return self.a[i] + (x - self.x[i]) / (self.x[i + 1] - self.x[i]) * \
            (self.a[i + 1] - self.a[i])


class AccrualStage:
    """The accrual of a stage with cutoff c: the accrual before it up to c,
    then the rate a_rate from c, or, without a_rate, the accrual before it
    (which goes on with its last slope after its last patient); when all its
    patients were enrolled by c, the accrual starts again at c."""

    def __init__(self, prev, c, a_rate, n_prev, n_new):
        self.prev, self.c = prev, c
        self.restart = c >= prev.inv(n_prev)
        self.xc = float(n_prev) if self.restart else prev.fwd(c)
        self.rate = a_rate
        self.slope = a_rate if a_rate is not None else prev.slope
        self.n = n_new

    def fwd(self, t):
        if t <= self.c:
            return min(self.prev.fwd(t), self.xc) if self.restart else \
                self.prev.fwd(t)
        if self.rate is None and not self.restart:
            return self.prev.fwd(t)
        return self.xc + self.slope * (t - self.c)

    def inv(self, x):
        if x <= self.xc:
            return self.prev.inv(x)
        if self.rate is None and not self.restart:
            return self.prev.inv(x)
        return self.c + (x - self.xc) / self.slope


def cum_of(p):
    """Cumulative probabilities of the weights p; 1 from the last positive
    weight on, so that no weight 0 at the end can be drawn."""
    tot = sum(p)
    out, acc = [], 0.0
    for x in p:
        acc += x
        out.append(acc / tot)
    last = max(i for i in range(len(p)) if p[i] > 0)
    for i in range(last, len(p)):
        out[i] = 1.0
    return out


def first_at_or_above(u, cum):
    """The first index c with u <= cum[c] (the last index if none)."""
    return next((c for c in range(len(cum)) if u <= cum[c]), len(cum) - 1)


def trial(sp, sim):
    G = len(sp["n_grp"])
    N = sum(sp["n_grp"])
    gp = Xoroshiro128pp(sp["seed"], sp["stream"], sim, 0)
    u = []

    def draws(n):
        while len(u) < n:
            u.append([gp.unif() for _ in range(DRAWS)])

    draws(N)
    acc = [entry_time(k, u[k][0], sp["a_time"], sp["acc_cum"]) for k in range(N)]
    nc = sp["n_cell"]
    # Stage 0: the groups, the cells, and the specifications of the call.
    if sp["alloc_method"] == 0:
        grp = rank_split([u[k][1] for k in range(N)], sp["n_grp"])
    else:
        grp = [next((g for g in range(G) if u[k][1] < sp["cum_alloc"][g]), G - 1)
               for k in range(N)]
    cell = [0] * N
    if nc > 1:
        if sp["fixed_alloc"]:
            for g in range(G):
                mem = [k for k in range(N) if grp[k] == g]
                lab = rank_split([u[k][2] for k in mem],
                                 fixed_counts(len(mem), sp["cell_prob"][g]))
                for k, c in zip(mem, lab):
                    cell[k] = c
        else:
            for k in range(N):
                cell[k] = first_at_or_above(u[k][2], sp["cum_prev"][grp[k]])
    spec_of = [sp["cells"]] * N        # the cell specifications of each patient
    stage = [0] * N
    stop_at = [math.inf] * N
    plan_n = list(sp["n_grp"])         # planned group sizes (permuted)
    p_old = [sp["cum_alloc"][0]] + [sp["cum_alloc"][g] - sp["cum_alloc"][g - 1]
                                    for g in range(1, G)]
    accrual = Accrual0(sp["a_time"], sp["acc_cum"])
    last_c = -math.inf
    for si, st in enumerate(sp.get("stages", []), start=1):
        c = st["cutoff"][sim]
        if c is None:
            continue
        if not c > last_c:
            return ("error", si, 3)
        Gs = st["n_groups"]
        kc = sum(1 for k in range(N) if acc[k] <= c)
        cont = st["arms"][sim]
        e = [sum(1 for k in range(kc) if grp[k] == g) for g in range(Gs)]
        plan_n = plan_n + [0] * (Gs - len(plan_n))
        p_old = p_old + [0.0] * (Gs - len(p_old))
        alloc = st["alloc"][sim]
        if sp["alloc_method"] == 0:
            if st["target_mode"] == 0:
                tgt = [plan_n[g] if cont[g] else e[g] for g in range(Gs)]
            elif st["target_mode"] == 1:
                r_tot = st["total"][sim] - kc
                if r_tot < 0:
                    return ("error", si, 2)
                w = [alloc[g] if cont[g] else 0.0 for g in range(Gs)]
                rem = largest_remainder(r_tot, w)
                tgt = [e[g] + rem[g] for g in range(Gs)]
            else:
                tgt = [st["n_arm"][sim][g] if cont[g] else e[g] for g in range(Gs)]
            rem = [tgt[g] - e[g] for g in range(Gs)]
            if min(rem) < 0:
                return ("error", si, 1)
            n_new = kc + sum(rem)
            plan_n = tgt
        else:
            if st["target_mode"] == 0:
                share = sum(p_old[g] for g in range(Gs) if cont[g])
                n_new = kc + int(math.floor((N - kc) * share + 0.5))
            else:
                n_new = st["total"][sim]
                if n_new < kc:
                    return ("error", si, 2)
            w = [alloc[g] if cont[g] else 0.0 for g in range(Gs)]
            p_old = [x / sum(w) for x in w]
        a_rate = st["a_rate"][sim]
        accrual = AccrualStage(accrual, c, a_rate, N, n_new)
        draws(n_new)
        # The patients after the cutoff.
        new = list(range(kc, n_new))
        acc = acc[:kc] + [accrual.inv(k + u[k][0]) for k in new]
        if sp["alloc_method"] == 0:
            lab = rank_split([u[k][1] for k in new], rem)
        else:
            cw = cum_of([alloc[g] if cont[g] else 0.0 for g in range(Gs)])
            last = max(g for g in range(Gs) if cont[g])
            lab = [next((g for g in range(Gs) if u[k][1] < cw[g]), last)
                   for k in new]
        grp = grp[:kc] + lab
        ok = st["cells"][sim]
        cell = cell[:kc] + [0] * len(new)
        if nc > 1:
            allowed = [cc for cc in range(nc) if ok[cc]]
            for g in range(Gs):
                pr = st["cell_prob"][g]
                if sp["fixed_alloc"]:
                    mem_new = [k for k in new if grp[k] == g]
                    if not mem_new:
                        continue
                    pre = [k for k in range(kc) if grp[k] == g]
                    e_dis = sum(1 for k in pre if not ok[cell[k]])
                    m_fin = len(pre) + len(mem_new)
                    q = [pr[cc] for cc in allowed]
                    if len(allowed) < nc:
                        q = [x / sum(q) for x in q]
                    fin = fixed_counts(m_fin - e_dis, q)
                    need = []
                    for j, cc in enumerate(allowed):
                        have = sum(1 for k in pre if cell[k] == cc)
                        need.append(fin[j] - have)
                    if min(need) < 0:
                        return ("error", si, 4)
                    labs = rank_split([u[k][2] for k in mem_new], need)
                    for k, j in zip(mem_new, labs):
                        cell[k] = allowed[j]
                else:
                    if len(allowed) == nc:
                        cp = st["cum_prev"][g]
                    else:
                        cp = cum_of([pr[cc] if ok[cc] else 0.0 for cc in range(nc)])
                    for k in new:
                        if grp[k] == g:
                            cell[k] = first_at_or_above(u[k][2], cp)
        spec_of = spec_of[:kc] + [st["cells_spec"]] * len(new)
        stage = stage[:kc] + [si] * len(new)
        stop_at = stop_at[:kc] + [math.inf] * len(new)
        for k in range(kc):
            if st["stop"][sim][grp[k]]:
                stop_at[k] = min(stop_at[k], c)
        N, last_c = n_new, c
        G = max(G, Gs)
    rows = []
    for g in range(G):
        for k in [k for k in range(N) if grp[k] == g]:
            c = cell[k]
            row = {"group": g, "cell": c, "acc": acc[k], "stage": stage[k]}
            cs = spec_of[k][g][c]
            # Dropout from draw 7: the piecewise exponential, or the
            # distribution d_dist (d.dist) with survival function exp(-e)
            if not sp["has_dropout"]:
                dr = math.inf
            elif cs.get("d_dist", 0) == 0:
                dr = invcum(rexp(u[k][7]), *cs["d"])
            else:
                dr = dist_time(rexp(u[k][7]), cs["d_dist"], cs["d_shape"], cs["d_scale"])
            a_stop = stop_at[k] - acc[k]
            if sp["model"] == 0:
                e = rexp(u[k][3])
                sv = invcum(e, *cs["e"]) if cs["dist"] == 0 else \
                    dist_time(e, cs["dist"], cs["shape"], cs["scale"])
                tt = min(sv, dr)
                ev = 1 if (sv < dr or (sv == dr and math.isfinite(sv))) else 0
                if tt > a_stop:
                    tt, ev = a_stop, 0
                row.update(surv=sv, dro=dr, tte=tt, evt=ev, cal=acc[k] + tt)
            else:
                d = {"e01": rexp(u[k][3]), "e02": rexp(u[k][4]), "u_sw": u[k][5],
                     "e_osp": rexp(u[k][6]), "dr": dr,
                     "e_a": rexp(u[k][8]), "e_b": rexp(u[k][9]),
                     "e_c": rexp(u[k][10]), "e_d": rexp(u[k][11]),
                     "e_e": rexp(u[k][12]), "e_f": rexp(u[k][13]),
                     "o": max(sp["switch_start"] - acc[k], 0.0)
                     if sp["switch_start"] > 0 else 0.0}
                dr1 = invcum(rexp(u[k][14]), *cs["d1"]) if cs["has_d1"] else math.inf
                out = subject(cs, d)
                ob = list(observe(out, dr, dr1))
                if ob[0] > a_stop:
                    ob[0], ob[1] = a_stop, 0
                if ob[2] > a_stop:
                    ob[2], ob[3] = a_stop, 0
                row.update(e1s=out[0], e2s=out[1], st=out[2], inter=out[3],
                           sw=out[4], dro=dr, d1=dr1, e1t=ob[0], e1e=ob[1],
                           e2t=ob[2], e2e=ob[3], e1c=acc[k] + ob[0],
                           e2c=acc[k] + ob[2])
            rows.append(row)
    return rows
