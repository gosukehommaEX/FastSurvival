"""Independent reference of the generation in one enrollment stream per
simulated trial (src/trial_rng.h, src/trial_algo.h; simdata_fast() with
adaptable = TRUE), written from the rules in the comments of those headers and
in ?simdata_fast: the generators, the entry times, the permuted and the simple
allocation, the subgroup cells, and the event times.

A specification is a dict (see random_spec() in trial_cases.py). trial() gives
the rows of one simulated trial in the output order (groups, then the order
of enrollment within a group) as a list of dicts.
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


def shuffle(x, g):
    for i in range(len(x) - 1, 0, -1):
        j = min(int(g.unif() * (i + 1)), i)
        x[i], x[j] = x[j], x[i]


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


def trial(sp, sim):
    N = sum(sp["n_grp"])
    G = len(sp["n_grp"])
    gp = Xoroshiro128pp(sp["seed"], sp["stream"], sim, 0)
    gt = Xoroshiro128pp(sp["seed"], sp["stream"], sim, 1)
    u = [[gp.unif() for _ in range(DRAWS)] for _ in range(N)]
    acc = [entry_time(k, u[k][0], sp["a_time"], sp["acc_cum"]) for k in range(N)]
    if sp["alloc_method"] == 0:
        grp = [g for g in range(G) for _ in range(sp["n_grp"][g])]
        shuffle(grp, gt)
    else:
        grp = []
        for k in range(N):
            g = next((g for g in range(G) if u[k][1] < sp["cum_alloc"][g]), G - 1)
            grp.append(g)
    members = [[k for k in range(N) if grp[k] == g] for g in range(G)]
    cell = [0] * N
    nc = sp["n_cell"]
    if nc > 1:
        if sp["fixed_alloc"]:
            for g in range(G):
                cnt = fixed_counts(len(members[g]), sp["cell_prob"][g])
                lab = [c for c in range(nc) for _ in range(cnt[c])]
                shuffle(lab, gt)
                for r, k in enumerate(members[g]):
                    cell[k] = lab[r]
        else:
            for k in range(N):
                cp = sp["cum_prev"][grp[k]]
                cell[k] = next((c for c in range(nc) if u[k][2] <= cp[c]), nc - 1)
    rows = []
    for g in range(G):
        for k in members[g]:
            c = cell[k]
            row = {"group": g, "cell": c, "acc": acc[k]}
            cs = sp["cells"][g][c]
            dr = invcum(rexp(u[k][7]), *cs["d"]) if sp["has_dropout"] else math.inf
            if sp["model"] == 0:
                e = rexp(u[k][3])
                sv = invcum(e, *cs["e"]) if cs["dist"] == 0 else \
                    dist_time(e, cs["dist"], cs["shape"], cs["scale"])
                tt = min(sv, dr)
                ev = 1 if (sv < dr or (sv == dr and math.isfinite(sv))) else 0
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
                ob = observe(out, dr, dr1)
                row.update(e1s=out[0], e2s=out[1], st=out[2], inter=out[3],
                           sw=out[4], dro=dr, d1=dr1, e1t=ob[0], e1e=ob[1],
                           e2t=ob[2], e2e=ob[3], e1c=acc[k] + ob[0],
                           e2c=acc[k] + ob[2])
            rows.append(row)
    return rows
