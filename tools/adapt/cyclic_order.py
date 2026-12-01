"""Effect of the allocation order on the mean numbers of events of part a of
inst/validation/validate_adapt.R (FastSurvival 2.1.0, M4e).

rpact 5.0.0 (getSimulationMultiArmSurvival(simulationType = "patientWise"))
allocates the patients in a cyclic order: arms 1, 2, 3, then the control
for the allocation ratio 1 (design A1) and arms 1, 2, 3, the control, arms
1, 2, 3 for the allocation ratio 2 (design A2); after the interim analysis
the patients not yet enrolled follow the cycle (selected arm, control) or
(selected arm, control, selected arm), from the first of them. FastSurvival
(alloc.method = "permuted") gives the same group sizes in a random order,
and after the interim analysis splits the patients not yet enrolled over the
selected arm and the control by the largest remainders (a tie to the lower
group, the control) in a random order. The positions in the cycle give the
groups slightly different times under observation, so that the mean numbers
of events of a group in a stage differ by a few tenths of an event.

This script simulates designs A1 and A2 of part a with both orders and
everything else as in part a: patient i (from 1) enrolled at i / 20 months,
exponential survival with the control median 12 months and the hazard
ratios of the scenario, the dropout of A2 (hazard -log(0.95) / 12 per
month), the interim analysis at the 100th event, the selection of the arm
with the largest log-rank statistic, the patients not yet enrolled
generated again with their groups after the interim analysis, and the final
analysis at the event of the selected arm and the control that adds 100 to
their events at the interim analysis. The closed test at look 1 decides the
early stopping as in rpact (success at the bound of the O'Brien-Fleming type
alpha spending function at information 0.5, futility when each hypothesis is
in an intersection whose statistic is at most -6), for each intersection
test of the design. The means are those of part a: the events of each group
in stage 1 over all the trials, and in stage 2 over the trials that reach
look 2 (0 for the arms not selected).

The log-rank statistic, the intersection tests and the Dunnett critical
values (stats.norm and integrate.quad of scipy) are written here
independently of FastSurvival and rpact.

Run from this folder:
  python3 -B cyclic_order.py ../../inst/validation/reference > cyclic_order_output.txt
It writes adapt_cyclic_order.csv and adapt_cyclic_order_info.txt to the
given folder.
"""
import datetime
import hashlib
import itertools
import math
import os
import platform
import sys

import numpy as np
import scipy
from scipy import integrate, optimize, stats

RATE = 20.0
LAM0 = math.log(2.0) / 12.0
NSIM = 100000
ALPHA = 0.025
FUT = -6.0
SEED = 20261201
DESIGNS = {
    "A1": dict(block0=[1, 2, 3, 0], block1=["s", "c"], n_tot=480, phi=0.0, w=(1.0, 1.0),
               alloc=1.0, success="atLeastOne",
               tests=["Bonferroni", "Simes", "Sidak", "Dunnett"]),
    "A2": dict(block0=[1, 2, 3, 0, 1, 2, 3], block1=["s", "c", "s"], n_tot=490,
               phi=-math.log(0.95) / 12.0, w=(1.0, 2.0), alloc=2.0, success="all",
               tests=["Bonferroni", "Dunnett"]),
}
SCENARIOS = {"null": (1.0, 1.0, 1.0), "alt": (0.85, 0.75, 0.65)}
SUBSETS = [s for k in (1, 2, 3) for s in itertools.combinations(range(3), k)]
GROUPS = ["arm 1", "arm 2", "arm 3", "control"]
COLS = [1, 2, 3, 0]


def logrank_benefit(time, event, is_arm):
    """Log-rank statistic of arm versus control, positive when the arm has
    fewer events than expected (no ties)."""
    o = np.argsort(time, kind="mergesort")
    ev = event[o]
    arm = is_arm[o]
    n = len(time)
    n1 = np.cumsum(arm[::-1])[::-1]
    nt = np.arange(n, 0, -1)
    e1 = n1 / nt
    o1 = np.sum(arm[ev])
    ex1 = np.sum(e1[ev])
    v = np.sum((e1 * (1.0 - e1))[ev])
    return (ex1 - o1) / math.sqrt(v)


def largest_remainder(n, w):
    """Split of n by the weights w; the remaining ones to the largest
    fractional parts (ties: the lower index)."""
    w = np.asarray(w, float)
    t = n * w / w.sum()
    base = np.floor(t).astype(int)
    frac = t - base
    order = sorted(range(len(w)), key=lambda i: (-frac[i], i))
    for i in order[:n - base.sum()]:
        base[i] += 1
    return base


def max_cdf(m, k, rho):
    """P(max of k standard normal variables with correlation rho <= m)."""
    if k == 1:
        return stats.norm.cdf(m)
    a = math.sqrt(rho)
    b = math.sqrt(1.0 - rho)

    def f(x):
        return stats.norm.pdf(x) * stats.norm.cdf((m - a * x) / b) ** k

    val, _ = integrate.quad(f, -40.0, 40.0, points=[m / a], epsabs=0.0, epsrel=1e-12,
                            limit=400)
    return val


def dunnett_thresholds(rho, c1):
    """For k = 1, 2, 3: the largest statistic at which the Dunnett test of k
    hypotheses reaches the bound c1 (adjusted p-value 1 - Phi(c1)), and the
    largest statistic at which its statistic is at most FUT."""
    up = {}
    low = {}
    for k in (1, 2, 3):
        up[k] = optimize.brentq(lambda m: max_cdf(m, k, rho) - stats.norm.cdf(c1),
                                0.0, 10.0, xtol=1e-12)
        low[k] = optimize.brentq(lambda m: max_cdf(m, k, rho) - stats.norm.cdf(FUT),
                                 -12.0, 0.0, xtol=1e-12)
    return up, low


def stop_at_look1(z1, test, success, c1, dun):
    """Early stopping at look 1 under the closed test (rows: trials)."""
    nsim = z1.shape[0]
    p = stats.norm.sf(z1)
    a1 = stats.norm.sf(c1)
    p_fut = stats.norm.cdf(-FUT)
    own = {}
    fut = {}
    for s in SUBSETS:
        k = len(s)
        zs = z1[:, list(s)]
        ps = p[:, list(s)]
        if test == "Dunnett":
            zmax = zs.max(axis=1)
            own[s] = zmax >= dun[0][k]
            fut[s] = zmax <= dun[1][k]
            continue
        if test == "Bonferroni":
            pa = np.minimum(1.0, k * ps.min(axis=1))
        elif test == "Sidak":
            pa = -np.expm1(k * np.log1p(-ps.min(axis=1)))
        else:
            srt = np.sort(ps, axis=1)
            pa = np.min(k * srt / np.arange(1, k + 1), axis=1)
        own[s] = pa <= a1
        fut[s] = pa >= p_fut
    rej = np.ones((nsim, 3), bool)
    fut_h = np.zeros((nsim, 3), bool)
    for s in SUBSETS:
        for i in s:
            rej[:, i] &= own[s]
            fut_h[:, i] |= fut[s]
    success1 = rej.any(axis=1) if success == "atLeastOne" else rej.all(axis=1)
    return success1 | fut_h.all(axis=1)


def simulate(des, hr, order, rng):
    """Events of the groups (control, arm 1, arm 2, arm 3) in stages 1 and 2
    and the statistics at the interim analysis, per trial."""
    n_tot = des["n_tot"]
    phi = des["phi"]
    lam = np.array([LAM0, LAM0 * hr[0], LAM0 * hr[1], LAM0 * hr[2]])
    entry = np.arange(1, n_tot + 1) / RATE
    blk0 = des["block0"]
    blk1 = des["block1"]
    cyc0 = np.array([blk0[i % len(blk0)] for i in range(n_tot)])
    st1 = np.zeros((NSIM, 4))
    st2 = np.zeros((NSIM, 4))
    z1 = np.zeros((NSIM, 3))
    for s in range(NSIM):
        grp = cyc0.copy() if order == "rpact" else rng.permutation(cyc0)
        surv = rng.exponential(1.0 / lam[grp])
        drop = rng.exponential(1.0 / phi, n_tot) if phi > 0 else np.full(n_tot, np.inf)
        event = surv < drop
        tte = np.minimum(surv, drop)
        cal = entry + tte
        t1 = np.sort(cal[event])[99]
        ev1 = event & (cal <= t1)
        st1[s] = np.bincount(grp[ev1], minlength=4)
        enr = entry <= t1
        fu = np.minimum(tte, t1 - entry)
        for g in (1, 2, 3):
            m = enr & ((grp == g) | (grp == 0))
            z1[s, g - 1] = logrank_benefit(fu[m], ev1[m], grp[m] == g)
        sel = 1 + int(np.argmax(z1[s]))
        after = ~enr
        n_after = int(after.sum())
        if order == "rpact":
            roles = np.array([blk1[i % len(blk1)] for i in range(n_after)])
        else:
            n_c, n_s = largest_remainder(n_after, des["w"])
            roles = rng.permutation(np.array(["c"] * n_c + ["s"] * n_s))
        grp2 = grp.copy()
        grp2[after] = np.where(roles == "s", sel, 0)
        surv2 = surv.copy()
        surv2[after] = rng.exponential(1.0 / lam[grp2[after]])
        drop2 = drop.copy()
        if phi > 0:
            drop2[after] = rng.exponential(1.0 / phi, n_after)
        event2 = surv2 < drop2
        cal2 = entry + np.minimum(surv2, drop2)
        pair = event2 & ((grp2 == 0) | (grp2 == sel))
        target = int(np.sum(pair & (cal2 <= t1))) + 100
        t2 = np.sort(cal2[pair])[target - 1]
        inc = pair & (cal2 > t1) & (cal2 <= t2)
        st2[s] = np.bincount(grp2[inc], minlength=4)
    return st1, st2, z1


def summaries(st1, st2, go2):
    """Means, standard deviations and numbers of trials of the 8 quantities
    (stage 1 over all trials, stage 2 over the trials that reach look 2)."""
    out = []
    for k, (x, keep) in enumerate(((st1, np.ones(len(go2), bool)), (st2, go2))):
        for g, col in zip(GROUPS, COLS):
            v = x[keep, col]
            out.append((f"events in stage {k + 1}, {g}", v.mean(), v.std(ddof=1), len(v)))
    return out


def main():
    out_dir = sys.argv[1]
    rng = np.random.default_rng(SEED)
    a1 = 2.0 * stats.norm.sf(stats.norm.isf(ALPHA / 2.0) / math.sqrt(0.5))
    c1 = stats.norm.isf(a1)
    print(f"Simulated trials per design, scenario and order: {NSIM}")
    print(f"Bound at look 1 (O'Brien-Fleming type spending, information 0.5): {c1:.6f}")
    rows = []
    worst = 0.0
    for dname, des in DESIGNS.items():
        rho = des["alloc"] / (1.0 + des["alloc"])
        dun = dunnett_thresholds(rho, c1)
        print(f"{dname}: Dunnett correlation {rho:.4f}, statistics reaching the bound "
              + ", ".join(f"{dun[0][k]:.6f}" for k in (1, 2, 3))
              + "; statistics at most -6 below "
              + ", ".join(f"{dun[1][k]:.6f}" for k in (1, 2, 3)))
        for scen, hr in SCENARIOS.items():
            sim = {o: simulate(des, hr, o, rng) for o in ("rpact", "fastsurvival")}
            for test in des["tests"]:
                q = {}
                for o in ("rpact", "fastsurvival"):
                    st1, st2, z1 = sim[o]
                    stop = stop_at_look1(z1, test, des["success"], c1, dun)
                    q[o] = (summaries(st1, st2, ~stop), stop.mean())
                case = f"{dname} {test} {scen}"
                print(f"{case}: stop at look 1 {q['rpact'][1]:.4f} (rpact order), "
                      f"{q['fastsurvival'][1]:.4f} (FastSurvival order)")
                for (name, m_r, s_r, n_r), (_, m_f, s_f, n_f) in zip(q["rpact"][0],
                                                                       q["fastsurvival"][0]):
                    d = m_r - m_f
                    se = math.sqrt(s_r ** 2 / n_r + s_f ** 2 / n_f)
                    worst = max(worst, abs(d))
                    rows.append((case, name, float(m_r), float(s_r), n_r, float(m_f),
                                 float(s_f), n_f, float(d), float(se)))
                    print(f"  {name:26s} rpact order {m_r:8.3f}, FastSurvival order "
                          f"{m_f:8.3f}, difference {d:+.3f} (se {se:.3f})")
            sys.stdout.flush()
    print(f"Largest |difference|: {worst:.3f}")
    csv_path = os.path.join(out_dir, "adapt_cyclic_order.csv")
    with open(csv_path, "w", newline="\n") as f:
        f.write("case,quantity,rpact_order,rpact_order_sd,rpact_order_n,fs_order,fs_order_sd,"
                "fs_order_n,difference,se\n")
        for r in rows:
            f.write(f'"{r[0]}","{r[1]}",{r[2]!r},{r[3]!r},{r[4]},{r[5]!r},{r[6]!r},{r[7]},'
                    f'{r[8]!r},{r[9]!r}\n')
    with open(csv_path, "rb") as f:
        md5 = hashlib.md5(f.read()).hexdigest()
    with open(os.path.join(out_dir, "adapt_cyclic_order_info.txt"), "w", newline="\n") as f:
        f.write("Reference data of inst/validation/validate_adapt.R (E8), written by "
                "tools/adapt/cyclic_order.py of the development repository.\n")
        f.write(f"Date: {datetime.date.today().isoformat()}\n")
        f.write(f"Python {platform.python_version()}, numpy {np.__version__}, "
                f"scipy {scipy.__version__}\n")
        f.write(f"Settings: {NSIM} trials per design, scenario and order, seed {SEED} "
                "(numpy default_rng)\n")
        f.write(f"MD5 {md5} adapt_cyclic_order.csv\n")
    print(f"Written: {len(rows)} rows, MD5 {md5}")


if __name__ == "__main__":
    main()
