"""Effect of the order of allocation on the analysis times of the alternative
scenario of bench_adapt.R, for the article on FastSurvival for the Journal of
Statistical Software.

rpact 5.0.0 (getSimulationMultiArmSurvival(simulationType = "patientWise"))
allocates the patients in a cyclic order: arms 1, 2, 3, then the control;
after the interim analysis the patients not yet enrolled follow the cycle
(selected arm, control) from the first of them. FastSurvival
(alloc.method = "permuted") gives the same group sizes in a random order,
and after the interim analysis splits the patients not yet enrolled over the
selected arm and the control in a random order (an odd patient goes to the
control). The orders are those of tools/adapt/cyclic_order.py of the
development repository (E8 of inst/validation/explained.csv).

This script simulates the alternative scenario of bench_adapt.R with both
orders and everything else the same: 120 patients per group planned (480 in
total) enrolled at 20 per month, exponential event times with the control
median 12 months and the hazard ratios 0.85, 0.75 and 0.65, no dropout, the
interim analysis at the 100th event, the selection of the arm with the
largest log-rank statistic against the control, the patients not yet
enrolled allocated to the selected arm and the control, and the final
analysis at the event of these two groups that adds 100 to their events at
the interim analysis. Both orders use the same entry times
((k - 1 + u) / 20 for the kth patient, u uniform) and the same unit
exponential variable for each place in the enrollment order (common random
numbers), so that the difference of the mean analysis times between the
orders is estimated with a small standard error. The log-rank statistic is
written here independently of FastSurvival and rpact.

Output (tools/jss/output/): bench_adapt_order.csv (mean analysis times and
selection probabilities for both orders, and the differences cyclic minus
permuted with their standard errors) and bench_adapt_order_info.txt.

Run from the package root:
  python3 -I tools/jss/data/bench_adapt_order.py
  python3 -I tools/jss/data/bench_adapt_order.py --selftest
"""
import os
import platform
import sys
import time

import numpy as np

RATE, N_GRP, N_TOT, D1, D_INC = 20.0, 120, 480, 100, 100
LAM0 = np.log(2) / 12
HR = np.array([1.0, 0.85, 0.75, 0.65])  # control, arms 1 to 3
NSIM, BATCH, SEED = 400000, 5000, 20261220
CYCLE = np.array([1, 2, 3, 0])          # rpact: arms 1, 2, 3, then the control


def logrank_z(entry, e, grp, lam, c, j):
    """Log-rank statistic of arm j against the control at the calendar times
    c (one per trial), negative when arm j has fewer events than expected."""
    inpair = ((grp == 0) | (grp == j)) & (entry <= c[:, None])
    t_ev = e / lam[grp]
    fu = c[:, None] - entry
    obs = np.where(inpair, np.minimum(t_ev, fu), np.inf)
    ev = inpair & (t_ev <= fu)
    o = np.argsort(obs, axis=1)
    obs_s = np.take_along_axis(obs, o, 1)
    valid = np.isfinite(obs_s)
    ev_s = np.take_along_axis(ev, o, 1)
    trt_s = np.take_along_axis(grp == j, o, 1) & valid
    n_risk = valid[:, ::-1].cumsum(1)[:, ::-1]
    n1_risk = trt_s[:, ::-1].cumsum(1)[:, ::-1]
    p1 = np.where(n_risk > 0, n1_risk / np.maximum(n_risk, 1), 0.0)
    o_e = (ev_s & trt_s).sum(1) - (ev_s * p1).sum(1)
    v = (ev_s * p1 * (1 - p1)).sum(1)
    return o_e / np.sqrt(v)


def one_batch(rng, nsim, orders, lam=LAM0 * HR, cycle=CYCLE):
    """Analysis times and selected arms of nsim trials for each order."""
    k = np.arange(N_TOT)
    entry = (k[None, :] + rng.random((nsim, N_TOT))) / RATE
    e = rng.exponential(size=(nsim, N_TOT))
    perm = np.argsort(rng.random((nsim, N_TOT)), axis=1) // N_GRP
    u2 = rng.random((nsim, N_TOT))
    out = {}
    for order in orders:
        if order == "cyclic":
            grp = np.broadcast_to(cycle[k % len(cycle)], (nsim, N_TOT)).copy()
        else:
            grp = perm
        c1 = np.sort(entry + e / lam[grp], axis=1)[:, D1 - 1]
        z = np.stack([logrank_z(entry, e, grp, lam, c1, j) for j in (1, 2, 3)],
                     axis=1)
        best = np.argmin(z, axis=1) + 1
        later = entry > c1[:, None]
        if order == "cyclic":
            idx = np.cumsum(later, axis=1) - 1
            g2 = np.where(idx % 2 == 0, best[:, None], 0)
        else:
            m = later.sum(1)
            rank = np.argsort(np.argsort(np.where(later, u2, np.inf), axis=1),
                              axis=1)
            g2 = np.where(rank < (m // 2)[:, None], best[:, None], 0)
        grp2 = np.where(later, g2, grp)
        cal2 = entry + e / lam[grp2]
        pair = (grp2 == 0) | (grp2 == best[:, None])
        e1 = (pair & (cal2 <= c1[:, None])).sum(1)
        c2 = np.sort(np.where(pair, cal2, np.inf), axis=1)[
            np.arange(nsim), e1 + D_INC - 1]
        out[order] = (c1, c2, best)
    return out


def simulate(nsim, seed, orders=("permuted", "cyclic"), **kw):
    rng = np.random.default_rng(seed)
    parts = [one_batch(rng, BATCH, orders, **kw) for _ in range(nsim // BATCH)]
    return {o: [np.concatenate([p[o][i] for p in parts]) for i in range(3)]
            for o in orders}


def table(res):
    rows = []
    a, b = res["permuted"], res["cyclic"]
    for name, i in (("analysis time 1", 0), ("analysis time 2", 1)):
        d = b[i] - a[i]
        rows.append((name, a[i].mean(), b[i].mean(), d.mean(),
                     d.std(ddof=1) / np.sqrt(d.size), d.size))
    for j in (1, 2, 3):
        d = (b[2] == j).astype(float) - (a[2] == j)
        rows.append((f"selected H{j}", (a[2] == j).mean(), (b[2] == j).mean(),
                     d.mean(), d.std(ddof=1) / np.sqrt(d.size), d.size))
    return rows


def selftest():
    ok = True
    # 1. The same order twice gives a difference of exactly zero.
    r = simulate(2 * BATCH, 1, orders=("permuted", "cyclic"))
    r["cyclic"] = r["permuted"]
    ok &= all(row[3] == 0 for row in table(r))
    # 2. Cycles of 10 patients per group with the control first: the control
    #    is followed longer, and the final analysis comes earlier than with
    #    the permuted order.
    r = simulate(2 * BATCH, 2, cycle=np.repeat([0, 1, 2, 3], 10))
    t2 = table(r)[1]
    ok &= t2[3] < -3 * t2[4]
    # 3. The same with the control last delays the final analysis.
    r = simulate(2 * BATCH, 3, cycle=np.repeat([1, 2, 3, 0], 10))
    t2 = table(r)[1]
    ok &= t2[3] > 3 * t2[4]
    print("Self-test:", "OK" if ok else "FAILED")
    return ok


def main():
    if "--selftest" in sys.argv:
        sys.exit(0 if selftest() else 1)
    out_dir = os.path.join("tools", "jss", "output")
    if not os.path.isdir(out_dir):
        sys.exit("Run the script from the package root.")
    t0 = time.time()
    rows = table(simulate(NSIM, SEED))
    elapsed = time.time() - t0
    with open(os.path.join(out_dir, "bench_adapt_order.csv"), "w",
              newline="\n") as f:
        f.write('"quantity","permuted","cyclic","difference","se","n"\n')
        for q, a, b, d, se, n in rows:
            f.write(f'"{q}",{float(a)!r},{float(b)!r},{float(d)!r},'
                    f'{float(se)!r},{n}\n')
    with open(os.path.join(out_dir, "bench_adapt_order_info.txt"), "w",
              newline="\n") as f:
        f.write(f"Trials per order {NSIM} in batches of {BATCH}, seed {SEED} "
                f"(numpy.random.default_rng)\n")
        f.write(f"Elapsed seconds {elapsed:.1f}\n")
        f.write(f"Python {platform.python_version()}, numpy {np.__version__}, "
                f"{platform.platform()}\n")
    for q, a, b, d, se, n in rows:
        print(f"{q:16s} permuted {a:9.4f} cyclic {b:9.4f} "
              f"cyclic - permuted {d:+.4f} (se {se:.4f})")


if __name__ == "__main__":
    main()
