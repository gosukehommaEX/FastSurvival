"""Checks that the change of .dunnett_p() for speed (FastSurvival 2.1.0, M4f,
2026-12-02) keeps the values.

The line-by-line copy of the R code (rcode_copy.dunnett_p) is compared with
dunnett_p_all_rows() below, the copy of the code before the change (the R code
is kept in dunnett_p_all_rows.R), on random inputs: one to eight hypotheses,
allocation ratios all equal, two values, or all different, any number of
selected hypotheses per trial (also none), and thresholds of +-5, +-9 and
+-40. The matrix-vector product is the column-by-column sum of the reference
BLAS dgemv of R (each row summed over the nodes in order, whatever the other
rows), so that equal arithmetic gives bitwise equal values; the largest
difference with the matrix product of numpy is also shown.

Self-checks: a change of one unit in the last place is found, and two
changed copies of the new code (the matrices of the distinct ratios added in
another order; the matrix of the first ratio used for all hypotheses) give
different values.

Then the speed of the closed test with Dunnett intersections in Python (the
call (c) of tools/timings/time_adapt_combtest.R with 3 hypotheses, and (d)
with 5), with the numbers of evaluations of the normal distribution
function.

Run from this folder: python3 -B dunnett_same_values.py > dunnett_same_values_output.txt
"""
import math
import os
import sys
import time

import numpy as np
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rcode_copy as R  # noqa: E402

COUNT = {"logcdf": 0}


def gemv_ref(a, w):
    # reference BLAS dgemv "N": y(i) = y(i) + w(j) * A(i, j) for j = 1, ..., q
    y = np.zeros(a.shape[0])
    for j in range(a.shape[1]):
        y = y + w[j] * a[:, j]
    return y


def counted(f):
    def g(a):
        COUNT["logcdf"] += np.size(a)
        return f(a)
    return g


def dunnett_p_all_rows(c, lam, sel, gh):
    # the Python copy of R/dot-dunnett_p.R before the change (rcode_copy.py
    # of 2026-12-01, with the matrix product written as R.matvec)
    x, w = gh
    n, q = len(c), len(x)
    acc = np.zeros((n, q))
    for j in range(len(lam)):
        if not sel[:, j].any():
            continue
        s = math.sqrt(1 - lam[j] ** 2)
        arg = (c[:, None] - lam[j] * x[None, :]) / s
        acc = acc + sel[:, j][:, None] * stats.norm.logcdf(arg)
    out = R.matvec(-np.expm1(acc), w)
    low = R.matvec(np.exp(acc), w)
    big = low < 0.5
    out[big] = 1 - low[big]
    one = sel.sum(axis=1) == 1
    out[one] = stats.norm.sf(c[one])
    return out


def changed_order(c, lam, sel, gh):
    # changed copy 1: the matrices of the distinct ratios added one ratio
    # after the other (not in the order of the hypotheses)
    x, w = gh
    out = stats.norm.sf(c)
    multi = sel.sum(axis=1) != 1
    cm, sm = c[multi], sel[multi, :]
    acc = np.zeros((len(cm), len(x)))
    for u in dict.fromkeys(lam.tolist()):
        js = [j for j in range(len(lam)) if lam[j] == u and sm[:, j].any()]
        if not js:
            continue
        s = math.sqrt(1 - u ** 2)
        lp = stats.norm.logcdf((cm[:, None] - u * x[None, :]) / s)
        acc = acc + sm[:, js].sum(axis=1)[:, None] * lp
    low = R.matvec(np.exp(acc), w)
    res = 1 - low
    small = low >= 0.5
    res[small] = R.matvec(-np.expm1(acc[small, :]), w)
    out[multi] = res
    return out


def changed_first_ratio(c, lam, sel, gh):
    # changed copy 2: the matrix of the first ratio used for all hypotheses
    return R.dunnett_p(c, np.full(len(lam), lam[0]), sel, gh)


def random_case(rng, rep):
    m = int(rng.integers(1, 9))
    n = int(rng.integers(1, 200))
    kind = ("equal", "two", "different")[rep % 3]
    if kind == "equal":
        lam = np.full(m, math.sqrt(0.5))
    elif kind == "two":
        r = rng.choice([1.0, 2.0], m)
        lam = np.sqrt(r / (1 + r))
    else:
        r = rng.uniform(0.3, 3.0, m)
        lam = np.sqrt(r / (1 + r))
    sel = rng.random((n, m)) < rng.uniform(0.2, 0.9)
    none = sel.sum(axis=1) == 0
    keep_none = rng.random(n) < 0.05
    sel[none & ~keep_none, int(rng.integers(m))] = True
    if rep % 5 == 0:
        sel[:, int(rng.integers(m))] = True
    c = rng.normal(0, 2.5, n)
    ext = rng.random(n) < 0.1
    c[ext] = rng.choice([-40.0, -9.0, -5.0, 5.0, 9.0, 40.0], int(ext.sum()))
    return kind, c, lam, sel


def bench_data(m, nsim=10000, seed=1):
    rng = np.random.default_rng(seed)
    ev = [150.0, 300.0]
    deltas = np.linspace(0.0, 0.3, m)
    z = np.zeros((nsim, m, 2))
    for i, delta in enumerate(deltas):
        z1 = rng.normal(delta * math.sqrt(ev[0]) / 2, 1, nsim)
        z2 = (math.sqrt(ev[0]) * z1 + math.sqrt(ev[1] - ev[0]) *
              rng.normal(delta * math.sqrt(ev[1] - ev[0]) / 2, 1, nsim)) / math.sqrt(ev[1])
        z[:, i, 0], z[:, i, 1] = z1, z2
    d = np.broadcast_to(np.array(ev), (nsim, m, 2)).copy()
    sel = np.ones((nsim, m, 2), bool)
    keep = np.zeros((nsim, m), bool)
    keep[np.arange(nsim), z[:, :, 0].argmax(axis=1)] = True
    sel[:, :, 1] = keep
    return z, d, sel


def main():
    gh = R.gauss_hermite(128)
    rng = np.random.default_rng(20261202)
    n_cases = 600
    equal = {"equal": [0, 0], "two": [0, 0], "different": [0, 0]}
    found = {"one ulp": False, "order": 0, "first ratio": 0}
    worst_blas = 0.0
    n_rows = n_none = 0
    for rep in range(n_cases):
        kind, c, lam, sel = random_case(rng, rep)
        n_rows += len(c)
        n_none += int((sel.sum(axis=1) == 0).sum())
        R.matvec = gemv_ref
        a = dunnett_p_all_rows(c, lam, sel, gh)
        b = R.dunnett_p(c, lam, sel, gh)
        equal[kind][0] += 1
        equal[kind][1] += int(np.array_equal(a, b))
        if rep == 0:
            b1 = b.copy()
            b1[0] = np.nextafter(b1[0], 2.0)
            found["one ulp"] = not np.array_equal(a, b1)
        found["order"] += int(not np.array_equal(a, changed_order(c, lam, sel, gh)))
        found["first ratio"] += int(not np.array_equal(a, changed_first_ratio(c, lam, sel, gh)))
        R.matvec = lambda x, w: x @ w
        worst_blas = max(worst_blas, float(np.max(np.abs(dunnett_p_all_rows(c, lam, sel, gh) -
                                                         R.dunnett_p(c, lam, sel, gh)))))
    print(f"Random cases: {n_cases} ({n_rows} trials, {n_none} of them without a selected "
          "hypothesis)")
    ok = True
    for kind, (n, e) in equal.items():
        print(f"  ratios {kind}: bitwise equal in {e} of {n} cases")
        ok = ok and e == n
    print(f"  with the matrix product of numpy: largest absolute difference {worst_blas:.3e}")
    print("Self-checks:")
    print(f"  a change of one unit in the last place is found: {found['one ulp']}")
    print(f"  changed copy 1 (ratios added in another order) differs in {found['order']} cases")
    print(f"  changed copy 2 (first ratio for all hypotheses) differs in "
          f"{found['first ratio']} cases")
    ok = ok and found["one ulp"] and found["order"] > 0 and found["first ratio"] > 0
    print(f"RESULT: {'PASS' if ok else 'FAIL'}")

    print()
    print("Speed in Python (numpy matrix product): closed test with Dunnett intersections,")
    print("10000 trials, two looks, the hypothesis with the largest statistic at look 1")
    print("selected for look 2, equal allocation ratios (minimum and median of 3 runs)")
    w = np.sqrt(np.diff([0.0, 150.0, 300.0]))
    upper = [2.96259, 1.96869]
    R.matvec = lambda x, w: x @ w
    logcdf0 = stats.norm.logcdf
    for m in (3, 5):
        z, d, sel = bench_data(m)
        res = {}
        for name, f in (("before", dunnett_p_all_rows), ("after", R.dunnett_p)):
            saved = R.dunnett_p
            R.dunnett_p = f
            t = []
            for _ in range(3):
                COUNT["logcdf"] = 0
                stats.norm.logcdf = counted(logcdf0)
                t0 = time.perf_counter()
                out = R.combtest(z, d, w, upper, sel, "dunnett", [1.0])
                t.append(time.perf_counter() - t0)
                stats.norm.logcdf = logcdf0
            R.dunnett_p = saved
            res[name] = out
            print(f"  {m} hypotheses, {name:6s}: {min(t):6.2f} s (median {sorted(t)[1]:.2f}), "
                  f"normal distribution function {COUNT['logcdf']:,}")
        same = np.array_equal(res["before"][0], res["after"][0])
        diff = float(np.nanmax(np.abs(res["before"][1] - res["after"][1])))
        print(f"    same rejections: {same}; largest difference of the p-values {diff:.1e}")


if __name__ == "__main__":
    main()
