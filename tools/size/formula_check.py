"""Checks made in Python before R could be run (FastSurvival 2.1.0, M5):
(1) the formula of eventtime_fast() (the ceiling(d * nsim)-th smallest event
time of all trials together, and the ceiling(d)-th event of each trial),
copied from R/eventtime_fast.R, gives the expected values of
test_expected_output.txt, which were found by counting; (2) the search of
.size_solve(), copied line by line from R/dot-size_solve.R, returns the
smallest whole number, or a value within the tolerance, at which a monotone
condition holds, and the status at the ends of the range, in random cases.

Run from this folder: python3 -B formula_check.py > formula_check_output.txt
"""
import math
import os
import random

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
L = {}
for line in open(os.path.join(HERE, "test_expected_output.txt")).read().splitlines():
    k, v = line.split(": ", 1)
    L[k] = [None if x == "NA" else float(x) for x in v.split()]
sim, acc, tte, ev, grp = (np.array(L["data." + k]) for k in
                          ["sim", "accrual_time", "tte", "event", "group"])


def eventtime(events, subset):
    use = (ev == 1) & subset
    times = np.sort(acc[use] + tte[use])
    nsim = len(np.unique(sim))
    out = []
    for d in events:
        j = math.ceil(round(d * nsim, 6))
        t = times[j - 1] if j <= len(times) else None
        k = math.ceil(round(d, 8))
        per = []
        for s in np.unique(sim):
            c = np.sort(acc[use & (sim == s)] + tte[use & (sim == s)])
            if len(c) >= k:
                per.append(c[k - 1])
        out.append((t, len(per) / nsim, float(np.mean(per)) if per else None))
    return out


ok_all = True
for name, sub in (("case1", np.ones(len(sim), bool)), ("case2", grp == 1)):
    r = eventtime(L[name + ".events"], sub)
    ok = all((a[0] == b or (a[0] is None and b is None)) and abs(a[1] - c) < 1e-15 and
             (a[2] is None or abs(a[2] - m) < 1e-12)
             for a, b, c, m in zip(r, L[name + ".time"], L[name + ".reached"],
                                   L[name + ".mean"]))
    print(f"(1) {name}: formula of eventtime_fast() gives the expected values: {ok}")
    ok_all = ok_all and ok


def size_solve(ok, start, lower, upper, integer, rel_tol=1e-3, grow=2):
    x = min(max(start, lower), upper)
    if ok(x):
        hi = x
        while True:
            if hi <= lower:
                return hi, "lower"
            lo = (max(lower, min(hi - 1, math.floor(hi / grow))) if integer
                  else max(lower, hi / grow))
            if not ok(lo):
                break
            hi = lo
    else:
        lo = x
        while True:
            if lo >= upper:
                return float("nan"), "upper"
            hi = (min(upper, max(lo + 1, math.ceil(lo * grow))) if integer
                  else min(upper, lo * grow))
            if ok(hi):
                break
            lo = hi
    tol = rel_tol * (hi - lo)
    while (integer and hi - lo > 1) or ((not integer) and hi - lo > tol):
        mid = (lo + hi) // 2 if integer else (lo + hi) / 2
        if ok(mid):
            hi = mid
        else:
            lo = mid
    return hi, "ok"


random.seed(1)
bad = 0
for _ in range(20000):
    lower = random.randint(1, 50)
    upper = lower + random.randint(0, 3000)
    thr = random.randint(lower - 5, upper + 5)
    start = random.randint(lower - 10, upper + 10)
    v, st = size_solve(lambda x: x >= thr, start, lower, upper, True,
                       grow=random.choice([2, 1.1]))
    exp = "lower" if thr <= lower else ("upper" if thr > upper else "ok")
    if st != exp or (st == "ok" and v != thr) or (st == "lower" and v != lower):
        bad += 1
print(f"(2) whole numbers: 20000 random cases, wrong results: {bad}")
ok_all = ok_all and bad == 0
bad = 0
for _ in range(20000):
    lower = random.uniform(0.01, 5)
    upper = lower * random.uniform(1, 2000)
    thr = random.uniform(lower * 0.5, upper * 1.2)
    start = random.uniform(lower, upper)
    v, st = size_solve(lambda x: x >= thr, start, lower, upper, False,
                       grow=random.choice([2, 1.1]))
    exp = "lower" if thr <= lower else ("upper" if thr > upper else "ok")
    if st != exp or (st == "ok" and not (thr <= v <= thr + 1e-3 * (upper - lower) + 1e-12)):
        bad += 1
print(f"(2) real numbers: 20000 random cases, wrong results: {bad}")
ok_all = ok_all and bad == 0
# self-check: a wrong search (returning the lower end of the final bracket)
# is found
v, st = size_solve(lambda x: x >= 37, 100, 1, 200, True)
print(f"self-check: the condition fails one below the solution {v}: {not (v - 1 >= 37)}")
print(f"RESULT: {'PASS' if ok_all else 'FAIL'}")
