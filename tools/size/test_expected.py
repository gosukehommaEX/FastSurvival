"""Inputs and expected values of tests/testthat/test-eventtime_fast.R,
computed here independently of the R code: the calendar times of the events
of each trial are listed one by one, the mean number of events is counted on
a fine grid of calendar times and at every event time, and the time of a
trial is found by counting its events in order.

Run from this folder: python3 -B test_expected.py > test_expected_output.txt
Every line is "key: values" (values separated by single spaces, NA for a
missing value), read by make_r_test.py to write the test file.
"""
import math

import numpy as np


def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, (bool, np.bool_)):
        return "TRUE" if v else "FALSE"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    return repr(float(v))


def put(key, values):
    print(key + ": " + " ".join(fmt(v) for v in values))


# Four trials; group 2 rows are excluded by the subset of case 2. Calendar
# times are chosen so that trials share some event times (ties).
trials = {
    1: [(0.0, 2.0, 1, 1), (0.5, 4.5, 1, 2), (1.0, 1.0, 0, 1), (1.5, 3.5, 1, 2),
        (2.0, 6.0, 1, 1), (2.5, 0.5, 1, 1)],
    2: [(0.0, 3.0, 1, 2), (0.5, 1.5, 1, 1), (1.0, 7.0, 1, 1), (1.5, 0.5, 0, 2),
        (2.0, 2.0, 1, 2), (2.5, 4.5, 1, 1)],
    3: [(0.0, 5.0, 0, 1), (0.5, 2.5, 1, 1), (1.0, 2.0, 1, 2), (1.5, 9.0, 0, 2),
        (2.0, 1.0, 1, 1), (2.5, 8.5, 0, 2)],
    4: [(0.0, 1.0, 1, 2), (0.5, 3.5, 1, 1), (1.0, 3.0, 1, 1), (1.5, 2.5, 1, 2),
        (2.0, 2.0, 1, 1), (2.5, 6.5, 1, 2)],
}
sim, acc, tte, ev, grp = [], [], [], [], []
for s, rows in trials.items():
    for a, t, e, g in rows:
        sim.append(s)
        acc.append(a)
        tte.append(t)
        ev.append(e)
        grp.append(g)
put("data.sim", sim)
put("data.accrual_time", acc)
put("data.tte", tte)
put("data.event", ev)
put("data.group", grp)

probs = [0.05, 0.25, 0.5, 0.75, 0.95]
nsim = len(trials)


def expected(events, subset):
    cal = {s: sorted(a + t for a, t, e, g in rows if e == 1 and subset(g))
           for s, rows in trials.items()}
    allt = sorted(x for v in cal.values() for x in v)

    def mean_count(t):
        return sum(1 for x in allt if x <= t) / nsim

    out = {"time": [], "reached": [], "mean": [], "sd": [], "q": []}
    for d in events:
        # first event time at which the mean count reaches d (checked on all
        # event times, so that no ordering formula is used)
        cand = [t for t in allt if mean_count(t) >= d - 1e-12]
        out["time"].append(min(cand) if cand else None)
        per = []
        for s in sorted(cal):
            count = 0
            hit = None
            for x in cal[s]:
                count += 1
                if count >= d - 1e-12:
                    hit = x
                    break
            if hit is not None:
                per.append(hit)
        out["reached"].append(len(per) / nsim)
        out["mean"].append(float(np.mean(per)) if per else None)
        out["sd"].append(float(np.std(per, ddof=1)) if len(per) > 1 else None)
        out["q"].append(list(np.quantile(per, probs)) if per else [None] * len(probs))
    return out


cases = {
    "case1": ([1, 2.5, 3, 4, 6], lambda g: True),
    "case2": ([1, 1.75, 3], lambda g: g == 1),
}
for name, (events, subset) in cases.items():
    r = expected(events, subset)
    put(f"{name}.events", events)
    put(f"{name}.time", r["time"])
    put(f"{name}.reached", r["reached"])
    put(f"{name}.mean", r["mean"])
    put(f"{name}.sd", r["sd"])
    for i, p in enumerate(probs):
        put(f"{name}.q{i + 1}", [q[i] for q in r["q"]])
