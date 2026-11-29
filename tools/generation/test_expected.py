"""Expected values of the tests of the generation in one enrollment stream in
tests/testthat/test-simdata_fast.R, from the independent reference
trial_reference.py.

usage: python3 -B test_expected.py > test_expected_output.txt

The specifications are those that simdata_fast_trial() builds in R for the
calls of the tests (written out here by hand from the rules of
?simdata_fast), and the output gives the expected columns as R vectors.
"""
from trial_reference import trial

ONE = ([1.0], [])          # an unused piece (empty_spec of R)


def pw(h):
    return ([float(h)], [])


def single_case():
    # simdata_fast(nsim = 2, n = c(3, 2), a.time = c(0, 10), a.rate = 0.5,
    #              e.hazard = list(0.1, 0.05), d.hazard = 0.02, seed = 2026,
    #              adaptable = TRUE)
    cell = lambda h: {"e": pw(h), "dist": 0, "shape": 1.0, "scale": 1.0,
                      "d": pw(0.02)}
    return {"seed": 2026, "stream": 0, "n_grp": [3, 2],
            "a_time": [0.0, 10.0], "acc_cum": [0.0, 5.0],
            "alloc_method": 0, "cum_alloc": [3 / 5, 1.0], "n_cell": 1,
            "fixed_alloc": False, "cum_prev": [[1.0], [1.0]],
            "cell_prob": [[1.0], [1.0]], "model": 0, "has_dropout": True,
            "switch_start": 0.0, "cells": [[cell(0.1)], [cell(0.05)]]}


def id_case():
    # simdata_fast(nsim = 2, n = c(4, 3, 3), a.time = c(0, 5), a.rate = 2,
    #              h01.hazard = list(0.1, 0.08, list(0.07, 0.05)),
    #              h02.hazard = 0.02, switch.prop = list(0.5, 0, 0),
    #              h12.switch.hazard = 0.03, h1s.hazard = list(0.05, 0, 0),
    #              d.hazard = 0.01, d1.hazard = 0.04, switch.start = 6,
    #              prevalence = c(0.4, 0.6), fixed.alloc = TRUE,
    #              seed = -7, stream = 3)
    def cell(h01, sw, h1s):
        post = h1s > 0
        return {"h01": pw(h01), "h02": pw(0.02), "h12": pw(0.02),
                "h12s": pw(0.03) if (sw > 0 or post) else ONE,
                "h0s": ONE, "h01s": ONE, "h02s": ONE,
                "h1s": pw(h1s) if post else ONE,
                "pre": False, "post": post, "forward": False, "same": False,
                "censor": False, "aft": 0.0, "sw": sw,
                "d": pw(0.01), "d1": pw(0.04), "has_d1": True}
    cells = [[cell(0.1, 0.5, 0.05), cell(0.1, 0.5, 0.05)],
             [cell(0.08, 0.0, 0.0), cell(0.08, 0.0, 0.0)],
             [cell(0.07, 0.0, 0.0), cell(0.05, 0.0, 0.0)]]
    cum_prev = [0.4, 1.0]
    cell_prob = [0.4, 0.6]
    return {"seed": -7, "stream": 3, "n_grp": [4, 3, 3],
            "a_time": [0.0, 5.0], "acc_cum": [0.0, 10.0],
            "alloc_method": 0, "cum_alloc": [0.4, 0.7, 1.0], "n_cell": 2,
            "fixed_alloc": True, "cum_prev": [cum_prev] * 3,
            "cell_prob": [cell_prob] * 3, "model": 1, "has_dropout": True,
            "switch_start": 6.0, "cells": cells}


def rvec(name, xs, ints=False):
    if ints:
        body = ", ".join("%dL" % int(x) for x in xs)
    else:
        body = ", ".join("NA" if x != x else ("Inf" if x == float("inf") else repr(float(x)))
                         for x in xs)
    return "%s = c(%s)" % (name, body)


def emit(label, sp, nsim, cols):
    rows = []
    for s in range(nsim):
        for r in trial(sp, s):
            r["sim"] = s + 1
            rows.append(r)
    print("# %s: %d rows" % (label, len(rows)))
    for name, key, ints, off in cols:
        print(rvec(name, [r[key] + off for r in rows], ints) + ",")
    print()


emit("single endpoint", single_case(), 2,
     [("sim", "sim", True, 0), ("group", "group", True, 1),
      ("accrual_time", "acc", False, 0), ("surv_time", "surv", False, 0),
      ("dropout_time", "dro", False, 0)])
emit("illness-death", id_case(), 2,
     [("sim", "sim", True, 0), ("group", "group", True, 1),
      ("subgroup", "cell", True, 1), ("accrual_time", "acc", False, 0),
      ("e1_surv_time", "e1s", False, 0), ("e2_surv_time", "e2s", False, 0),
      ("dropout_time", "dro", False, 0), ("e1_dropout_time", "d1", False, 0),
      ("switched", "sw", True, 0), ("switch_time", "st", False, 0)])
