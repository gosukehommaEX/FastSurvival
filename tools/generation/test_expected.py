"""Expected values of the tests of the generation in one enrollment stream in
tests/testthat/test-simdata_fast.R, from the independent reference
trial_reference.py.

usage: python3 -B test_expected.py > test_expected_output.txt

The specifications are those that simdata_fast_trial() and adapt_fast()
build in R for the calls of the tests (written out here by hand from the
rules of ?simdata_fast and ?adapt_fast), and the output gives the expected
columns as R vectors. The tests of adapt_fast() are in
tests/testthat/test-adapt_fast.R.
"""
from trial_reference import trial

ONE = ([1.0], [])          # an unused piece (empty_spec of R)


def pw(h):
    return ([float(h)], [])


def rep(x, k):
    """k copies of the list x (a value per simulated trial or per group)."""
    return [list(x) for _ in range(k)]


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


def staged_single_case():
    # d <- simdata_fast(nsim = 3, n = c(6, 6), a.time = c(0, 12), a.rate = 1,
    #                   e.hazard = list(0.1, 0.05), d.hazard = 0.02,
    #                   seed = 11, adaptable = TRUE)
    # adapt_fast(d, cutoff = c(5, NA, 8), arms = c(TRUE, FALSE, TRUE),
    #            n = 15, alloc = c(1, 1, 2), a.rate = 2,
    #            e.hazard = list(0.1, 0.05, 0.04))
    cell = lambda h: {"e": pw(h), "dist": 0, "shape": 1.0, "scale": 1.0,
                      "d": pw(0.02)}
    nsim = 3
    stage = {"n_groups": 3, "target_mode": 1, "cutoff": [5.0, None, 8.0],
             "arms": rep([1, 0, 1], nsim), "total": [15] * nsim,
             "n_arm": rep([0, 0, 0], nsim),
             "alloc": rep([1.0, 1.0, 2.0], nsim),
             "a_rate": [2.0] * nsim, "cells": rep([1], nsim),
             "stop": rep([0, 0, 0], nsim),
             "cells_spec": [[cell(0.1)], [cell(0.05)], [cell(0.04)]],
             "cum_prev": rep([1.0], 3), "cell_prob": rep([1.0], 3)}
    return {"seed": 11, "stream": 0, "n_grp": [6, 6],
            "a_time": [0.0, 12.0], "acc_cum": [0.0, 12.0],
            "alloc_method": 0, "cum_alloc": [0.5, 1.0], "n_cell": 1,
            "fixed_alloc": False, "cum_prev": [[1.0], [1.0]],
            "cell_prob": [[1.0], [1.0]], "model": 0, "has_dropout": True,
            "switch_start": 0.0, "cells": [[cell(0.1)], [cell(0.05)]],
            "stages": [stage]}


def staged_id_case():
    # d <- simdata_fast(nsim = 2, n = c(5, 5, 5), a.time = c(0, 6),
    #                   a.rate = 2.5,
    #                   h01.hazard = list(0.1, 0.08, list(0.07, 0.05)),
    #                   h02.hazard = 0.02, d.hazard = 0.01,
    #                   prevalence = c(0.4, 0.6), seed = 5, adaptable = TRUE)
    # a1 <- adapt_fast(d, cutoff = c(2, 3), arms = c(TRUE, TRUE, FALSE),
    #                  cells = c(FALSE, TRUE),
    #                  stop.followup = c(FALSE, FALSE, TRUE),
    #                  h01.hazard = list(0.1, 0.06, list(0.07, 0.05)))
    # adapt_fast(a1, cutoff = c(4, NA), n = matrix(c(10, 8, 0), 1),
    #            switch.prop = list(0.5, 0, 0), h12.switch.hazard = 0.03)
    def cell(h01, sw=0.0, h12s=None):
        return {"h01": pw(h01), "h02": pw(0.02), "h12": pw(0.02),
                "h12s": pw(h12s) if (sw > 0 and h12s is not None) else ONE,
                "h0s": ONE, "h01s": ONE, "h02s": ONE, "h1s": ONE,
                "pre": False, "post": False, "forward": False, "same": False,
                "censor": False, "aft": 0.0, "sw": sw,
                "d": pw(0.01), "d1": ONE, "has_d1": False}
    nsim = 2
    cum_prev = rep([0.4, 1.0], 3)
    cell_prob = rep([0.4, 0.6], 3)
    alloc = rep([5.0, 5.0, 5.0], nsim)
    stage1 = {"n_groups": 3, "target_mode": 0, "cutoff": [2.0, 3.0],
              "arms": rep([1, 1, 0], nsim), "total": [0] * nsim,
              "n_arm": rep([0, 0, 0], nsim), "alloc": alloc,
              "a_rate": [None] * nsim, "cells": rep([0, 1], nsim),
              "stop": rep([0, 0, 1], nsim),
              "cells_spec": [[cell(0.1)] * 2, [cell(0.06)] * 2,
                             [cell(0.07), cell(0.05)]],
              "cum_prev": cum_prev, "cell_prob": cell_prob}
    # The defaults of the second stage are the state after the first: groups
    # 1 and 2 continue, only cell 2 is enrolled, and the ratios of the call.
    stage2 = {"n_groups": 3, "target_mode": 2, "cutoff": [4.0, None],
              "arms": rep([1, 1, 0], nsim), "total": [0] * nsim,
              "n_arm": rep([10, 8, 0], nsim), "alloc": alloc,
              "a_rate": [None] * nsim, "cells": rep([0, 1], nsim),
              "stop": rep([0, 0, 0], nsim),
              "cells_spec": [[cell(0.1, 0.5, 0.03)] * 2, [cell(0.06)] * 2,
                             [cell(0.07), cell(0.05)]],
              "cum_prev": cum_prev, "cell_prob": cell_prob}
    return {"seed": 5, "stream": 0, "n_grp": [5, 5, 5],
            "a_time": [0.0, 6.0], "acc_cum": [0.0, 15.0],
            "alloc_method": 0, "cum_alloc": [5 / 15, 10 / 15, 1.0],
            "n_cell": 2, "fixed_alloc": False, "cum_prev": cum_prev,
            "cell_prob": cell_prob, "model": 1, "has_dropout": True,
            "switch_start": 0.0,
            "cells": [[cell(0.1)] * 2, [cell(0.08)] * 2,
                      [cell(0.07), cell(0.05)]],
            "stages": [stage1, stage2]}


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
emit("adapt_fast, single endpoint", staged_single_case(), 3,
     [("sim", "sim", True, 0), ("group", "group", True, 1),
      ("stage", "stage", True, 0), ("accrual_time", "acc", False, 0),
      ("surv_time", "surv", False, 0), ("dropout_time", "dro", False, 0),
      ("tte", "tte", False, 0), ("event", "evt", True, 0)])
emit("adapt_fast, illness-death, two stages", staged_id_case(), 2,
     [("sim", "sim", True, 0), ("group", "group", True, 1),
      ("subgroup", "cell", True, 1), ("stage", "stage", True, 0),
      ("accrual_time", "acc", False, 0), ("e1_surv_time", "e1s", False, 0),
      ("e2_surv_time", "e2s", False, 0), ("dropout_time", "dro", False, 0),
      ("e1_tte", "e1t", False, 0), ("e1_event", "e1e", True, 0),
      ("e2_tte", "e2t", False, 0), ("e2_event", "e2e", True, 0),
      ("switched", "sw", True, 0), ("switch_time", "st", False, 0)])
