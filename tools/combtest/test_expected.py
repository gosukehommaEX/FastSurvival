"""Inputs and expected values of tests/testthat/test-combtest_fast.R, from
combtest_reference.py (independent of the package).

Run from this folder: python3 -B test_expected.py > test_expected_output.txt
Every line is "key: values" with the values separated by single spaces
(NA for a missing value), so that the R values of the tests can be written
from this output and read back by a script.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import combtest_reference as ref  # noqa: E402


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


def cumulative(y, n):
    """Cumulative statistics and events from stage-wise statistics and events."""
    z, d = [], []
    s, e = 0.0, 0
    for yk, nk in zip(y, n):
        s += math.sqrt(nk) * yk
        e += nk
        z.append(round(s / math.sqrt(e), 10))
        d.append(e)
    return z, d


# Case 1: three hypotheses, three looks, six trials, selection at looks 2 and 3
rng = np.random.default_rng(20261142)
planned = [100, 180, 300]
inc = [100, 80, 120]
drift = [[1.3, 1.2, 1.25], [1.6, 0.3, 1.0], [0.1, 1.6, 0.5], [1.0, 1.0, 2.2], [-0.8, -0.6, -0.9],
         [1.9, 1.4, 0.0]]
sel1 = [
    [[1, 1, 1], [1, 1, 1], [1, 1, 1]],
    [[1, 1, 1], [1, 0, 1], [1, 0, 1]],
    [[1, 1, 1], [0, 1, 0], [0, 1, 0]],
    [[1, 1, 1], [1, 1, 1], [0, 0, 1]],
    [[1, 1, 1], [0, 0, 0], [0, 0, 0]],
    [[1, 1, 1], [1, 1, 0], [1, 0, 0]],
]
Z1, D1 = [], []   # [trial][hyp] -> list over looks
for t in range(6):
    zt, dt = [], []
    for j in range(3):
        n = [int(round(x * rng.uniform(0.8, 1.25))) for x in inc]
        y = [drift[t][j] + rng.standard_normal() for _ in range(3)]
        z, d = cumulative(y, n)
        zt.append(z)
        dt.append(d)
    Z1.append(zt)
    D1.append(dt)
upper1 = [2.9, 2.5, 2.05]
w1 = [math.sqrt(x) for x in inc]
put("case1.planned", planned)
put("case1.upper", upper1)
for j in range(3):
    put(f"case1.H{j + 1}.z", [Z1[t][j][k] for t in range(6) for k in range(3)])
    put(f"case1.H{j + 1}.d", [D1[t][j][k] for t in range(6) for k in range(3)])
for k in (1, 2):
    put(f"case1.selected.look{k + 1}", [sel1[t][k][j] == 1 for t in range(6) for j in range(3)])
min_gap = math.inf
for test, alloc in (("bonferroni", None), ("simes", None), ("sidak", None), ("dunnett", [1, 2, 0.5])):
    looks, ps, zs = [], [], []
    for t in range(6):
        sz = [ref.stage_statistics(Z1[t][j], D1[t][j], True)[0] for j in range(3)]
        sel = [[sel1[t][k][j] == 1 for j in range(3)] for k in range(3)]
        rj, det = ref.closed_test(sz, sel, w1, upper1, test, alloc)
        looks.extend([None if v is None else v + 1 for v in rj])
        for (I, k, h, p, comb, r) in det:
            ps.append(p)
            zs.append(comb)
            if comb is not None:
                min_gap = min(min_gap, abs(comb - upper1[k]))
    put(f"case1.{test}.look", looks)
    put(f"case1.{test}.p", ps)
    put(f"case1.{test}.z", zs)
put("case1.min_gap", [min_gap])

# Case 2: missing statistics and no new events, explicit weights
Z2 = [
    [[2.1, 2.6, 3.0], [0.5, 1.1, 1.6]],
    [[1.2, 1.9, None], [2.4, 2.2, None]],
    [[0.8, 1.7, 1.7], [1.3, 2.0, 2.6]],
]
D2 = [
    [[40, 90, 150], [42, 88, 151]],
    [[38, 85, None], [41, 92, None]],
    [[45, 95, 95], [39, 80, 140]],
]
w2 = [1.0, 1.0, 2.0]
sel2 = [
    [[1, 1], [1, 1], [1, 1]],
    [[1, 1], [1, 1], [1, 0]],
    [[1, 1], [1, 1], [1, 1]],
]
upper2 = [3.0, 2.6, 2.0]
for j in range(2):
    put(f"case2.H{j + 1}.z", [Z2[t][j][k] for t in range(3) for k in range(3)])
    put(f"case2.H{j + 1}.d", [D2[t][j][k] for t in range(3) for k in range(3)])
nmiss_all, nmiss_sel = 0, 0
for j in range(2):
    st, cb = [], []
    for t in range(3):
        s, miss = ref.stage_statistics(Z2[t][j], D2[t][j], True)
        st.extend(None if mk else v for v, mk in zip(s, miss))
        cb.extend(ref.combined_statistics(s, w2, miss))
        nmiss_all += sum(miss)
        nmiss_sel += sum(1 for k in range(3) if miss[k] and sel2[t][k][j] == 1)
    put(f"case2.H{j + 1}.stage_z", st)
    put(f"case2.H{j + 1}.comb_z", cb)
put("case2.n_missing", [nmiss_all, nmiss_sel])
put("case2.selected.look3", [sel2[t][2][j] == 1 for t in range(3) for j in range(2)])
put("case2.upper", upper2)
looks, zs = [], []
for t in range(3):
    sz = [ref.stage_statistics(Z2[t][j], D2[t][j], True)[0] for j in range(2)]
    sel = [[sel2[t][k][j] == 1 for j in range(2)] for k in range(3)]
    rj, det = ref.closed_test(sz, sel, w2, upper2, "bonferroni")
    looks.extend([None if v is None else v + 1 for v in rj])
    zs.extend([d[4] for d in det])
put("case2.bonferroni.look", looks)
put("case2.bonferroni.z", zs)

# Case 3: stage-wise statistics given (increments = FALSE), Simes
Y3 = [[[2.5, 0.3], [1.0, 2.9]], [[1.9, 1.8], [2.0, 1.7]], [[-0.5, 2.0], [0.2, -1.0]],
      [[2.3, 2.6], [2.2, 2.4]]]
w3 = [math.sqrt(0.4), math.sqrt(0.6)]
upper3 = [2.7, 2.0]
for j in range(2):
    put(f"case3.H{j + 1}.z", [Y3[t][j][k] for t in range(4) for k in range(2)])
looks, zs = [], []
for t in range(4):
    sz = [ref.stage_statistics(Y3[t][j], [None, None], False)[0] for j in range(2)]
    rj, det = ref.closed_test(sz, [[True, True], [True, True]], w3, upper3, "simes")
    looks.extend([None if v is None else v + 1 for v in rj])
    zs.extend([d[4] for d in det])
put("case3.simes.look", looks)
put("case3.simes.z", zs)

# Case 4: Dunnett probabilities P(max X_i > c) for subsets of four hypotheses
r4 = [1.0, 2.0, 0.5, 3.0]
lam4 = [math.sqrt(x / (1 + x)) for x in r4]
c4 = [-1.0, 0.0, 0.7, 1.5, 1.96, 2.4, 3.1, 4.0, 5.5, -9.0, -40.0]
sel4 = [[1, 1, 1, 1], [1, 0, 1, 0], [0, 1, 0, 1], [0, 0, 1, 0], [1, 1, 0, 0], [0, 1, 1, 1],
        [1, 1, 1, 1], [1, 0, 0, 1], [1, 1, 1, 0], [1, 1, 1, 1], [0, 1, 1, 0]]
put("case4.lambda", lam4)
put("case4.c", c4)
put("case4.selected", [v == 1 for row in sel4 for v in row])
put("case4.p", [ref.dunnett_upper(c, [lam4[i] for i in range(4) if s[i] == 1])
                for c, s in zip(c4, sel4)])

# Case 5: an intersection rejected at the first look and not at the second,
# and a stage-wise statistic beyond the truncation (increments = FALSE)
Y5 = [[[3.2, -3.0], [2.8, 2.4]], [[22.0, 1.0], [0.5, 1.0]]]
w5 = [1.0, 1.0]
upper5 = [2.9, 3.65]
for j in range(2):
    put(f"case5.H{j + 1}.z", [Y5[t][j][k] for t in range(2) for k in range(2)])
looks, zs = [], []
for t in range(2):
    rj, det = ref.closed_test(Y5[t], [[True, True], [True, True]], w5, upper5, "bonferroni")
    looks.extend([None if v is None else v + 1 for v in rj])
    zs.extend([d[4] for d in det])
put("case5.bonferroni.look", looks)
put("case5.bonferroni.z", zs)

# Case 6: Dunnett with stage-wise statistics far below zero, whose probability
# is 1 to double precision, so that the intersection statistic is the
# truncation -Phi^-1(1 - 1e-100) (increments = FALSE)
Y6 = [[[1.0, -40.0], [0.5, -40.0]], [[2.0, -9.0], [-30.0, -9.0]]]
w6 = [1.0, 1.0]
upper6 = [2.9, 2.0]
for j in range(2):
    put(f"case6.H{j + 1}.z", [Y6[t][j][k] for t in range(2) for k in range(2)])
looks, zs = [], []
for t in range(2):
    rj, det = ref.closed_test(Y6[t], [[True, True], [True, True]], w6, upper6, "dunnett")
    looks.extend([None if v is None else v + 1 for v in rj])
    zs.extend([d[4] for d in det])
put("case6.dunnett.look", looks)
put("case6.dunnett.z", zs)

# Case 7: Dunnett probabilities when hypotheses share an allocation ratio
# (1, 2, 1, 1: hypotheses 1, 3 and 4 have the same lambda), with hypothesis 1
# selected in every trial; in 7b hypothesis 4 is selected only in a trial
# with one selected hypothesis
r7 = [1.0, 2.0, 1.0, 1.0]
lam7 = [math.sqrt(x / (1 + x)) for x in r7]
c7 = [0.5, 1.2, 2.0, -0.3, 2.6, 3.3, 1.7, 4.2, -9.0, -2.5, 2.24, 5.0]
sel7 = [[1, 1, 1, 1], [1, 1, 0, 0], [1, 0, 1, 0], [1, 0, 0, 1], [1, 1, 1, 0], [1, 0, 1, 1],
        [1, 0, 0, 0], [1, 1, 0, 1], [1, 1, 1, 1], [1, 0, 1, 0], [1, 1, 1, 1], [1, 0, 0, 1]]
c7b = [1.0, 1.5, 0.2, 2.8, -1.2, 2.0]
sel7b = [[0, 0, 0, 1], [1, 1, 0, 0], [0, 1, 1, 0], [1, 1, 1, 0], [1, 0, 1, 0], [0, 1, 0, 0]]
put("case7.lambda", lam7)
put("case7.c", c7)
put("case7.selected", [v == 1 for row in sel7 for v in row])
put("case7.p", [ref.dunnett_upper(c, [lam7[i] for i in range(4) if s[i] == 1])
                for c, s in zip(c7, sel7)])
put("case7b.c", c7b)
put("case7b.selected", [v == 1 for row in sel7b for v in row])
put("case7b.p", [ref.dunnett_upper(c, [lam7[i] for i in range(4) if s[i] == 1])
                 for c, s in zip(c7b, sel7b)])
