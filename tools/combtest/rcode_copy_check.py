"""Compares the Python copy of the R code (rcode_copy.py) with the expected
values of test_expected_output.txt.

Run from this folder: python3 -B rcode_copy_check.py > rcode_copy_check_output.txt
"""
import math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rcode_copy as R
L = {}
for line in open(os.path.join(HERE, "test_expected_output.txt")).read().splitlines():
    k, v = line.split(": ", 1)
    L[k] = [None if x == "NA" else (x == "TRUE" if x in ("TRUE", "FALSE") else float(x)) for x in v.split(" ")]
def arr(vals, nsim, K):
    return np.array([np.nan if v is None else v for v in vals], float).reshape(nsim, K)
worst = {}
def cmp(name, got, exp, tol):
    exp = np.array([np.nan if v is None else v for v in exp], float)
    got = np.asarray(got, float).ravel()
    assert got.shape == exp.shape, (name, got.shape, exp.shape)
    na_ok = np.array_equal(np.isnan(got), np.isnan(exp))
    diff = np.nanmax(np.abs(got - exp)) if (~np.isnan(exp)).any() else 0.0
    print(f"{name}: NA pattern same {na_ok}, max abs diff {diff:.3e}", "OK" if na_ok and diff <= tol else "FAIL")
# case 1
nsim, m, K = 6, 3, 3
z = np.zeros((nsim, m, K)); d = np.zeros((nsim, m, K))
for j in range(m):
    z[:, j, :] = arr(L[f"case1.H{j+1}.z"], nsim, K)
    d[:, j, :] = arr(L[f"case1.H{j+1}.d"], nsim, K)
sel = np.ones((nsim, m, K), bool)
for k in (2, 3):
    sel[:, :, k - 1] = np.array(L[f"case1.selected.look{k}"], bool).reshape(nsim, m)
planned = L["case1.planned"]; w = np.sqrt(np.diff([0] + planned)); upper = L["case1.upper"]
for test, alloc in (("bonferroni", None), ("simes", None), ("sidak", None), ("dunnett", [1, 2, 0.5])):
    rej, dp, dz, st, nm = R.combtest(z, d, w, upper, sel, test, alloc)
    cmp(f"case1.{test}.look", np.where(rej > 0, rej, np.nan), L[f"case1.{test}.look"], 0)
    cmp(f"case1.{test}.p", dp, L[f"case1.{test}.p"], 1e-12)
    cmp(f"case1.{test}.z", dz, L[f"case1.{test}.z"], 1e-12)
# case 2
nsim, m, K = 3, 2, 3
z = np.zeros((nsim, m, K)); d = np.zeros((nsim, m, K))
for j in range(m):
    z[:, j, :] = arr(L[f"case2.H{j+1}.z"], nsim, K); d[:, j, :] = arr(L[f"case2.H{j+1}.d"], nsim, K)
w = [1.0, 1.0, 2.0]
st, comb, nm = R.combtest(z, d, w, None, np.ones((nsim, m, K), bool), None)
for j in range(m):
    cmp(f"case2.H{j+1}.stage_z", st[:, j, :], L[f"case2.H{j+1}.stage_z"], 1e-12)
    cmp(f"case2.H{j+1}.comb_z", comb[:, j, :], L[f"case2.H{j+1}.comb_z"], 1e-12)
sel = np.ones((nsim, m, K), bool); sel[:, :, 2] = np.array(L["case2.selected.look3"], bool).reshape(nsim, m)
rej, dp, dz, st, nm2 = R.combtest(z, d, w, L["case2.upper"], sel, "bonferroni")
print("case2 n_missing", nm, nm2, "expected", L["case2.n_missing"])
cmp("case2.bonferroni.look", np.where(rej > 0, rej, np.nan), L["case2.bonferroni.look"], 0)
cmp("case2.bonferroni.z", dz, L["case2.bonferroni.z"], 1e-12)
# case 3
nsim, m, K = 4, 2, 2
z = np.zeros((nsim, m, K))
for j in range(m):
    z[:, j, :] = arr(L[f"case3.H{j+1}.z"], nsim, K)
rej, dp, dz, st, nm = R.combtest(z, None, [math.sqrt(0.4), math.sqrt(0.6)], [2.7, 2.0], np.ones((nsim, m, K), bool), "simes", increments=False)
cmp("case3.simes.look", np.where(rej > 0, rej, np.nan), L["case3.simes.look"], 0)
cmp("case3.simes.z", dz, L["case3.simes.z"], 1e-12)
# case 4
lam = np.array(L["case4.lambda"]); c = np.array(L["case4.c"]); s4 = np.array(L["case4.selected"], bool).reshape(-1, 4)
cmp("case4.p", R.dunnett_p(c, lam, s4, R.gauss_hermite(128)), L["case4.p"], 1e-11)
# case 5
nsim, m, K = 2, 2, 2
z = np.zeros((nsim, m, K))
for j in range(m):
    z[:, j, :] = arr(L[f"case5.H{j+1}.z"], nsim, K)
rej, dp, dz, st, nm = R.combtest(z, None, [1.0, 1.0], [2.9, 3.65], np.ones((nsim, m, K), bool), "bonferroni", increments=False)
cmp("case5.bonferroni.look", np.where(rej > 0, rej, np.nan), L["case5.bonferroni.look"], 0)
cmp("case5.bonferroni.z", dz, L["case5.bonferroni.z"], 1e-12)
# case 6
z = np.zeros((nsim, m, K))
for j in range(m):
    z[:, j, :] = arr(L[f"case6.H{j+1}.z"], nsim, K)
rej, dp, dz, st, nm = R.combtest(z, None, [1.0, 1.0], [2.9, 2.0], np.ones((nsim, m, K), bool), "dunnett", increments=False)
cmp("case6.dunnett.look", np.where(rej > 0, rej, np.nan), L["case6.dunnett.look"], 0)
cmp("case6.dunnett.z", dz, L["case6.dunnett.z"], 1e-12)
# case 7
lam = np.array(L["case7.lambda"]); gh = R.gauss_hermite(128)
c = np.array(L["case7.c"]); s7 = np.array(L["case7.selected"], bool).reshape(-1, 4)
cmp("case7.p", R.dunnett_p(c, lam, s7, gh), L["case7.p"], 1e-11)
c = np.array(L["case7b.c"]); s7 = np.array(L["case7b.selected"], bool).reshape(-1, 4)
cmp("case7b.p", R.dunnett_p(c, lam, s7, gh), L["case7b.p"], 1e-11)
