"""Expected values of the futility bounds on the hazard ratio scale of
gsbound_fast() (fut.scale = "hr", FastSurvival 2.1.0;
tests/testthat/test-gsbound_fast.R and test-plot.gsbound_fast.R), written
from the formula of ms_test(fut_scale = "hr") of DesignComplexSurvival,
z = -log(hr) sqrt(p0 p1 d), independently of the R code. The efficacy bounds
with binding futility bounds are computed by the recursion of gsref.py with
the converted futility bounds in the continuation region of the earlier
looks, and the hazard ratios of the bounds by exp(-z / sqrt(p0 p1 d)).
Run from this folder: python3 -I -B hr_expected.py"""
import math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy import stats, optimize
from gsref import Recursion, spend, bounds


def z_of_hr(hr, d, alloc):
    p = np.asarray(alloc, float) / sum(alloc)
    return -np.log(np.asarray(hr, float)) * np.sqrt(p[0] * p[1] * np.asarray(d, float))


def hr_of_z(z, d, alloc):
    p = np.asarray(alloc, float) / sum(alloc)
    return np.exp(-np.asarray(z, float) / np.sqrt(p[0] * p[1] * np.asarray(d, float)))


def bounds_binding(t, alpha, sf, lower, param=None):
    """Efficacy bounds by alpha spending with binding futility bounds
    'lower' at the looks 1 to K - 1."""
    t = np.asarray(t, float); K = len(t)
    acum = spend(t, alpha, sf, param); ainc = np.diff(np.concatenate([[0], acum]))
    lo = np.concatenate([np.asarray(lower, float), [-np.inf]])
    up = np.full(K, np.inf)
    for k in range(K):
        def f(c):
            u = up.copy(); u[k] = c
            pu, _ = Recursion(t[:k + 1]).probs(lo[:k + 1], u[:k + 1])
            return pu[k] - ainc[k]
        up[k] = optimize.brentq(f, 0.0, 10.0, xtol=1e-12)
    return up


def check(label, a, b, tol):
    d = float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float))))
    ok = d <= tol
    print(f"check {label}: max abs difference {d:.3e} (tolerance {tol:g}) {'OK' if ok else 'FAILED'}")
    if not ok:
        raise SystemExit(1)


tf3 = [0.5, 0.75, 1.0]
ev3 = [100.0, 150.0, 200.0]
al12 = [1.0, 2.0]

# Case A: three looks, allocation 1:2, futility hazard ratios 1 and 0.9
zA = z_of_hr([1.0, 0.9], ev3[:2], al12)
print("A z of the futility bounds", repr(zA.tolist()))
upA_nb = bounds(tf3, 0.025, "OF")
upA_b = bounds_binding(tf3, 0.025, "OF", zA)
print("A upper non-binding", repr(upA_nb.tolist()))
print("A upper binding", repr(upA_b.tolist()))
print("A hr.upper non-binding", repr(hr_of_z(upA_nb, ev3, al12).tolist()))
print("A hr.upper binding", repr(hr_of_z(upA_b, ev3, al12).tolist()))
# the hazard ratio of the converted bound is the given hazard ratio
check("A back-conversion", hr_of_z(zA, ev3[:2], al12), [1.0, 0.9], 1e-14)
# reference values of the efficacy-only design of test-gsbound_fast.R
check("A non-binding = reference", upA_nb,
      [2.962588042727569, 2.3590177072405347, 2.0140836682405148], 1e-6)
# a binding futility bound lowers the later efficacy bounds
assert upA_b[1] < upA_nb[1] and upA_b[2] < upA_nb[2] and abs(upA_b[0] - upA_nb[0]) < 1e-9

# Case B: two looks, allocation 1:1, futility hazard ratio 1.1 (negative z)
tf2 = [0.5, 1.0]; ev2 = [150.0, 300.0]; al11 = [1.0, 1.0]
zB = z_of_hr([1.1], ev2[:1], al11)
upB_b = bounds_binding(tf2, 0.025, "Pocock", zB)
print("B z of the futility bound", repr(zB.tolist()))
print("B upper binding (Pocock)", repr(upB_b.tolist()))
print("B hr.upper binding", repr(hr_of_z(upB_b, ev2, al11).tolist()))
assert zB[0] < 0

# Case C: the efficacy-only design of case A with allocation 1:1
print("C hr.upper 1:1", repr(hr_of_z(upA_nb, ev3, al11).tolist()))

# Self-check: a wrong allocation (1:1 in place of 1:2) changes the z of case A
zA_wrong = z_of_hr([1.0, 0.9], ev3[:2], al11)
assert abs(zA_wrong[1] - zA[1]) > 1e-3, "self-check failed"
print("self-check: the allocation changes the converted bound: OK")
