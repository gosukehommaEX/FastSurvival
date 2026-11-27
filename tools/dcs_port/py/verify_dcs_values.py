"""Check, with the independent recursion of gsref.py, the expected values of
the tests of DesignComplexSurvival 0.4.0 that are ported to FastSurvival."""
import numpy as np
from scipy import stats, optimize
from gsref import Recursion, spend, bounds
tf3 = np.array([0.5, 0.75, 1.0]); NI = np.full(3, -np.inf)
out = []
def solve_lower(k, lo, up, b_inc, mean):
    def f(a):
        l = lo.copy(); l[k] = a
        return Recursion(tf3[:k+1], mean[:k+1]).probs(l[:k+1], up[:k+1])[1][k] - b_inc
    hi = up[k]
    if f(hi) <= 0: return hi
    return optimize.brentq(f, -10, hi, xtol=1e-12)
def solve_upper(k, lo, up, a_inc, binding):
    def f(c):
        u = up.copy(); u[k] = c
        l = lo.copy() if binding else NI.copy()
        l[k] = -np.inf
        return Recursion(tf3[:k+1]).probs(l[:k+1], u[:k+1])[0][k] - a_inc
    return optimize.brentq(f, 0, 10, xtol=1e-12)
def design(beta_type, mean, binding, beta=0.1, fixed=None):
    a_inc = np.diff(np.r_[0, spend(tf3, 0.025, "OF")])
    up = np.full(3, np.inf); lo = np.full(3, -np.inf)
    if beta_type == "HSD":
        b_inc = np.diff(np.r_[0, spend(tf3, beta, "HSD", -2)])
    for k in range(3):
        up[k] = solve_upper(k, lo, up, a_inc[k], binding)
        if k < 2:
            if fixed is not None: lo[k] = fixed[k]
            else: lo[k] = solve_lower(k, lo, up, b_inc[k], mean)
            lo[k] = min(lo[k], up[k])
    lo[2] = up[2]
    return up, lo
mu = np.array([0.8, 1.9, 2.8])
u, l = design("HSD", mu, False); out.append(("nonbinding beta HSD", u, l))
u, l = design("HSD", mu, True); out.append(("binding beta HSD", u, l))
u, l = design(None, mu, True, fixed=[0.0, 0.5]); out.append(("binding fixed 0, 0.5", u, l))
for name, u, l in out:
    print(name, "upper", repr(u.tolist()), "lower", repr(l.tolist()))
# gs_prob reference
lower = np.array([-1.128537662917749, 0.19207987721354994, 2.0140836682405148])
upper = np.array([2.962588042727569, 2.3590177072405347, 2.0140836682405148])
pu, pl = Recursion(tf3, mu).probs(lower, upper)
print("h1 pu", repr(pu.tolist()), "pl", repr(pl.tolist()))
pu, pl = Recursion(tf3).probs(lower, upper)
print("h0 pu", repr(pu.tolist()), "pl", repr(pl.tolist()))
