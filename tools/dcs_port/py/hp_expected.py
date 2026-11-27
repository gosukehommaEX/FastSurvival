"""Expected values of the bounds of Haybittle-Peto type of gsbound_fast()
(tests/testthat/test-gsbound_fast.R), by the recursion of gsref.py."""
import numpy as np
from scipy import stats, optimize
from gsref import Recursion, hp_props
t = np.array([0.5, 0.75, 1.0]); alpha = 0.025; p1 = 0.001
props = hp_props(t, alpha, p1)
b = stats.norm.isf(p1)
def f(c):
    pu, _ = Recursion(t).probs(np.full(3, -np.inf), np.array([b, b, c]))
    return pu.sum() - alpha
cK = optimize.brentq(f, 1.0, 5.0, xtol=1e-12)
print("props", repr(props.tolist()))
print("bounds", repr([b, b, cK]))
# two looks, alpha 0.0125
t2 = np.array([0.4, 1.0]); a2 = 0.0125
pr2 = hp_props(t2, a2, 0.0005)
def g(c):
    pu, _ = Recursion(t2).probs(np.full(2, -np.inf), np.array([stats.norm.isf(0.0005), c]))
    return pu.sum() - a2
print("props2", repr(pr2.tolist()), "bounds2", repr([stats.norm.isf(0.0005), optimize.brentq(g, 1, 5, xtol=1e-12)]))
