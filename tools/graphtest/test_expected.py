"""Expected decisions for tests/testthat/test-graphtest_fast.R, from
graph_reference.py (independent of the package) with bounds from gsref.py."""
import sys, math
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "dcs_port", "py"))
from graph_reference import run_trial
from gsref import bounds as gs_bounds
from scipy import stats
# Example 1: fixed design, three hypotheses
w0 = [0.5, 0.5, 0.0]
G0 = [[0, 0.5, 0.5], [0.5, 0, 0.5], [0, 1, 0]]
alpha = 0.025
design = dict(m=3, hyp=[0, 1, 2], look=[0, 0, 0], nlook=[1, 1, 1], w0=w0, G0=G0, alpha=alpha,
              look_back=False, fut_hyp=-1, fut_bound=[])
bound = lambda i, lev: [stats.norm.isf(lev) if lev > 0 else math.inf]
Z = [[2.5, 1.0, 3.0], [2.3, 2.1, 1.9], [2.3, 2.1, 2.2], [1.0, 1.0, 3.5], [2.1, 2.05, 2.5], [2.0, 1.95, 1.0]]
print("bounds at 0.0125, 0.01875, 0.025:", [stats.norm.isf(x) for x in [0.0125, 0.01875, 0.025]])
for z in Z:
    rc, ra, rl, fc = run_trial(design, z, [1.0, 1.0, 1.0], bound)
    print("ex1", z, "rejected", [c >= 0 for c in rc], "levels", rl)
# Example 2: two hypotheses with two looks (Pocock), full recycling
t = [0.5, 1.0]
b0125 = gs_bounds(t, 0.0125, "Pocock").tolist(); b025 = gs_bounds(t, 0.025, "Pocock").tolist()
print("Pocock 0.0125", b0125, "Pocock 0.025", b025)
def bound2(i, lev):
    if lev <= 0: return [math.inf, math.inf]
    if abs(lev - 0.0125) < 1e-12: return b0125
    if abs(lev - 0.025) < 1e-12: return b025
    raise ValueError(lev)
for lb in (False, True):
    d2 = dict(m=2, hyp=[0, 0, 1, 1], look=[0, 1, 0, 1], nlook=[2, 2], w0=[0.5, 0.5],
              G0=[[0, 1], [1, 0]], alpha=0.025, look_back=lb, fut_hyp=-1, fut_bound=[])
    for z in ([2.8, 0.0, 2.3, 0.0], [1.0, 2.6, 2.3, 1.0], [2.0, 2.0, 2.0, 2.0], [2.8, 0.0, 2.0, 2.3]):
        rc, ra, rl, fc = run_trial(d2, z, [1.0, 2.0, 1.0, 2.0], bound2)
        print("ex2 look_back", lb, z, "rej_col", rc, "rej_at", ra, "levels", rl)
