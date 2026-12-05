"""Expected decisions of the test of the futility rule on the hazard ratio
scale of graphtest_fast() (futility$scale = "hr", FastSurvival 2.1.0;
tests/testthat/test-graphtest_fast.R), from graph_reference.py (independent
of the package) with the futility bound of each trial converted from the
hazard ratio with the number of events of that trial at the look,
z = -log(hr) sqrt(p0 p1 d), and bounds from gsref.py.
Run from this folder: python3 -I -B test_expected_hr.py"""
import sys, math, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "dcs_port", "py"))
from graph_reference import run_trial
from gsref import bounds as gs_bounds

# Two hypotheses with two looks at the same analyses (times 1 and 2), Pocock
# type spending, weights 0.5 and full recycling; futility rule on H1 with the
# hazard ratio 0.9 at look 1. Columns: H1 look 1, H1 look 2, H2 look 1,
# H2 look 2.
t = [0.5, 1.0]
b0125 = gs_bounds(t, 0.0125, "Pocock").tolist(); b025 = gs_bounds(t, 0.025, "Pocock").tolist()
print("Pocock 0.0125", b0125, "Pocock 0.025", b025)
def bound(i, lev):
    if lev <= 0: return [math.inf, math.inf]
    if abs(lev - 0.0125) < 1e-12: return b0125
    if abs(lev - 0.025) < 1e-12: return b025
    raise ValueError(lev)
hr = 0.9
events = [100, 144, 196, 64]          # events of H1 at look 1 in the trials
z_trial = [0.62, 3.0, 1.0, 1.0]
Z = [z_trial] * 4                     # the same statistics in every trial
times = [1.0, 2.0, 1.0, 2.0]
for alloc in ([1, 1], [1, 2]):
    p0 = alloc[0] / sum(alloc); p1 = alloc[1] / sum(alloc)
    design = dict(m=2, hyp=[0, 0, 1, 1], look=[0, 1, 0, 1], nlook=[2, 2], w0=[0.5, 0.5],
                  G0=[[0, 1], [1, 0]], alpha=0.025, look_back=False, fut_hyp=0,
                  fut_bound=[None, -math.inf])
    for s, (d, z) in enumerate(zip(events, Z)):
        fb = [-math.log(hr) * math.sqrt(p0 * p1 * d), -math.inf]
        margin = abs(z[0] - fb[0])
        assert margin >= 0.01, ("statistic too close to the futility bound", alloc, d, margin)
        rc, ra, rl, fc = run_trial(design, z, times, bound, fb)
        print(f"alloc {alloc} events {d}: futility bound {fb[0]!r} (margin {margin:.4f}), "
              f"futility stop {fc >= 0}, rejected {[c >= 0 for c in rc]}, levels {rl}")
# The statistics of H1 at look 2 and of H2 must be away from the bounds
for v, b in [(3.0, b0125[1]), (1.0, b0125[0]), (1.0, b025[1])]:
    assert abs(v - b) >= 0.01
# Self-check: with the bounds of the design (no conversion per trial) the
# decisions would be the same in all trials
fb_same = [-math.log(hr) * math.sqrt(0.25 * 100), -math.inf]
stops = set(run_trial(dict(m=2, hyp=[0, 0, 1, 1], look=[0, 1, 0, 1], nlook=[2, 2], w0=[0.5, 0.5],
                           G0=[[0, 1], [1, 0]], alpha=0.025, look_back=False, fut_hyp=0,
                           fut_bound=fb_same), z, times, bound)[3] for z in Z)
assert len(stops) == 1
print("self-check: one bound for all trials gives the same decision in every trial: OK")
