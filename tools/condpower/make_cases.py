"""Random cases for the check of src/condpower_algo.h: 1 to 4 later looks,
information in events (40 to 900), drift per event between -0.1 and 0.25,
the interim statistic between -2 and 3, efficacy bounds between 1.7 and 4.5,
futility bounds below them or none, the grid parameters r = 18 and 48.
Writes cases.txt (one case per line for harness.cpp: r, number of later
looks, z, information at the interim look, drift, then the information, the
lower and the upper bounds of the later looks) and cases_ref.txt (the
reference of cp_reference.py and its emulation of the grid of Jennison and
Turnbull). Usage: python3 make_cases.py <seed> <number of cases>"""
import sys
import numpy as np
from cp_reference import reference, jt

seed, n = int(sys.argv[1]), int(sys.argv[2])
rng = np.random.default_rng(seed)
with open("cases.txt", "w") as f, open("cases_ref.txt", "w") as g:
    for c in range(n):
        nk = int(rng.integers(1, 5))
        info_j = float(rng.uniform(40, 300))
        info = info_j + np.cumsum(rng.uniform(20, 200, nk))
        theta = float(rng.uniform(-0.1, 0.25))
        z = float(rng.uniform(-2, 3))
        upper = np.sort(rng.uniform(1.7, 4.5, nk))[::-1]
        if rng.uniform() < 0.4:
            lower = np.full(nk, -np.inf)
        else:
            lower = upper - rng.uniform(0.5, 4.0, nk)
        lower[-1] = upper[-1]
        ref = reference(z, info_j, info, theta, lower, upper)
        for r in (18, 48):
            em = jt(z, info_j, info, theta, lower, upper, r)
            vals = [r, nk, z, info_j, theta] + list(info) + list(lower) + list(upper)
            f.write(" ".join(repr(float(v)) if not isinstance(v, int) else str(v) for v in vals) + "\n")
            g.write("%d %d %.17g %.17g\n" % (c, r, ref, em))
