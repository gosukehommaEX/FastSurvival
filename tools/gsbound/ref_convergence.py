"""Convergence of the reference of gsbound_reference.py in the number of
points of its uniform grid: the bounds with 2001, 4001 and 8001 points on
the random cases of make_cases.py (the same generator).
Usage: python3 ref_convergence.py <seed> <number of cases>"""
import math
import sys

import numpy as np

from gsbound_reference import cumulative_alpha, reference

seed, n = int(sys.argv[1]), int(sys.argv[2])
rng = np.random.default_rng(seed)
d_24 = d_48 = 0.0
for c in range(n):
    k_all = int(rng.integers(1, 7))
    i_max = float(rng.uniform(100, 900))
    cur = i_max * float(rng.uniform(0.1, 0.6))
    info = []
    for k in range(k_all):
        if k > 0:
            u = rng.uniform()
            if u < 0.15:
                pass
            elif u < 0.35:
                cur *= 1.0 + float(rng.uniform(0.01, 0.1))
            elif u < 0.9:
                cur *= 1.0 + float(rng.uniform(0.1, 0.7))
            else:
                cur *= 2.5
        info.append(cur)
    if k_all > 1 and rng.uniform() < 0.1:
        info[0] = 0.0
    if k_all > 1 and rng.uniform() < 0.05:
        info[-1] = math.nan
    kind = ["OF", "Pocock", "HSD", "power"][int(rng.integers(0, 4))]
    param = None
    if kind == "HSD":
        param = float(rng.uniform(-4, 2))
    elif kind == "power":
        param = float(rng.uniform(0.5, 3))
    alpha = [0.025, 0.0125, 0.01, 0.005][int(rng.integers(0, 4))]
    final = bool(rng.uniform() < 0.8)
    acum = cumulative_alpha(info, i_max, alpha, kind, param, final)
    b2, b4, b8 = (reference(info, acum, m) for m in (2001, 4001, 8001))
    for x, y, z in zip(b2, b4, b8):
        if math.isfinite(z):
            d_24 = max(d_24, abs(x - z))
            d_48 = max(d_48, abs(y - z))
print("%d cases: largest difference from 8001 points: 2001 points %.2e, 4001 points %.2e"
      % (n, d_24, d_48))
