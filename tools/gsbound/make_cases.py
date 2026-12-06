"""Random cases for the check of src/gsbound_algo.h.

Each case: 1 to 6 looks; the information of the first look 10 to 60 per cent
of the maximum information (100 to 900); between looks the information
stays the same (15 per cent), increases a little (by 1 to 10 per cent, 20
per cent), increases (by 10 to 70 per cent, 55 per cent) or jumps (2.5
times, 10 per cent), so that interim looks can reach the maximum (all of
alpha spent, later bounds inf); in 10 per cent of the cases the first look
has no data (information 0) and in 5 per cent the last look is not reached
(NaN). The cumulative alpha is the spending function (O'Brien-Fleming type,
Pocock type, Hwang-Shih-DeCani with parameter -4 to 2, power 0.5 to 3) at
min(I_k / I_max, 1), with alpha 0.025, 0.0125, 0.01 or 0.005, and all of
alpha at the last look in 80 per cent of the cases (final look). Every case
is written for the grid parameters r = 18 and 48.

Writes cases.txt (one line per case and r for harness.cpp: r, K, the
information, the cumulative alpha) and cases_ref.txt (case, r, K, the
smallest relative increase of the information between looks with data, the
bounds of reference() and of emulate() of gsbound_reference.py).
Usage: python3 make_cases.py <seed> <number of cases> [<points of the reference>]
"""
import math
import sys

import numpy as np

from gsbound_reference import cumulative_alpha, emulate, reference


def fmt(v):
    return repr(float(v))


seed, n = int(sys.argv[1]), int(sys.argv[2])
npts = int(sys.argv[3]) if len(sys.argv) > 3 else 4001
rng = np.random.default_rng(seed)
with open("cases.txt", "w") as f, open("cases_ref.txt", "w") as g:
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
        data = [v for v in info if v > 0]
        ratios = [(b - a) / a for a, b in zip(data[:-1], data[1:]) if b > a]
        min_ratio = min(ratios) if ratios else math.inf
        ref = reference(info, acum, npts)
        for r in (18, 48):
            em = emulate(info, acum, r)
            f.write(" ".join([str(r), str(k_all)] + [fmt(v) for v in info] +
                             [fmt(v) for v in acum]) + "\n")
            g.write(" ".join([str(c), str(r), str(k_all), fmt(min_ratio)] +
                             [fmt(v) for v in ref] + [fmt(v) for v in em]) + "\n")
