"""Independent reference for the graphical procedure of graphtest_fast()
(FastSurvival 2.1.0), written from the equations of Bretz et al. (2009) and
Maurer and Bretz (2013) as given in Section 2 of Le, Yi and He (2026,
arXiv:2611.27052), without reference to the C++ code.

The procedure keeps the local weights w and the transition matrix G and, at
each rejection of H_r, updates them along the path of rejections:
    w_j <- w_j + w_r g_rj,                                         (1)
    g_jk <- (g_jk + g_jr g_rk) / (1 - g_jr g_rj)  (0 if g_jr g_rj = 1),  (2)
for the remaining j != k. The level of H_i is alpha w_i. At each analysis
(analyses in increasing calendar time; equal times are one analysis) the
remaining hypotheses with a look at the analysis are compared with their
bounds at their current levels; a rejected hypothesis is removed, the graph
is updated, and the remaining hypotheses are tested again at the same
analysis (retest), until there is no rejection. With look_back, the earlier
looks of the remaining hypotheses are also compared with the bounds at the
current levels. A futility rule on one hypothesis stops the trial at its
interim look when it is not rejected and its statistic is below the bound;
the bounds can be given for each trial (fut_bound of run_trial()).

The function canonical_weights() computes w(J) by removing the hypotheses
outside J in increasing order; the C++ code uses the bounds of w(J) for the
set J, and the comparison of the two implementations checks that the
weights do not depend on the order of removal.
"""
import math
import numpy as np


def update(w, G, active, r):
    """Remove hypothesis r from the graph (equations (1) and (2))."""
    w = w.copy(); G = G.copy()
    m = len(w)
    for j in range(m):
        if j != r and active[j]:
            w[j] = w[j] + w[r] * G[r, j]
    Gn = np.zeros_like(G)
    for j in range(m):
        if j == r or not active[j]:
            continue
        for k in range(m):
            if k == r or k == j or not active[k]:
                continue
            den = 1.0 - G[j, r] * G[r, j]
            Gn[j, k] = (G[j, k] + G[j, r] * G[r, k]) / den if den > 0 else 0.0
    w[r] = 0.0
    act = list(active); act[r] = False
    return w, Gn, act


def canonical_weights(w0, G0, J):
    """w(J): remove the hypotheses outside J in increasing order."""
    m = len(w0)
    w = np.array(w0, float); G = np.array(G0, float); act = [True] * m
    for r in range(m):
        if not (J >> r) & 1:
            w, G, act = update(w, G, act, r)
    return w


def run_trial(design, z, time, bound, fut_bound=None):
    """design: dict with m, hyp, look, nlook, w0, G0, alpha, look_back,
    fut_hyp, fut_bound. bound(i, level) -> list of bounds at the looks of i.
    fut_bound: the futility bounds of this trial at the looks of fut_hyp
    (None: design["fut_bound"], the same for all trials).
    Returns rej_col, rej_at, rej_level (lists of length m) and fut_col."""
    fb = design["fut_bound"] if fut_bound is None else fut_bound
    m = design["m"]; hyp = design["hyp"]; look = design["look"]
    alpha = design["alpha"]
    w = np.array(design["w0"], float); G = np.array(design["G0"], float)
    active = [True] * m
    ncol = len(hyp)
    rej_col = [-1] * m; rej_at = [-1] * m; rej_level = [float("nan")] * m
    times = sorted(set(time))
    for t in times:
        cols = [c for c in range(ncol) if time[c] == t]
        first = min(cols, key=lambda c: (time[c], c))
        while any(active):
            hit = None
            for c in sorted(cols):
                i = hyp[c]
                if not active[i] or math.isnan(z[c]):
                    continue
                if z[c] >= bound(i, alpha * w[i])[look[c]]:
                    hit = (i, c); break
            if hit is None and design["look_back"]:
                for c in range(ncol):
                    i = hyp[c]
                    if not active[i] or time[c] > t or math.isnan(z[c]):
                        continue
                    if z[c] >= bound(i, alpha * w[i])[look[c]]:
                        hit = (i, c); break
            if hit is None:
                break
            i, c = hit
            rej_col[i] = c; rej_at[i] = first; rej_level[i] = alpha * w[i]
            w, G, active = update(w, G, active, i)
        f = design["fut_hyp"]
        if f >= 0 and active[f]:
            for c in sorted(cols):
                if hyp[c] == f and look[c] < design["nlook"][f] - 1 and \
                        not math.isnan(z[c]) and z[c] < fb[look[c]]:
                    return rej_col, rej_at, rej_level, c
        if not any(active):
            break
    return rej_col, rej_at, rej_level, -1
