"""Independent reference for the conditional power of condpower_fast()
(FastSurvival 2.1.0) with statistics with independent increments: the
recursion of Armitage, McPherson and Rowe on the score scale from the interim
look, with Simpson's rule on a fine uniform grid (6001 points over 12
standard deviations on each side of the mean, cut to the continuation
region). Also an emulation, in Python, of the grid of Jennison and Turnbull
(2000, Section 19.2) used by src/condpower_algo.h, written from the same
formulas, to check the C++ code point by point."""
import numpy as np
from scipy import stats


def jt_grid(mu, sd, a, b, r):
    i = np.arange(1, 6 * r)
    v = np.where(i < r, -3 - 4 * np.log(r / np.maximum(i, 1)),
                 np.where(i <= 5 * r, -3 + 3 * (i - r) / (2 * r),
                          3 + 4 * np.log(r / np.maximum(6 * r - i, 1))))
    zz = mu + sd * v
    lo, hi = max(a, zz[0]), min(b, zz[-1])
    if not lo < hi:
        return np.array([]), np.array([])
    p = np.r_[lo, zz[(zz > lo) & (zz < hi)], hi]
    h = np.diff(p)
    x = np.empty(2 * len(p) - 1)
    x[0::2] = p
    x[1::2] = (p[:-1] + p[1:]) / 2
    w = np.zeros_like(x)
    w[0:-1:2] += h / 6
    w[2::2] += h / 6
    w[1::2] = 4 * h / 6
    return x, w


def uniform_grid(mu, sd, a, b, n=6001):
    lo, hi = max(a, mu - 12 * sd), min(b, mu + 12 * sd)
    if not lo < hi:
        return np.array([]), np.array([])
    x = np.linspace(lo, hi, n)
    w = np.full(n, 2.0)
    w[1:-1:2] = 4.0
    w[0] = w[-1] = 1.0
    return x, w * (x[1] - x[0]) / 3


def cond_power(z, info_j, info, theta, lower, upper, grid):
    """info, lower, upper: the later looks (Z scale). grid(mu, sd, a, b)."""
    info = np.asarray(info, float)
    lower = np.asarray(lower, float)
    upper = np.asarray(upper, float)
    nk = len(info)
    s_j = z * np.sqrt(info_j)
    a = lower * np.sqrt(info) - s_j
    b = upper * np.sqrt(info) - s_j
    d1 = info[0] - info_j
    m1, s1 = theta * d1, np.sqrt(d1)
    cp = stats.norm.sf((b[0] - m1) / s1)
    if nk == 1:
        return cp
    x, w = grid(m1, s1, a[0], b[0])
    g = stats.norm.pdf(x, m1, s1)
    for k in range(1, nk):
        if len(x) == 0:
            break
        dk = info[k] - info[k - 1]
        mk, sk = theta * dk, np.sqrt(dk)
        cp += np.sum(w * g * stats.norm.sf((b[k] - x - mk) / sk))
        if k < nk - 1:
            dc = info[k] - info_j
            y, wy = grid(theta * dc, np.sqrt(dc), a[k], b[k])
            g = (stats.norm.pdf((y[:, None] - x[None, :] - mk) / sk) / sk) @ (w * g)
            x, w = y, wy
    return cp


def reference(z, info_j, info, theta, lower, upper):
    return cond_power(z, info_j, info, theta, lower, upper, uniform_grid)


def jt(z, info_j, info, theta, lower, upper, r):
    return cond_power(z, info_j, info, theta, lower, upper,
                      lambda m, s, a, b: jt_grid(m, s, a, b, r))
