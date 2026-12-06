"""Efficacy bounds at the observed information (FastSurvival 2.1.0, M7e):
an independent reference and an emulation of src/gsbound_algo.h.

Problem: the scores S_k = Z_k sqrt(I_k) have independent increments
S_k - S_{k-1} ~ N(0, I_k - I_{k-1}) under the null hypothesis (S_0 = 0,
I_0 = 0). Given the cumulative alpha a_k, the bound c_k solves
    P(Z_1 < c_1, ..., Z_{k-1} < c_{k-1}, Z_k >= c_k) = a_k - a_{k-1},
look by look. A look with information 0 or NaN is skipped (bound inf); a
look that spends nothing has the bound inf; a look whose information equals
that of the previous look has the same score; when the alpha to spend is not
below the probability of continuing, the bound and the later bounds are NaN.

reference(): the recursion of Armitage, McPherson and Rowe on a fine uniform
grid (n points, 4001 by default, from -12 standard deviations of S_k to the
end of its continuation region, Simpson's rule), the density of the next
score by a sum over the grid (the normal kernel of the increment), and the
bound by scipy.optimize.brentq. It does not use the closed forms, the grid
of Jennison and Turnbull, nor the root finder of the C++ code.

emulate(): the algorithm of src/gsbound_algo.h, written again from its
formulas (grid of Jennison and Turnbull from tools/condpower/cp_reference.py,
grid_r(), the closed forms with bvn_upper() and cut_prob(), Newton's method
of solve_decreasing() with q_start()), to check the C++ code point by point.

Spending functions (independent of R): spend(t, alpha, type, param) for the
types "OF", "Pocock", "HSD" and "power" of gsspend_fast(), and
cumulative_alpha() for the cumulative alpha at the observed information
(the spending function at min(I_k / I_max, 1), exactly alpha at 1, and alpha
at the final look).
"""
import math
import os
import sys

import numpy as np
from scipy import optimize, special, stats

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "condpower"))
from cp_reference import jt_grid  # noqa: E402

INF = math.inf
NAN = math.nan
SQRT2 = math.sqrt(2.0)
TWOPI = 6.283185307179586


def q_upper(x):
    return 0.5 * special.erfc(np.asarray(x, dtype=float) / SQRT2)


def q_lower(x):
    return 0.5 * special.erfc(-np.asarray(x, dtype=float) / SQRT2)


def d_norm(x):
    x = np.asarray(x, dtype=float)
    return np.exp(-0.5 * x * x) / math.sqrt(2.0 * math.pi)


# ---------------------------------------------------------------------------
# Spending functions
# ---------------------------------------------------------------------------

def spend(t, alpha, kind, param=None):
    t = min(max(t, 0.0), 1.0)
    if kind == "OF":
        if t == 0.0:
            return 0.0
        return 2.0 * stats.norm.sf(stats.norm.isf(alpha / 2.0) / math.sqrt(t))
    if kind == "Pocock":
        return alpha * math.log(1.0 + (math.e - 1.0) * t)
    if kind == "HSD":
        if abs(param) < 1e-12:
            return alpha * t
        return alpha * (1.0 - math.exp(-param * t)) / (1.0 - math.exp(-param))
    if kind == "power":
        return alpha * t ** param
    raise ValueError(kind)


def cumulative_alpha(info, info_max, alpha, kind, param=None, final=True):
    """Cumulative alpha at the looks (NaN information: 0)."""
    out = []
    for v in info:
        t = 0.0 if math.isnan(v) else min(v / info_max, 1.0)
        out.append(alpha if t >= 1.0 else spend(t, alpha, kind, param))
    if final:
        out[-1] = alpha
    return out


# ---------------------------------------------------------------------------
# Independent reference
# ---------------------------------------------------------------------------

def uniform_grid(sd, upper, n):
    lo = -12.0 * sd
    hi = min(upper, 12.0 * sd)
    if not lo < hi:
        return np.array([]), np.array([])
    x = np.linspace(lo, hi, n)
    w = np.full(n, 2.0)
    w[1:-1:2] = 4.0
    w[0] = w[-1] = 1.0
    return x, w * (x[1] - x[0]) / 3.0


def kernel_density(y, x, m, sd, block=400):
    """sum_i m_i phi((y - x_i) / sd) / sd at the points y."""
    g = np.empty(len(y))
    for s in range(0, len(y), block):
        yy = y[s:s + block]
        g[s:s + block] = (d_norm((yy[:, None] - x[None, :]) / sd) @ m) / sd
    return g


def reference(info, acum, n=4001):
    k_all = len(info)
    upper = [INF] * k_all
    x, m = np.array([0.0]), np.array([1.0])
    xp, mp, dp = None, None, 0.0
    i_prev, u_cur, a_prev = 0.0, INF, 0.0
    for k in range(k_all):
        ik = info[k]
        a_inc = acum[k] - a_prev
        a_prev = max(a_prev, acum[k])
        if not ik > 0.0 or not ik >= i_prev:
            continue
        sik = math.sqrt(ik)
        dk = ik - i_prev
        same = not dk > 0.0
        if not same:
            sdk = math.sqrt(dk)

            def cross(c, x=x, m=m, sdk=sdk, sik=sik):
                return float(np.sum(m * q_upper((c * sik - x) / sdk)))
        else:
            sdp = math.sqrt(dp)

            def cross(c, xp=xp, mp=mp, sdp=sdp, sik=sik, u=u_cur):
                s = c * sik
                if not s < u:
                    return 0.0
                hi = 1.0 if u == INF else q_lower((u - xp) / sdp)
                return float(np.sum(mp * (hi - q_lower((s - xp) / sdp))))
        ck = INF
        if a_inc > 0.0:
            pc = cross(-INF)
            if pc > a_inc:
                ck = optimize.brentq(lambda c: cross(c) - a_inc, -60.0, 60.0,
                                     xtol=1e-14, rtol=1e-15, maxiter=500)
            else:
                ck = NAN
        upper[k] = ck
        if math.isnan(ck):
            for j in range(k + 1, k_all):
                upper[j] = NAN
            return upper
        if not any(info[j] > 0.0 for j in range(k + 1, k_all)):
            break
        bk = INF if ck == INF else ck * sik
        if not same:
            y, wy = uniform_grid(sik, bk, n)
            g = kernel_density(y, x, m, math.sqrt(dk))
            xp, mp, dp = x, m, dk
            x, m = y, wy * g
            u_cur, i_prev = bk, ik
        else:
            un = min(bk, u_cur)
            y, wy = uniform_grid(sik, un, n)
            g = kernel_density(y, xp, mp, math.sqrt(dp))
            x, m = y, wy * g
            u_cur = un
    return upper


# ---------------------------------------------------------------------------
# Emulation of src/gsbound_algo.h
# ---------------------------------------------------------------------------

GL_X = [
    [-0.9324695142031522, -0.6612093864662647, -0.2386191860831970],
    [-0.9815606342467191, -0.9041172563704750, -0.7699026741943050,
     -0.5873179542866171, -0.3678314989981802, -0.1252334085114692],
    [-0.9931285991850949, -0.9639719272779138, -0.9122344282513259,
     -0.8391169718222188, -0.7463319064601508, -0.6360536807265150,
     -0.5108670019508271, -0.3737060887154196, -0.2277858511416451,
     -0.07652652113349733]]
GL_W = [
    [0.1713244923791705, 0.3607615730481384, 0.4679139345726904],
    [0.04717533638651177, 0.1069393259953183, 0.1600783285433464,
     0.2031674267230659, 0.2334925365383547, 0.2491470458134029],
    [0.01761400713915212, 0.04060142980038694, 0.06267204833410906,
     0.08327674157670475, 0.1019301198172404, 0.1181945319615184,
     0.1316886384491766, 0.1420961093183821, 0.1491729864726037,
     0.1527533871307259]]


def bvn_upper(h, k, r):
    """P(X > h, Y > k), standard bivariate normal with correlation r
    (BVND of TVPACK); h and k arrays, r a number."""
    h = np.asarray(h, dtype=float)
    k = np.asarray(k, dtype=float)
    ar = abs(r)
    ng = 0 if ar < 0.3 else (1 if ar < 0.75 else 2)
    hk = h * k
    if ar < 0.925:
        hs = (h * h + k * k) / 2.0
        asr = math.asin(r)
        bvn = np.zeros_like(hk)
        for xg, wg in zip(GL_X[ng], GL_W[ng]):
            sn = math.sin(asr * (xg + 1.0) / 2.0)
            bvn = bvn + wg * np.exp((sn * hk - hs) / (1.0 - sn * sn))
            sn = math.sin(asr * (-xg + 1.0) / 2.0)
            bvn = bvn + wg * np.exp((sn * hk - hs) / (1.0 - sn * sn))
        return bvn * asr / (2.0 * TWOPI) + q_upper(h) * q_upper(k)
    if r < 0.0:
        k = -k
        hk = -hk
    bvn = np.zeros_like(hk)
    if ar < 1.0:
        as_ = (1.0 - r) * (1.0 + r)
        a = math.sqrt(as_)
        bs = (h - k) * (h - k)
        c = (4.0 - hk) / 8.0
        d = (12.0 - hk) / 16.0
        bvn = a * np.exp(-(bs / as_ + hk) / 2.0) * (
            1.0 - c * (bs - as_) * (1.0 - d * bs / 5.0) / 3.0 + c * d * as_ * as_ / 5.0)
        b = np.sqrt(bs)
        with np.errstate(over="ignore", invalid="ignore"):
            term = (np.exp(-hk / 2.0) * math.sqrt(TWOPI) * q_upper(b / a) * b *
                    (1.0 - c * bs * (1.0 - d * bs / 5.0) / 3.0))
        bvn = np.where(hk > -160.0, bvn - term, bvn)
        a = a / 2.0
        for xg, wg in zip(GL_X[ng], GL_W[ng]):
            xs = (a * (xg + 1.0)) * (a * (xg + 1.0))
            rs = math.sqrt(1.0 - xs)
            bvn = bvn + a * wg * (np.exp(-bs / (2.0 * xs) - hk / (1.0 + rs)) / rs -
                                  np.exp(-(bs / xs + hk) / 2.0) * (1.0 + c * xs * (1.0 + d * xs)))
            xs = as_ * (-xg + 1.0) * (-xg + 1.0) / 4.0
            rs = math.sqrt(1.0 - xs)
            bvn = bvn + a * wg * np.exp(-(bs / xs + hk) / 2.0) * (
                np.exp(-hk * (1.0 - rs) / (2.0 * (1.0 + rs))) / rs - (1.0 + c * xs * (1.0 + d * xs)))
        bvn = -bvn / TWOPI
    if r > 0.0:
        return bvn + q_upper(np.maximum(h, k))
    bvn = -bvn
    add = np.where(h < 0.0, q_lower(k) - q_lower(h), q_upper(h) - q_upper(k))
    return bvn + np.where(k > h, add, 0.0)


def cut_prob(ci, cu, i_s, y):
    if len(ci) == 0:
        return np.ones_like(y)
    m1 = y * ci[0] / i_s
    s1 = math.sqrt(ci[0] * (i_s - ci[0]) / i_s)
    h1 = (cu[0] - m1) / s1
    if len(ci) == 1:
        return q_lower(h1)
    m2 = y * ci[1] / i_s
    s2 = math.sqrt(ci[1] * (i_s - ci[1]) / i_s)
    h2 = (cu[1] - m2) / s2
    rho = math.sqrt(ci[0] * (i_s - ci[1]) / (ci[1] * (i_s - ci[0])))
    return bvn_upper(-h1, -h2, rho)


def q_start(p):
    up = p <= 0.5
    t = math.sqrt(-2.0 * math.log(p if up else 1.0 - p))
    x = t - (2.515517 + 0.802853 * t + 0.010328 * t * t) / (
        1.0 + 1.432788 * t + 0.189269 * t * t + 0.001308 * t * t * t)
    return x if up else -x


def solve_decreasing(f, a, p_sup):
    lo, hi = -INF, INF
    c = q_start(a / p_sup)
    for _ in range(300):
        p, dp = f(c)
        if p == a:
            return c
        if p > a:
            lo = c
        else:
            hi = c
        if hi - lo <= 1e-12:
            break
        cn = NAN
        if p > 0.0 and dp < 0.0:
            cn = c - (math.log(p) - math.log(a)) * p / dp
            if abs(cn - c) <= 1e-13:
                return cn
        if not (cn > lo and cn < hi):
            if lo == -INF:
                cn = hi - 2.0
            elif hi == INF:
                cn = lo + 2.0
            else:
                cn = 0.5 * (lo + hi)
        c = cn
    return c if (lo == -INF or hi == INF) else 0.5 * (lo + hi)


def grid_r(info, k, r):
    # the smaller relative increase to the next look with more information
    # and from the largest smaller information of an earlier look
    ratio = INF
    for j in range(k + 1, len(info)):
        if info[j] > info[k]:
            ratio = (info[j] - info[k]) / info[k]
            break
    ip = 0.0
    for j in range(k):
        if info[j] > ip and info[j] < info[k]:
            ip = info[j]
    if ip > 0.0 and (info[k] - ip) / ip < ratio:
        ratio = (info[k] - ip) / ip
    if ratio >= 0.1:
        return r
    f = math.sqrt(0.1 / ratio)
    return 4 * r if f >= 4.0 else int(math.ceil(r * f))


def emulate(info, acum, r):
    k_all = len(info)
    upper = [INF] * k_all
    x, m = np.array([0.0]), np.array([1.0])
    xp, mp, dp = np.array([]), np.array([]), 0.0
    i_prev, u_cur, a_prev = 0.0, INF, 0.0
    ci, cu = [], []
    for k in range(k_all):
        ik = info[k]
        a_inc = acum[k] - a_prev
        a_prev = acum[k] if acum[k] > a_prev else a_prev
        if not ik > 0.0 or not ik >= i_prev:
            continue
        sik = math.sqrt(ik)
        dk = ik - i_prev
        same = not dk > 0.0
        sdk = math.sqrt(dk)
        sdp = math.sqrt(dp)

        def cross(c, x=x, m=m, xp=xp, mp=mp, sdk=sdk, sdp=sdp, sik=sik, u=u_cur,
                  same=same, nci=len(ci)):
            if not same:
                t = (c * sik - x) / sdk
                return float(np.sum(m * q_upper(t))), float(-np.sum(m * d_norm(t)) * sik / sdk)
            s = c * sik
            if not s < u:
                return 0.0, 0.0
            if nci == 0:
                hi = 1.0 if u == INF else float(q_lower(u / sik))
                return hi - float(q_lower(c)), -float(d_norm(c))
            hi = 1.0 if u == INF else q_lower((u - xp) / sdp)
            t = (s - xp) / sdp
            return (float(np.sum(mp * (hi - q_lower(t)))),
                    float(-np.sum(mp * d_norm(t)) * sik / sdp))
        ck = INF
        if a_inc > 0.0:
            pc = cross(-INF)[0]
            ck = solve_decreasing(cross, a_inc, pc) if pc > a_inc else NAN
        upper[k] = ck
        if math.isnan(ck):
            for j in range(k + 1, k_all):
                upper[j] = NAN
            return upper
        if not any(info[j] > 0.0 for j in range(k + 1, k_all)):
            break
        bk = INF if ck == INF else ck * sik
        rk = grid_r(info, k, r)
        if not same:
            if i_prev > 0.0 and u_cur < INF:
                ci.append(i_prev)
                cu.append(u_cur)
            y, wy = jt_grid(0.0, sik, -INF, bk, rk)
            if len(ci) <= 2:
                my = wy * d_norm(y / sik) / sik * cut_prob(ci, cu, ik, y)
            else:
                my = wy * kernel_density(y, x, m, sdk)
            xp, mp, dp = x, m, dk
            x, m = y, my
            u_cur, i_prev = bk, ik
        else:
            un = bk if bk < u_cur else u_cur
            y, wy = jt_grid(0.0, sik, -INF, un, rk)
            if len(ci) <= 2:
                my = wy * d_norm(y / sik) / sik * cut_prob(ci, cu, ik, y)
            else:
                my = wy * kernel_density(y, xp, mp, sdp)
            x, m = y, my
            u_cur = un
    return upper
