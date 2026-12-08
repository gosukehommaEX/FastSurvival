"""Line-by-line Python copy of R/combtest_fast.R and its helpers (vectorized
over the trials as in R), used to check the logic of the R code against the
expected values (test_expected_output.txt) before R could be run
(rcode_copy_check.py)."""
import math
import numpy as np
from scipy import stats


def gauss_hermite(q):
    b = np.sqrt(np.arange(1, q))
    jac = np.zeros((q, q))
    jac[np.arange(q - 1), np.arange(1, q)] = b
    jac[np.arange(1, q), np.arange(q - 1)] = b
    vals, vecs = np.linalg.eigh(jac)
    return vals, vecs[0, :] ** 2


def matvec(a, w):
    # R: as.vector(a %*% w); dunnett_same_values.py replaces it by the
    # column-by-column sum of the reference BLAS dgemv
    return a @ w


def dunnett_p(c, lam, sel, gh):
    x, w = gh
    one = sel.sum(axis=1) == 1
    out = np.zeros(len(c))
    out[one] = stats.norm.sf(c[one])
    multi = ~one
    if not multi.any():
        return out
    cm = c[multi]
    sm = sel[multi, :]
    n, q = len(cm), len(x)
    hit = sm.sum(axis=0) > 0
    ul = list(dict.fromkeys(lam[hit].tolist()))
    idx = [ul.index(v) if v in ul else None for v in lam.tolist()]
    last = [max(j for j in range(len(lam)) if hit[j] and idx[j] == u) for u in range(len(ul))]
    lp = [None] * len(ul)
    acc = np.zeros((n, q))
    for j in np.nonzero(hit)[0]:
        u = idx[j]
        if lp[u] is None:
            s = math.sqrt(1 - lam[j] ** 2)
            arg = (cm[:, None] - lam[j] * x[None, :]) / s
            lp[u] = stats.norm.logcdf(arg)
        acc = acc + lp[u] if sm[:, j].all() else acc + sm[:, j][:, None] * lp[u]
        if j == last[u]:
            lp[u] = None
    low = matvec(np.exp(acc), w)
    big = low < 0.5
    res = 1 - low
    if not big.all():
        res[~big] = matvec(-np.expm1(acc[~big, :]), w)
    out[multi] = res
    return out


def intersection_p(p, z, sel, test, lam=None, gh=None):
    n, h = p.shape
    ns = sel.sum(axis=1)
    use = ns > 0
    out = np.full(n, np.nan)
    if not use.any():
        return out
    if test == "dunnett":
        zm = np.where(sel, z, -np.inf)
        top = zm.max(axis=1)
        out[use] = dunnett_p(top[use], lam, sel[use, :], gh)
        return out
    pm = np.where(sel, p, np.inf)
    if test == "simes":
        srt = np.sort(pm, axis=1)
        v = np.full(n, np.inf)
        with np.errstate(invalid="ignore"):
            for j in range(h):
                v = np.minimum(v, ns / (j + 1) * srt[:, j])
        out[use] = v[use]
        return out
    mn = pm.min(axis=1)
    if test == "bonferroni":
        out[use] = np.minimum(1, ns[use] * mn[use])
    else:
        with np.errstate(divide="ignore"):
            out[use] = -np.expm1(ns[use] * np.log1p(-mn[use]))
    return out


def combtest(z, d, w, upper, sel, test, alloc=None, increments=True):
    """z, d: arrays (nsim, m, K) on the benefit-positive scale (nan = missing);
    sel: bool (nsim, m, K). Returns (rejection looks (nsim, m) with 0 = none,
    details p, z in the order of trials, intersections, looks, stage z, n_miss)."""
    nsim, m, K = z.shape
    w = np.asarray(w, float)
    cw = np.cumsum(w ** 2)
    stage = np.zeros_like(z)
    okall = np.zeros(z.shape, bool)
    qmax = stats.norm.isf(1e-100)
    n_miss = 0
    for i in range(m):
        zi = z[:, i, :]
        ok = ~np.isnan(zi)
        si = zi.copy()
        if increments and K > 1:
            di = d[:, i, :]
            zk, zp, dk, dp = zi[:, 1:], zi[:, :-1], di[:, 1:], di[:, :-1]
            with np.errstate(invalid="ignore", divide="ignore"):
                ok_k = ~np.isnan(zk) & ~np.isnan(zp) & ~np.isnan(dk) & ~np.isnan(dp) & (dp >= 0) & (dk > dp)
                val = (np.sqrt(np.maximum(dk, 0)) * zk - np.sqrt(np.maximum(dp, 0)) * zp) / np.sqrt(np.maximum(dk - dp, 0))
            ok[:, 1:] = ok_k
            si[:, 1:] = val
        si[~ok] = -qmax
        stage[:, i, :] = si
        okall[:, i, :] = ok
        n_miss += int(np.sum(~ok & sel[:, i, :]))
    if upper is None:
        comb = np.zeros_like(stage)
        acc = np.zeros((nsim, m))
        for k in range(K):
            acc = acc + w[k] * stage[:, :, k]
            comb[:, :, k] = acc / math.sqrt(cw[k])
        return np.where(okall, stage, np.nan), np.where(okall, comb, np.nan), n_miss
    ps = stats.norm.sf(stage)
    lam = None
    gh = None
    if test == "dunnett":
        r = np.resize(np.asarray(alloc if alloc is not None else [1.0], float), m)
        lam = np.sqrt(r / (1 + r))
        gh = gauss_hermite(128)
    bits = 2 ** np.arange(m)
    n_int = 2 ** m - 1
    rej_int = np.zeros((nsim, n_int), dtype=int)  # 0 = not rejected
    det_p = np.full((nsim, n_int, K), np.nan)
    det_z = np.full((nsim, n_int, K), np.nan)
    for s in range(1, n_int + 1):
        mem = np.nonzero(np.bitwise_and(s, bits) > 0)[0]
        acc = np.zeros(nsim)
        rl = np.zeros(nsim, dtype=int)
        for k in range(K):
            sk = sel[:, mem, k]
            p_int = intersection_p(ps[:, mem, k], stage[:, mem, k], sk, test,
                                   None if lam is None else lam[mem], gh)
            with np.errstate(divide="ignore"):
                zq = stats.norm.isf(p_int)
            zq = np.minimum(np.maximum(zq, -qmax), qmax)
            acc = acc + w[k] * zq
            comb = acc / math.sqrt(cw[k])
            hit = ~np.isnan(comb) & (np.nan_to_num(comb, nan=-np.inf) >= upper[k]) & (rl == 0)
            rl[hit] = k + 1
            det_p[:, s - 1, k] = p_int
            det_z[:, s - 1, k] = comb
        rej_int[:, s - 1] = rl
    rej = np.zeros((nsim, m), dtype=int)
    for j in range(m):
        cols = [c - 1 for c in range(1, n_int + 1) if c & int(bits[j])]
        sub = rej_int[:, cols]
        rej[:, j] = np.where((sub > 0).all(axis=1), sub.max(axis=1), 0)
    return rej, det_p, det_z, stage, n_miss
