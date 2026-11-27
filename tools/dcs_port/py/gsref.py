"""Independent reference for the group sequential bounds of FastSurvival 2.1.0
(gsspend_fast, gsbound_fast, gsprob_fast): spending functions and the
first-crossing probabilities of statistics with independent increments,
computed by the recursion of Armitage, McPherson and Rowe (1969) on the
score scale with Simpson's rule on a fine grid, and bounds by root finding.
Written from the formulas, independently of DesignComplexSurvival."""
import numpy as np
from scipy import stats, optimize

def spend(t, alpha, typ, param=None):
    t = np.minimum(np.asarray(t, float), 1.0)
    if typ == "OF":
        return 2 * stats.norm.sf(stats.norm.isf(alpha / 2) / np.sqrt(t))
    if typ == "Pocock":
        return alpha * np.log(1 + (np.e - 1) * t)
    if typ == "HSD":
        g = param
        return alpha * t if abs(g) < 1e-12 else alpha * (1 - np.exp(-g * t)) / (1 - np.exp(-g))
    if typ == "power":
        return alpha * t ** param
    if typ == "user":
        return alpha * np.asarray(param, float)
    raise ValueError(typ)

class Recursion:
    """Density of the score S_k = Z_k sqrt(I_k) on the continuation region,
    with I_k = t_k (information fractions), drift theta per unit information
    given as the mean vector of Z (mean_k = theta_k sqrt(t_k) in general)."""
    def __init__(self, t, mean=None, ngrid=4001, width=10.0):
        self.t = np.asarray(t, float)
        self.k = len(t)
        self.mean = np.zeros(self.k) if mean is None else np.asarray(mean, float)
        self.ngrid = ngrid
        self.width = width

    def probs(self, lower, upper):
        """First-crossing probabilities above upper and below lower."""
        t = self.t; mu = self.mean * np.sqrt(t)  # mean of the score
        pu = np.zeros(self.k); pl = np.zeros(self.k)
        grid = None; dens = None
        for k in range(self.k):
            sdk = np.sqrt(t[k])
            a = lower[k] * sdk; b = upper[k] * sdk
            if k == 0:
                pu[k] = stats.norm.sf(upper[k] - self.mean[0]) if np.isfinite(upper[k]) else 0.0
                pl[k] = stats.norm.cdf(lower[k] - self.mean[0]) if np.isfinite(lower[k]) else 0.0
                lo = a if np.isfinite(a) else mu[0] - self.width * sdk
                hi = b if np.isfinite(b) else mu[0] + self.width * sdk
                grid = np.linspace(lo, hi, self.ngrid)
                dens = stats.norm.pdf(grid, mu[0], sdk)
                continue
            dt = t[k] - t[k - 1]; dmu = mu[k] - mu[k - 1]; s = np.sqrt(dt)
            w = simpson_weights(grid)
            # P(cross up at k) = int f(x) P(x + inc >= b) dx
            if np.isfinite(b):
                pu[k] = np.sum(w * dens * stats.norm.sf((b - grid - dmu) / s))
            if np.isfinite(a):
                pl[k] = np.sum(w * dens * stats.norm.cdf((a - grid - dmu) / s))
            if k < self.k - 1:
                lo = a if np.isfinite(a) else grid.min() + dmu - self.width * s
                hi = b if np.isfinite(b) else grid.max() + dmu + self.width * s
                ng = np.linspace(lo, hi, self.ngrid)
                kern = stats.norm.pdf((ng[:, None] - grid[None, :] - dmu) / s) / s
                dens = kern @ (w * dens)
                grid = ng
        return pu, pl

def simpson_weights(x):
    n = len(x); h = (x[-1] - x[0]) / (n - 1)
    w = np.ones(n); w[1:-1:2] = 4; w[2:-1:2] = 2
    return w * h / 3

def bounds(t, alpha, sf, param=None, ngrid=4001):
    t = np.asarray(t, float); K = len(t)
    acum = spend(t, alpha, sf, param); ainc = np.diff(np.concatenate([[0], acum]))
    up = np.full(K, np.inf); lo = np.full(K, -np.inf)
    for k in range(K):
        if ainc[k] <= 0:
            continue
        def f(c):
            u = up.copy(); u[k] = c
            r = Recursion(t[:k + 1], ngrid=ngrid)
            return r.probs(lo[:k + 1], u[:k + 1])[0][k] - ainc[k]
        up[k] = optimize.brentq(f, 0.0, 10.0, xtol=1e-12)
    return up

def hp_props(t, alpha, p1, ngrid=4001):
    """Cumulative proportions of alpha spent by fixed interim bounds
    z = qnorm(1 - p1) at the interim looks (Haybittle-Peto type)."""
    t = np.asarray(t, float); K = len(t)
    b = stats.norm.isf(p1)
    up = np.full(K, b); up[-1] = np.inf
    pu, _ = Recursion(t, ngrid=ngrid).probs(np.full(K, -np.inf), up)
    cum = np.cumsum(pu)
    props = cum / alpha; props[-1] = 1.0
    return props

if __name__ == "__main__":
    tt = [0.25, 0.5, 0.75, 1]
    for typ, par in [("OF", None), ("Pocock", None), ("HSD", -4)]:
        print(typ, repr(spend(tt, 0.025, typ, par).tolist()))
    tf3 = [0.5, 0.75, 1]
    print("OF bounds", bounds(tf3, 0.025, "OF").tolist())
    print("Pocock bounds 1/3", bounds([1/3, 2/3, 1], 0.025, "Pocock").tolist())
