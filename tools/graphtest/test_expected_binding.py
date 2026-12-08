"""Expected bounds of the tests of binding futility bounds (FastSurvival 2.1.0,
J3): tests/testthat/test-gs_bounds_binding.R, the test of binding futility
bounds in tests/testthat/test-graphtest_fast.R and the test of beta spending
in tests/testthat/test-size_fast.R.

Written from the definitions, independently of the R code of the package:
the statistics Z_k = S_k / sqrt(t_k) of the looks have independent
increments of the score S_k (variance t_k - t_{k-1}, mean sqrt(t_k) m_k -
sqrt(t_{k-1}) m_{k-1} for the mean m of Z), and the probabilities of the
regions of two and three looks are computed by nested adaptive quadrature
(scipy.integrate.quad) of the normal densities of the increments. The bounds
are found look by look with brentq:
  efficacy bound u_k (null hypothesis): P(l_j <= Z_j < u_j for j < k,
      Z_k >= u_k) = alpha spent at look k (binding: the futility bounds l_j
      of the earlier looks enter the continuation region);
  futility bound l_k (beta spending, mean m): P(l_j <= Z_j < u_j for j < k,
      Z_k < l_k) = beta spent at look k, set to u_k when it is above u_k;
  every trial stops at look k when l_k >= u_k (the later looks then have the
      efficacy bound -inf), and every trial that continues to look k is
      rejected (u_k = -inf) when the probability of continuing to look k
      under the null hypothesis is not larger than the alpha spent at look k
      (?graphtest_fast, Details).
The spending functions are those of tools/dcs_port/py/gsref.py (Lan-DeMets
O'Brien-Fleming type: 2 - 2 Phi(z_{1 - a/2} / sqrt(t))). Writes
test_expected_binding_output.txt."""
import math
import numpy as np
from scipy import integrate, optimize, stats

INF = math.inf


def spend_of(t, a):
    return [2.0 * stats.norm.sf(stats.norm.isf(a / 2.0) / math.sqrt(x)) for x in t]


def region_prob(t, m, lows, ups):
    """P(lows[j] <= Z_j < ups[j], j = 0..K-1) for K <= 3 looks."""
    K = len(t)
    tt = [0.0] + list(t)
    mm = [0.0] + list(m)

    def inc(j):
        dt = tt[j + 1] - tt[j]
        dm = math.sqrt(tt[j + 1]) * mm[j + 1] - math.sqrt(tt[j]) * mm[j]
        return dm, math.sqrt(dt)

    def lim(j, s_prev):
        dm, sd = inc(j)
        lo = lows[j] * math.sqrt(tt[j + 1]) if lows[j] > -INF else s_prev + dm - 14 * sd
        hi = ups[j] * math.sqrt(tt[j + 1]) if ups[j] < INF else s_prev + dm + 14 * sd
        return lo, hi, dm, sd

    def f(j, s_prev):
        lo, hi, dm, sd = lim(j, s_prev)
        if j == K - 1:
            a = stats.norm.cdf((hi - s_prev - dm) / sd) if ups[j] < INF else 1.0
            b = stats.norm.cdf((lo - s_prev - dm) / sd) if lows[j] > -INF else 0.0
            return a - b
        if hi <= lo:
            return 0.0
        g = lambda s: stats.norm.pdf(s, s_prev + dm, sd) * f(j + 1, s)
        return integrate.quad(g, lo, hi, epsabs=1e-14, epsrel=1e-12, limit=200)[0]

    return f(0, 0.0)


def bounds(t, a_cum, futility, fb=None, b_cum=None, mean=None):
    K = len(t)
    a_inc = np.diff(np.concatenate([[0.0], a_cum]))
    b_inc = None if b_cum is None else np.diff(np.concatenate([[0.0], b_cum]))
    up = [INF] * K
    lo = [-INF] * K
    if futility == "fixed":
        lo[:K - 1] = list(fb)
    zero = [0.0] * K
    stop = None
    for k in range(K):
        if stop is not None:
            up[k] = -INF
            lo[k] = -INF
            continue
        if k > 0:
            p_cont = region_prob(t[:k], zero[:k], lo[:k], up[:k])
            if p_cont <= a_inc[k]:
                up[k] = -INF
                lo[k] = -INF
                stop = k
                continue
        fu = lambda x: region_prob(t[:k + 1], zero[:k + 1], lo[:k] + [x], up[:k] + [INF]) - a_inc[k]
        up[k] = optimize.brentq(fu, -8.0, 9.0, xtol=1e-13)
        if k < K - 1:
            if futility == "beta":
                fl = lambda x: region_prob(t[:k + 1], mean[:k + 1], lo[:k] + [-INF],
                                           up[:k] + [x]) - b_inc[k]
                if fl(up[k]) <= 0:
                    lo[k] = up[k]
                else:
                    lo[k] = optimize.brentq(fl, -10.0, up[k], xtol=1e-13)
            if lo[k] > up[k]:
                lo[k] = up[k]
            if lo[k] >= up[k]:
                stop = k
    if stop is None:
        lo[K - 1] = up[K - 1]
    return up, lo, (None if stop is None else stop + 1)


def rvec(x):
    def one(v):
        if v == INF:
            return "Inf"
        if v == -INF:
            return "-Inf"
        return repr(float(v))
    return "c(" + ", ".join(one(v) for v in x) + ")"


out_lines = []


def put(name, t, a_cum, futility, **kw):
    up, lo, stop = bounds(t, a_cum, futility, **kw)
    out_lines.append("%s_upper = %s" % (name, rvec(up)))
    if futility == "beta":
        out_lines.append("%s_lower = %s" % (name, rvec(lo)))
    out_lines.append("%s_stop = %s" % (name, "NA" if stop is None else str(stop)))


t2 = [0.5, 1.0]
t3 = [0.3, 0.6, 1.0]
# test-gs_bounds_binding.R
put("A", t2, spend_of(t2, 0.025), "fixed", fb=[0.5])
put("B", t2, spend_of(t2, 0.025), "fixed", fb=[3.5])
put("C", t2, spend_of(t2, 0.0125), "fixed", fb=[3.0])
put("D", t3, spend_of(t3, 0.025), "beta", b_cum=spend_of(t3, 0.1), mean=[1.2, 2.0, 2.9])
put("E", t3, spend_of(t3, 0.025), "beta", b_cum=spend_of(t3, 0.1),
    mean=[8 * math.sqrt(x) for x in t3])
# Haybittle-Peto type: nominal p-value 0.001 at look 1, the rest of 0.025 at
# look 2 (the proportions computed without futility bounds)
put("F", t2, [0.001, 0.025], "fixed", fb=[0.0])
# test-graphtest_fast.R: two hypotheses with weights 0.5 and full recycling,
# the futility bound 0.5 of H1 binding, its levels 0.0125 and 0.025
put("G1", t2, spend_of(t2, 0.0125), "fixed", fb=[0.5])
put("G2", t2, spend_of(t2, 0.025), "fixed", fb=[0.5])
# H2 (no futility rule)
put("N1", t2, spend_of(t2, 0.0125), "fixed", fb=[-INF])
put("N2", t2, spend_of(t2, 0.025), "fixed", fb=[-INF])
# the futility bound 3.0 of H1 binding: stops at level 0.025 (above the bound
# of look 1), and leaves less to continue than to spend at level 0.0125
put("S1", t2, spend_of(t2, 0.0125), "fixed", fb=[3.0])
put("S2", t2, spend_of(t2, 0.025), "fixed", fb=[3.0])
p_cont = stats.norm.cdf(stats.norm.isf(spend_of(t2, 0.0125)[0])) - stats.norm.cdf(3.0)
out_lines.append("# S1: probability of continuing to look 2 %r, alpha to spend there %r"
                 % (p_cont, spend_of(t2, 0.0125)[1] - spend_of(t2, 0.0125)[0]))
# A check of the quadrature: two looks without futility bounds against the
# bivariate normal distribution function of scipy
rho = math.sqrt(0.5)
bvn = stats.multivariate_normal(mean=[0.0, 0.0], cov=[[1.0, rho], [rho, 1.0]])
u = bounds(t2, spend_of(t2, 0.025), "fixed", fb=[-INF])[0]
chk = stats.norm.cdf(u[0]) - bvn.cdf([u[0], u[1]])
out_lines.append("# check: P(Z1 < u1, Z2 >= u2) by scipy %r, alpha spent at look 2 %r"
                 % (chk, spend_of(t2, 0.025)[1] - spend_of(t2, 0.025)[0]))

with open("test_expected_binding_output.txt", "w") as fo:
    fo.write("\n".join(out_lines) + "\n")
print("\n".join(out_lines))
