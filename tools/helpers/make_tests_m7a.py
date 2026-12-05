"""Expected values of the tests of pfsos_fast(), pwexp_fast() and mixexp_fast()
(FastSurvival 2.1.0, M7a), computed independently of the R code, and the test
files written from them.

Run (Python 3 with numpy and scipy):
    python3 -I tools/helpers/make_tests_m7a.py <output folder>
It writes test-pfsos_fast.R, test-pwexp_fast.R, test-mixexp_fast.R and
test-print.simargs_fast.R to the output folder and prints the checks.

Independent computations:
- "markov" with h12 given: h01 from S_OS(m) = 1/2 with the integral over
  (0, m) of exp(-lam u - h12 (m - u)) computed by scipy.integrate.quad.
- The Pearson correlation: the closed form of ?pfsos_fast is compared with
  the covariance of PFS and OS from the joint survival function of the
  illness-death model with constant hazards (Meller, Beyersmann and Rufibach
  2019, Appendices A.1 and B) by numerical integration (dblquad) and the
  variance of OS by quad; the correlation must increase with h12 on a grid
  (one root).
- "markov" with corr: brentq on the closed form, then the numerical
  correlation at the root.
- pwexp_fast(): the log survival differences; mixexp_fast(): brentq and the
  closed form of the missing median, each checked by the survival function.
"""
import sys
import math
import numpy as np
from scipy import integrate, optimize

LOG2 = math.log(2.0)
out_dir = sys.argv[1]
checks = []


def check(name, ok, detail=""):
    checks.append((name, bool(ok), detail))


# ---- illness-death model with constant hazards ----------------------------
def g_quad(lam, h12, m):
    return integrate.quad(lambda u: math.exp(-lam * u - h12 * (m - u)), 0.0, m,
                          epsabs=1e-15, epsrel=1e-13)[0]


def h01_from_h12(mp, mo, h12):
    lam = LOG2 / mp
    return (0.5 - math.exp(-lam * mo)) / g_quad(lam, h12, mo)


def rho_closed(lam, h01, h12):
    p = h01 / lam
    return (1 / lam) / math.sqrt(1 / lam ** 2 + (2 * p - p ** 2) / h12 ** 2)


def rho_numeric(h01, h02, h12):
    lam = h01 + h02

    def s_os(t):
        if abs(lam - h12) < 1e-12:
            return math.exp(-lam * t) * (1 + h01 * t)
        return math.exp(-lam * t) + h01 * (math.exp(-h12 * t) - math.exp(-lam * t)) / (lam - h12)

    def joint(t1, t2):  # P(PFS > t1, OS > t2)
        if t1 >= t2:
            return math.exp(-lam * t1)
        inner = integrate.quad(lambda u: h01 * math.exp(-lam * u - h12 * (t2 - u)), t1, t2,
                               epsabs=1e-14, epsrel=1e-12)[0]
        return math.exp(-lam * t2) + inner

    rate = min(lam, h12)
    big = 60.0 / rate
    e_os = integrate.quad(s_os, 0, big, limit=400, epsabs=1e-13)[0]
    e_os2 = 2 * integrate.quad(lambda t: t * s_os(t), 0, big, limit=400, epsabs=1e-12)[0]
    var_os = e_os2 - e_os ** 2
    # Covariance (Hougaard): integral of joint - S_PFS S_OS; split at t1 = t2
    f = lambda t2, t1: joint(t1, t2) - math.exp(-lam * t1) * s_os(t2)
    c1 = integrate.dblquad(f, 0, big, lambda t1: t1, lambda t1: big, epsabs=1e-11, epsrel=1e-10)[0]
    c2 = integrate.dblquad(f, 0, big, lambda t1: 0, lambda t1: t1, epsabs=1e-11, epsrel=1e-10)[0]
    cov = c1 + c2
    return cov / math.sqrt(var_os / lam ** 2), e_os


def markov_h12(mp, mo, h12):
    lam = LOG2 / mp
    h01 = h01_from_h12(mp, mo, h12)
    # Every case must be a model: 0 <= h01 <= lam, that is h02 >= 0 (added on
    # 2026-12-05 after two cases with h02 < 0 were used by mistake)
    if not (-1e-15 <= h01 <= lam * (1 + 1e-12)):
        raise ValueError(f"no model: medians {mp}, {mo}, h12 {h12} give h01 {h01} outside [0, {lam}]")
    return dict(h01=h01, h02=lam - h01, h12=h12, corr=rho_closed(lam, h01, h12), p=h01 / lam)


def h12_max(mp, mo):
    lam = LOG2 / mp
    a = 0.5 - math.exp(-lam * mo)
    return optimize.brentq(lambda h: g_quad(lam, h, mo) - a / lam, 1e-12, 100 * lam, xtol=1e-15,
                           rtol=1e-15)


def markov_corr(mp, mo, corr):
    lam = LOG2 / mp
    hmax = h12_max(mp, mo)
    f = lambda h: rho_closed(lam, min(h01_from_h12(mp, mo, h), lam), h) - corr
    h = optimize.brentq(f, hmax * 1e-9, hmax, xtol=1e-15, rtol=1e-15)
    return markov_h12(mp, mo, h)


# closed form against numerical correlation, and monotonicity on a grid
for mp, mo, h12 in [(4.62, 9.6, 0.12), (6, 15, 0.05), (4, 12, LOG2 / 12),
                    (5, 20, None), (LOG2 / 0.1, 12, 0.1)]:
    if h12 is None:
        h12 = 0.5 * h12_max(mp, mo)
    v = markov_h12(mp, mo, h12)
    rn, e_os = rho_numeric(v["h01"], v["h02"], v["h12"])
    check(f"corr closed vs numerical ({mp}, {mo}, {h12:.5g})", abs(rn - v["corr"]) < 1e-7,
          f"closed {v['corr']:.10f} numerical {rn:.10f}")
for mp, mo in [(4.62, 9.6), (6, 15), (4, 12), (2, 30), (10, 11)]:
    lam = LOG2 / mp
    hmax = h12_max(mp, mo)
    hs = np.linspace(hmax * 1e-4, hmax, 2000)
    r = np.array([rho_closed(lam, min(h01_from_h12(mp, mo, h), lam), h) for h in hs])
    check(f"corr increases with h12 ({mp}, {mo})", np.all(np.diff(r) > 0),
          f"range {r[0]:.4f} to {r[-1]:.4f}")

fle = [(4, 12), (6, 16), (5, 5)]
fle_v = []
for mp, mo in fle:
    lam, h02 = LOG2 / mp, LOG2 / mo
    fle_v.append(dict(h01=lam - h02, h02=h02, corr=h02 / lam, p=(lam - h02) / lam))
mk_h = [(4.62, 9.6, 0.12), (6, 15, 0.05), (LOG2 / 0.1, 12, 0.1)]
try:
    markov_h12(LOG2 / 0.1, 20, 0.1)
    rejected = False
except ValueError:
    rejected = True
check("self-check: a case with h02 < 0 is rejected (medians 6.93 and 20, h12 = 0.1)", rejected)
mk_h_v = [markov_h12(*c) for c in mk_h]
v = markov_h12(5, 5, 0.3)
check("equal medians give h01 = 0", abs(v["h01"]) < 1e-15, str(v["h01"]))
mk_c = [(4.6, 9.6, 0.65), (6, 15, 0.4), (4, 12, 4 / 12)]
mk_c_v = [markov_corr(*c) for c in mk_c]
for c, v in zip(mk_c, mk_c_v):
    rn, _ = rho_numeric(v["h01"], v["h02"], v["h12"])
    check(f"solved corr numerical ({c})", abs(rn - c[2]) < 1e-7, f"{rn:.10f}")
    # medians reproduced: S_PFS(mp) = 1/2 and S_OS(mo) = 1/2 by quad
    lam = v["h01"] + v["h02"]
    s_os = math.exp(-lam * c[1]) + v["h01"] * g_quad(lam, v["h12"], c[1])
    check(f"OS median reproduced ({c})", abs(s_os - 0.5) < 1e-12, f"{s_os:.15f}")
check("corr = median ratio gives the Fleischer model",
      abs(mk_c_v[2]["h12"] - LOG2 / 12) < 1e-12 and abs(mk_c_v[2]["h01"] - (LOG2 / 4 - LOG2 / 12)) < 1e-12,
      f"h12 {mk_c_v[2]['h12']:.15g}")
lam = LOG2 / 4
hmax412 = h12_max(4, 12)
rmax412 = hmax412 / math.sqrt(lam ** 2 + hmax412 ** 2)

# ---- piecewise exponential -----------------------------------------------
def pw(time, surv):
    t0 = np.concatenate([[0.0], time[:-1]])
    return -(np.log(surv) - np.log(np.concatenate([[1.0], surv[:-1]]))) / (np.array(time) - t0)


ts_time = np.array([0.4, 1.2, 4, 5.5, 9])
ts_surv = np.array([0.9, 0.75, 0.64, 0.42, 0.28])
pw_ts = pw(ts_time, ts_surv)
cum = np.cumsum(pw_ts * np.diff(np.concatenate([[0.0], ts_time])))
check("pwexp survival reproduced", np.max(np.abs(np.exp(-cum) - ts_surv)) < 1e-14, "")
pw_g1 = pw(np.array([6.0, 12.0]), np.array([0.8, 0.5]))
pw_g2 = pw(np.array([6.0, 12.0]), np.array([0.85, 0.6]))
pw_zero = pw(np.array([3.0, 6.0]), np.array([0.9, 0.9]))
check("pwexp zero hazard", pw_zero[1] == 0.0, str(pw_zero))

# ---- mixture of exponentials ---------------------------------------------
def mix_surv(t, prop, med):
    return sum(p * 2 ** (-t / m) for p, m in zip(prop, med))


def mix_median(prop, med):
    return optimize.brentq(lambda t: mix_surv(t, prop, med) - 0.5, min(med), max(med),
                           xtol=1e-14, rtol=1e-15)


mx1 = mix_median([0.4, 0.6], [12, 4])
mx2 = mix_median([0.2, 0.3, 0.5], [3, 8, 15])
r = 0.5 - 0.3 * 2 ** (-8 / 10)
mx3 = -8 * LOG2 / math.log(r / 0.7)
check("mixexp missing median", abs(mix_surv(8, [0.3, 0.7], [10, mx3]) - 0.5) < 1e-14, f"{mx3:.15g}")
r = 0.5 - 0.2 * 2 ** (-mx2 / 3) - 0.5 * 2 ** (-mx2 / 15)
mx4 = -mx2 * LOG2 / math.log(r / 0.3)
check("mixexp roundtrip", abs(mx4 - 8) < 1e-9, f"{mx4:.15g}")
# TrialSimulator's closed form for two components (solveMixtureExponentialDistribution)
ts_m2 = -LOG2 * 8 / math.log(1 - (0.5 - 0.3 * (1 - math.exp(-LOG2 / 10 * 8))) / (1 - 0.3))
check("mixexp equals the TrialSimulator formula", abs(ts_m2 - mx3) < 1e-12, f"{ts_m2:.15g}")


def f(x):
    return format(float(x), ".17g")


def vec(xs):
    return "c(" + ", ".join(f(x) for x in xs) + ")"


hdr = ("# Expected values: tools/helpers/make_tests_m7a.py (Python, independent of the\n"
       "# R code; see the header of that file).\n\n")

pf = hdr
pf += 'test_that("pfsos_fast gives the hazards of the Fleischer model", {\n'
for (mp, mo), v in zip(fle, fle_v):
    pf += f"  x <- pfsos_fast({f(mp)}, {f(mo)})\n"
    pf += '  expect_s3_class(x, "simargs_fast")\n'
    pf += '  expect_identical(names(x), c("h01.hazard", "h02.hazard"))\n'
    pf += f"  expect_equal(x$h01.hazard, {f(v['h01'])}, tolerance = 1e-12)\n"
    pf += f"  expect_equal(x$h02.hazard, {f(v['h02'])}, tolerance = 1e-12)\n"
    pf += '  d <- attr(x, "details")\n'
    pf += f"  expect_equal(d$corr, {f(v['corr'])}, tolerance = 1e-12)\n"
    pf += f"  expect_equal(d$prob.progression, {f(v['p'])}, tolerance = 1e-12)\n"
    pf += "  expect_equal(d$h12, d$h02)\n"
pf += "})\n\n"
pf += 'test_that("pfsos_fast agrees with ms_fleischer() of DesignComplexSurvival", {\n'
pf += '  skip_if_not_installed("DesignComplexSurvival")\n'
pf += "  m <- DesignComplexSurvival::ms_fleischer(median_pfs = 4, median_os = 12)\n"
pf += "  x <- pfsos_fast(4, 12)\n"
pf += "  expect_equal(x$h01.hazard, as.numeric(m$prog), tolerance = 1e-14)\n"
pf += "  expect_equal(x$h02.hazard, as.numeric(m$death), tolerance = 1e-14)\n"
pf += "})\n\n"
pf += 'test_that("pfsos_fast gives the Markov model from h12", {\n'
for c, v in zip(mk_h, mk_h_v):
    pf += f'  x <- pfsos_fast({f(c[0])}, {f(c[1])}, model = "markov", h12 = {f(c[2])})\n'
    pf += '  expect_identical(names(x), c("h01.hazard", "h02.hazard", "h12.hazard"))\n'
    pf += f"  expect_equal(x$h01.hazard, {f(v['h01'])}, tolerance = 1e-10)\n"
    pf += f"  expect_equal(x$h02.hazard, {f(v['h02'])}, tolerance = 1e-10)\n"
    pf += f"  expect_equal(x$h12.hazard, {f(c[2])})\n"
    pf += f'  expect_equal(attr(x, "details")$corr, {f(v["corr"])}, tolerance = 1e-10)\n'
pf += '  x <- pfsos_fast(5, 5, model = "markov", h12 = 0.3)\n'
pf += "  expect_equal(x$h01.hazard, 0)\n"
pf += '  expect_equal(attr(x, "details")$corr, 1)\n'
pf += "})\n\n"
pf += 'test_that("pfsos_fast gives the Markov model from the correlation", {\n'
for c, v in zip(mk_c, mk_c_v):
    pf += f'  x <- pfsos_fast({f(c[0])}, {f(c[1])}, model = "markov", corr = {f(c[2])})\n'
    pf += f"  expect_equal(x$h01.hazard, {f(v['h01'])}, tolerance = 1e-9)\n"
    pf += f"  expect_equal(x$h02.hazard, {f(v['h02'])}, tolerance = 1e-9)\n"
    pf += f"  expect_equal(x$h12.hazard, {f(v['h12'])}, tolerance = 1e-9)\n"
    pf += f'  expect_equal(attr(x, "details")$corr, {f(c[2])}, tolerance = 1e-10)\n'
pf += "  # the correlation of the Fleischer model gives the Fleischer model\n"
pf += '  y <- pfsos_fast(4, 12)\n'
pf += "  expect_equal(x$h01.hazard, y$h01.hazard, tolerance = 1e-9)\n"
pf += "  expect_equal(x$h12.hazard, y$h02.hazard, tolerance = 1e-9)\n"
pf += "})\n\n"
pf += 'test_that("pfsos_fast keeps the structure of groups and subgroup cells", {\n'
pf += "  x <- pfsos_fast(c(4, 6), c(12, 16))\n"
pf += "  expect_true(is.list(x$h01.hazard))\n"
pf += "  expect_length(x$h01.hazard, 2L)\n"
pf += "  expect_equal(x$h01.hazard[[2]], log(2) / 6 - log(2) / 16)\n"
pf += '  expect_identical(attr(x, "details")$group, 1:2)\n'
pf += '  expect_false("cell" %in% names(attr(x, "details")))\n'
pf += "  y <- pfsos_fast(list(4, list(5, 6)), 12)\n"
pf += "  expect_equal(y$h01.hazard[[1]], log(2) / 4 - log(2) / 12)\n"
pf += "  expect_equal(y$h01.hazard[[2]][[2]], log(2) / 6 - log(2) / 12)\n"
pf += "  expect_equal(y$h02.hazard[[2]][[1]], log(2) / 12)\n"
pf += '  expect_identical(attr(y, "details")$group, c(1L, 2L, 2L))\n'
pf += '  expect_identical(attr(y, "details")$cell, c(NA, 1L, 2L))\n'
pf += '  z <- pfsos_fast(c(4, 6), c(12, 16), model = "markov", corr = 0.5)\n'
pf += '  expect_equal(attr(z, "details")$corr, c(0.5, 0.5), tolerance = 1e-10)\n'
pf += '  expect_length(z$h12.hazard, 2L)\n'
pf += "})\n\n"
pf += 'test_that("pfsos_fast gives arguments of simdata_fast()", {\n'
pf += '  x <- pfsos_fast(c(4, 6), c(12, 16), model = "markov", corr = 0.5)\n'
pf += "  base <- list(nsim = 20, n = c(50, 50), a.time = c(0, 10), a.rate = 10, seed = 7)\n"
pf += "  d1 <- do.call(simdata_fast, c(base, x))\n"
pf += "  d2 <- do.call(simdata_fast, c(base, list(h01.hazard = x$h01.hazard,\n"
pf += "                                            h02.hazard = x$h02.hazard,\n"
pf += "                                            h12.hazard = x$h12.hazard)))\n"
pf += "  expect_identical(d1, d2)\n"
pf += '  expect_false(inherits(c(base, x), "simargs_fast"))\n'
pf += "})\n\n"
pf += 'test_that("pfsos_fast checks its input", {\n'
pf += '  expect_error(pfsos_fast(4, 12, corr = 0.5), "only with model")\n'
pf += '  expect_error(pfsos_fast(4, 12, model = "markov"), "Give one of")\n'
pf += '  expect_error(pfsos_fast(4, 12, model = "markov", corr = 0.5, h12 = 0.1), "Give one of")\n'
pf += '  expect_error(pfsos_fast(12, 4), "must not be smaller")\n'
pf += '  expect_error(pfsos_fast(-1, 4), "positive")\n'
pf += '  expect_error(pfsos_fast("a", 12), "must be numbers")\n'
pf += '  expect_error(pfsos_fast(c(4, 6), c(12, 14, 16)), "same number of groups")\n'
pf += f'  expect_error(pfsos_fast(4, 12, model = "markov", corr = {f(rmax412 + 0.01)}), "at most")\n'
pf += f'  expect_error(pfsos_fast(4, 12, model = "markov", h12 = {f(hmax412 * 1.5)}), "negative")\n'
pf += '  expect_error(pfsos_fast(5, 5, model = "markov", corr = 0.5), "larger than")\n'
pf += '  expect_error(pfsos_fast(4, 12, model = "markov", corr = 0), "in \\\\(0, 1\\\\]")\n'
pf += "})\n"

pw_t = hdr
pw_t += 'test_that("pwexp_fast gives the hazards of the survival probabilities", {\n'
pw_t += "  x <- pwexp_fast(c(0.4, 1.2, 4, 5.5, 9), c(0.9, 0.75, 0.64, 0.42, 0.28))\n"
pw_t += '  expect_s3_class(x, "simargs_fast")\n'
pw_t += '  expect_identical(names(x), c("e.hazard", "e.time"))\n'
pw_t += f"  expect_equal(x$e.hazard, {vec(pw_ts)}, tolerance = 1e-12)\n"
pw_t += "  expect_identical(x$e.time, c(0, 0.4, 1.2, 4, 5.5, Inf))\n"
pw_t += "  # the survival function of the hazards at the times\n"
pw_t += "  s <- exp(-cumsum(x$e.hazard * diff(c(0, 0.4, 1.2, 4, 5.5, 9))))\n"
pw_t += "  expect_equal(s, c(0.9, 0.75, 0.64, 0.42, 0.28), tolerance = 1e-12)\n"
pw_t += '  d <- attr(x, "details")\n'
pw_t += '  expect_identical(names(d), c("start", "end", "surv", "hazard"))\n'
pw_t += '  y <- pwexp_fast(c(3, 6), c(0.9, 0.9), prefix = "d")\n'
pw_t += '  expect_identical(names(y), c("d.hazard", "d.time"))\n'
pw_t += f"  expect_equal(y$d.hazard, {vec(pw_zero)}, tolerance = 1e-12)\n"
pw_t += "  z <- pwexp_fast(12, 0.5)\n"
pw_t += '  expect_identical(names(z), "e.hazard")\n'
pw_t += "  expect_equal(z$e.hazard, log(2) / 12)\n"
pw_t += "})\n\n"
pw_t += 'test_that("pwexp_fast keeps the structure of groups", {\n'
pw_t += "  x <- pwexp_fast(c(6, 12), list(c(0.8, 0.5), c(0.85, 0.6)))\n"
pw_t += f"  expect_equal(x$e.hazard[[1]], {vec(pw_g1)}, tolerance = 1e-12)\n"
pw_t += f"  expect_equal(x$e.hazard[[2]], {vec(pw_g2)}, tolerance = 1e-12)\n"
pw_t += "  expect_identical(x$e.time, list(c(0, 6, Inf), c(0, 6, Inf)))\n"
pw_t += '  expect_identical(attr(x, "details")$group, c(1L, 1L, 2L, 2L))\n'
pw_t += '  y <- pwexp_fast(list(12, c(6, 12)), list(0.5, c(0.85, 0.6)), prefix = "h01")\n'
pw_t += '  expect_identical(names(y), c("h01.hazard", "h01.time"))\n'
pw_t += "  expect_identical(y$h01.time[[1]], c(0, Inf))\n"
pw_t += "})\n\n"
pw_t += 'test_that("pwexp_fast gives arguments of simdata_fast()", {\n'
pw_t += "  x <- pwexp_fast(c(6, 12), list(c(0.8, 0.5), c(0.85, 0.6)))\n"
pw_t += "  base <- list(nsim = 20, n = c(50, 50), a.time = c(0, 10), a.rate = 10, seed = 3)\n"
pw_t += "  d1 <- do.call(simdata_fast, c(base, x))\n"
pw_t += "  d2 <- do.call(simdata_fast, c(base, list(e.hazard = x$e.hazard, e.time = x$e.time)))\n"
pw_t += "  expect_identical(d1, d2)\n"
pw_t += "})\n\n"
pw_t += 'test_that("pwexp_fast checks its input", {\n'
pw_t += '  expect_error(pwexp_fast(c(1, 2), 0.5), "same length")\n'
pw_t += '  expect_error(pwexp_fast(c(2, 1), c(0.8, 0.5)), "increasing")\n'
pw_t += '  expect_error(pwexp_fast(c(0, 1), c(0.8, 0.5)), "positive")\n'
pw_t += '  expect_error(pwexp_fast(c(1, 2), c(0.5, 0.8)), "must not increase")\n'
pw_t += '  expect_error(pwexp_fast(c(1, 2), c(0.5, 0)), "must not increase")\n'
pw_t += '  expect_error(pwexp_fast(1, 0.5, prefix = "x"), "prefix")\n'
pw_t += '  expect_error(pwexp_fast(list(1, 2, 3), list(0.5, 0.4)), "same number of groups")\n'
pw_t += "})\n"

mx = hdr
mx += 'test_that("mixexp_fast gives the median of a mixture", {\n'
mx += f"  expect_equal(mixexp_fast(c(0.4, 0.6), c(12, 4)), {f(mx1)}, tolerance = 1e-12)\n"
mx += f"  expect_equal(mixexp_fast(c(0.2, 0.3, 0.5), c(3, 8, 15)), {f(mx2)}, tolerance = 1e-12)\n"
mx += "  expect_equal(mixexp_fast(c(0.5, 0.5), c(7, 7)), 7)\n"
mx += "})\n\n"
mx += 'test_that("mixexp_fast gives the median of a component", {\n'
mx += f"  expect_equal(mixexp_fast(c(0.3, 0.7), c(10, NA), overall = 8), c(10, {f(mx3)}),\n"
mx += "               tolerance = 1e-12)\n"
mx += f"  expect_equal(mixexp_fast(c(0.2, 0.3, 0.5), c(3, NA, 15), overall = {f(mx2)}),\n"
mx += "               c(3, 8, 15), tolerance = 1e-9)\n"
mx += "  m <- mixexp_fast(c(0.3, 0.7), c(10, NA), overall = 8)\n"
mx += "  expect_equal(mixexp_fast(c(0.3, 0.7), m), 8, tolerance = 1e-12)\n"
mx += "})\n\n"
mx += 'test_that("mixexp_fast checks its input", {\n'
mx += '  expect_error(mixexp_fast(1, 5), "two or more")\n'
mx += '  expect_error(mixexp_fast(c(0.3, 0.6), c(5, 6)), "adding up to 1")\n'
mx += '  expect_error(mixexp_fast(c(0.3, 0.7), c(5, 6, 7)), "one value per component")\n'
mx += '  expect_error(mixexp_fast(c(0.3, 0.7), c(5, NA)), "no missing value")\n'
mx += '  expect_error(mixexp_fast(c(0.3, 0.7), c(NA, NA), overall = 5), "exactly one")\n'
mx += '  expect_error(mixexp_fast(c(0.3, 0.7), c(5, -1)), "positive")\n'
mx += '  expect_error(mixexp_fast(c(0.9, 0.1), c(1, NA), overall = 10), "No median")\n'
mx += "})\n"

pr = ("# print() of the value of pfsos_fast() and pwexp_fast(); the output is\n"
      "# captured and checked.\n\n")
pr += 'test_that("print.simargs_fast prints the arguments and the details", {\n'
pr += "  x <- pfsos_fast(c(4, 6), c(12, 16))\n"
pr += "  out <- capture.output(res <- print(x))\n"
pr += "  expect_identical(res, x)\n"
pr += '  expect_match(out[1], "from pfsos_fast\\\\(model = \\"fleischer\\"\\\\)")\n'
pr += '  expect_true(any(grepl("h01.hazard = list\\\\(0.1155, 0.0722\\\\)", out)))\n'
pr += '  expect_true(any(grepl("prob.progression", out)))\n'
pr += '  y <- pwexp_fast(c(6, 12), c(0.8, 0.5), prefix = "d")\n'
pr += "  out <- capture.output(print(y, digits = 3))\n"
pr += '  expect_true(any(grepl("d.time = c\\\\(0, 6, Inf\\\\)", out)))\n'
pr += "})\n"

for name, txt in [("test-pfsos_fast.R", pf), ("test-pwexp_fast.R", pw_t),
                  ("test-mixexp_fast.R", mx), ("test-print.simargs_fast.R", pr)]:
    with open(f"{out_dir}/{name}", "w", newline="\n") as fh:
        fh.write(txt)

for name, ok, detail in checks:
    print(("PASS " if ok else "FAIL ") + name + (" | " + detail if detail else ""))
print("h12 max (4, 12):", f(hmax412), " corr max:", f(rmax412))
print("TrialSimulator example (4.6, 9.6, corr 0.65):", {k: round(v, 6) for k, v in mk_c_v[0].items()})
print("all checks pass:", all(ok for _, ok, _ in checks))
