"""Expected values of the tests of pfsos_fast(model = "gumbel") (FastSurvival
2.1.0, M7d), computed independently of the R code, and the test file written
from them.

Run (Python 3 with numpy and scipy):
    python3 -I tools/helpers/make_tests_m7d.py <output folder>
It writes test-pfsos_fast_gumbel.R to the output folder and prints the checks.
It stops (exit status 1) when a check fails.

Model: the latent times T01 (progression) and T02 (death) are exponential with
the hazards a = h01 and b = h02 and have the Gumbel survival copula
    S(s, t) = P(T01 > s, T02 > t) = exp(-{(a s)^theta + (b t)^theta}^(1/theta)),
PFS = min(T01, T02) and OS = T02.

Independent computations:
- theta from Kendall's tau of PFS and OS by brentq on the closed form
  tau = 1 - (1 - r^theta) / theta, r = median.pfs / median.os (Appendix A of
  Planning/m7_design.md), and h02 = log(2) / median.os,
  h01 = (lambda^theta - h02^theta)^(1/theta), lambda = log(2) / median.pfs.
- The closed form is checked by Kendall's tau computed by numerical
  integration, tau = 4 E[Fbar(P, Y)] - 1 with Fbar(p, y) = S(p, y) for
  p <= y: the absolutely continuous part (p < y, the density of the Gumbel
  copula with exponential margins) and the singular part (P = Y = T02 when
  death comes first, with the density -dS(s, t)/dt at s = t = y), by
  scipy.integrate.dblquad and quad.
- The medians: the survival of PFS exp(-lambda t) and of OS exp(-b t) at the
  medians, with lambda computed from the hazards that are returned.
- The probability that progression comes first, 1 - r^theta, against
  1 minus the integral of the singular part.
"""
import sys
import math
from scipy import integrate, optimize

out_dir = sys.argv[1]
checks = []


def check(name, ok, detail=""):
    checks.append((name, bool(ok), detail))


def tau_closed(theta, r):
    return 1.0 - (1.0 - r ** theta) / theta


def solve_theta(mp, mo, tau):
    r = mp / mo
    if tau <= r:
        return 1.0
    return optimize.brentq(lambda th: tau_closed(th, r) - tau, 1.0, 1.0 / (1.0 - tau),
                           xtol=1e-15, rtol=1e-15)


def surv(s, t, a, b, th):
    return math.exp(-(((a * s) ** th + (b * t) ** th) ** (1.0 / th)))


def dens(p, y, a, b, th):
    # Density of (T01, T02) at (p, y): (ab)^th (py)^(th-1) S u^(1/th-2) (u^(1/th) + th - 1)
    u = (a * p) ** th + (b * y) ** th
    al = 1.0 / th
    return ((a * b) ** th * (p * y) ** (th - 1.0) * surv(p, y, a, b, th) * u ** (al - 2.0) *
            (u ** al + th - 1.0))


def sing(y, a, b, th):
    # Density of T02 = y with T01 > y: -dS(s, t)/dt at s = t = y
    u = (a ** th + b ** th) * y ** th
    return surv(y, y, a, b, th) * u ** (1.0 / th - 1.0) * b ** th * y ** (th - 1.0)


def tau_numeric(a, b, th):
    lam = (a ** th + b ** th) ** (1.0 / th)
    ymax = 60.0 / min(b, lam)
    ac, _ = integrate.dblquad(lambda p, y: surv(p, y, a, b, th) * dens(p, y, a, b, th),
                              0.0, ymax, 0.0, lambda y: y, epsabs=1e-13, epsrel=1e-11)
    sg, _ = integrate.quad(lambda y: surv(y, y, a, b, th) * sing(y, a, b, th), 0.0, ymax,
                           epsabs=1e-14, epsrel=1e-12, limit=200)
    death_first, _ = integrate.quad(lambda y: sing(y, a, b, th), 0.0, ymax, epsabs=1e-14,
                                    epsrel=1e-12, limit=200)
    return 4.0 * (ac + sg) - 1.0, 1.0 - death_first


def case(mp, mo, tau):
    lab = f"gumbel {mp} {mo} tau {tau}"
    r = mp / mo
    th = solve_theta(mp, mo, tau)
    lam = math.log(2.0) / mp
    h02 = math.log(2.0) / mo
    h01 = (lam ** th - h02 ** th) ** (1.0 / th)
    check(f"{lab}: tau of the closed form", abs(tau_closed(th, r) - tau) < 1e-14,
          f"theta {th:.17g}")
    lam2 = (h01 ** th + h02 ** th) ** (1.0 / th)
    check(f"{lab}: PFS median", abs(math.exp(-lam2 * mp) - 0.5) < 1e-14, f"{lam2:.17g}")
    check(f"{lab}: OS median", abs(math.exp(-h02 * mo) - 0.5) < 1e-15, f"{h02:.17g}")
    tn, pp = tau_numeric(h01, h02, th)
    check(f"{lab}: tau by numerical integration", abs(tn - tau) < 1e-7, f"{tn:.12g}")
    prob = 1.0 - r ** th
    check(f"{lab}: probability of progression first", abs(pp - prob) < 1e-8,
          f"{pp:.12g} {prob:.12g}")
    return dict(theta=th, h01=h01, h02=h02, prob=prob, tau=tau, mp=mp, mo=mo)


c1 = case(4.0, 12.0, 0.6)
c2 = case(6.0, 16.0, 0.6)
c3 = case(6.0, 16.0, 0.9)
c4 = case(6.0, 16.0, 0.5)
c5 = case(4.0, 12.0, 4.0 / 12.0)
check("tau = r gives theta = 1", c5["theta"] == 1.0)
check("theta = 1 gives the hazards of the Fleischer model",
      abs(c5["h01"] - (math.log(2.0) / 4.0 - math.log(2.0) / 12.0)) < 1e-15,
      f"{c5['h01']:.17g}")
check("theta increases with tau", c4["theta"] < c2["theta"] < c3["theta"])
# Self-check: a wrong closed form (r^(1/theta) instead of r^theta) is far from
# the numerical tau
wrong = 1.0 - (1.0 - (c1["mp"] / c1["mo"]) ** (1.0 / c1["theta"])) / c1["theta"]
tn1, _ = tau_numeric(c1["h01"], c1["h02"], c1["theta"])
check("self-check: a wrong closed form is detected", abs(wrong - tn1) > 1e-3,
      f"{wrong:.6g} {tn1:.6g}")


def f(x):
    return format(float(x), ".17g")


def p4(x):
    # print.simargs_fast() rounds to 4 significant digits and deparses
    if not (1e-3 <= abs(x) < 1e5):
        raise ValueError(f"{x} is outside the range where %.4g equals the deparse() of R")
    return format(float(x), ".4g")


t = ("# Expected values: tools/helpers/make_tests_m7d.py (Python, independent of the\n"
     "# R code; see the header of that file).\n\n")

t += 'test_that("pfsos_fast gives the Gumbel copula from Kendall\'s tau", {\n'
t += '  x <- pfsos_fast(4, 12, model = "gumbel", tau = 0.6)\n'
t += '  expect_s3_class(x, "simargs_fast")\n'
t += '  expect_identical(names(x), c("h01.hazard", "h02.hazard", "gumbel.theta"))\n'
t += f'  expect_equal(x$h01.hazard, {f(c1["h01"])}, tolerance = 1e-10)\n'
t += f'  expect_equal(x$h02.hazard, {f(c1["h02"])}, tolerance = 1e-12)\n'
t += f'  expect_equal(x$gumbel.theta, {f(c1["theta"])}, tolerance = 1e-10)\n'
t += '  d <- attr(x, "details")\n'
t += ('  expect_identical(names(d), c("median.pfs", "median.os", "tau", "theta", "h01",\n'
      '                               "h02", "prob.progression"))\n')
t += f'  expect_equal(d$prob.progression, {f(c1["prob"])}, tolerance = 1e-10)\n'
t += '  expect_equal(d$tau, 0.6)\n'
for c in (c2, c3, c4):
    t += f'  y <- pfsos_fast({f(c["mp"])}, {f(c["mo"])}, model = "gumbel", tau = {f(c["tau"])})\n'
    t += f'  expect_equal(y$gumbel.theta, {f(c["theta"])}, tolerance = 1e-10)\n'
    t += f'  expect_equal(y$h01.hazard, {f(c["h01"])}, tolerance = 1e-10)\n'
    t += (f'  expect_equal(attr(y, "details")$prob.progression, {f(c["prob"])},\n'
          '               tolerance = 1e-10)\n')
t += '  # tau = median.pfs / median.os: independent latent times, as "fleischer"\n'
t += '  z <- pfsos_fast(4, 12, model = "gumbel", tau = 4 / 12)\n'
t += '  expect_identical(z$gumbel.theta, 1)\n'
t += f'  expect_equal(z$h01.hazard, {f(c5["h01"])}, tolerance = 1e-12)\n'
t += '  expect_equal(z$h01.hazard, pfsos_fast(4, 12)$h01.hazard, tolerance = 1e-14)\n'
t += "})\n\n"

t += 'test_that("pfsos_fast(model = \\"gumbel\\") keeps the structure of groups and subgroup cells", {\n'
t += '  x <- pfsos_fast(c(4, 6), c(12, 16), model = "gumbel", tau = list(0.6, list(0.5, 0.9)))\n'
t += ('  expect_equal(x$gumbel.theta, list({0}, list({1}, {2})),\n'
      '               tolerance = 1e-10)\n').format(f(c1["theta"]), f(c4["theta"]), f(c3["theta"]))
t += ('  expect_equal(x$h01.hazard, list({0}, list({1}, {2})),\n'
      '               tolerance = 1e-10)\n').format(f(c1["h01"]), f(c4["h01"]), f(c3["h01"]))
t += ('  expect_equal(x$h02.hazard, list({0}, list({1}, {1})),\n'
      '               tolerance = 1e-12)\n').format(f(c1["h02"]), f(c2["h02"]))
t += '  d <- attr(x, "details")\n'
t += '  expect_identical(d$group, c(1L, 2L, 2L))\n'
t += '  expect_identical(d$cell, c(NA, 1L, 2L))\n'
t += '  expect_equal(d$tau, c(0.6, 0.5, 0.9))\n'
t += "})\n\n"

t += 'test_that("pfsos_fast(model = \\"gumbel\\") gives arguments of simdata_fast()", {\n'
t += '  x <- pfsos_fast(c(4, 6), c(12, 16), model = "gumbel", tau = 0.6)\n'
t += ('  base <- list(nsim = 5, n = c(50, 50), a.time = c(0, 10), a.rate = 10,\n'
      '               seed = 7)\n')
t += '  d1 <- do.call(simdata_fast, c(base, x))\n'
t += ('  d2 <- do.call(simdata_fast, c(base, list(h01.hazard = x$h01.hazard,\n'
      '                                           h02.hazard = x$h02.hazard,\n'
      '                                           gumbel.theta = x$gumbel.theta)))\n')
t += '  expect_identical(d1, d2)\n'
t += '  expect_true(all(d1$e1_surv_time <= d1$e2_surv_time))\n'
t += "})\n\n"

t += 'test_that("pfsos_fast(model = \\"gumbel\\") checks its input", {\n'
t += '  expect_error(pfsos_fast(4, 12, model = "gumbel"), "Give \'tau\'", fixed = TRUE)\n'
t += ('  expect_error(pfsos_fast(4, 12, tau = 0.5), "\'tau\' is used only with model",\n'
      '               fixed = TRUE)\n')
t += ('  expect_error(pfsos_fast(4, 12, model = "markov", h12 = 0.1, tau = 0.5),\n'
      '               "\'tau\' is used only with model", fixed = TRUE)\n')
t += ('  expect_error(pfsos_fast(4, 12, model = "gumbel", tau = 0.5, corr = 0.5),\n'
      '               "\'corr\' and \'h12\' are used only", fixed = TRUE)\n')
t += ('  expect_error(pfsos_fast(4, 12, model = "gumbel", tau = 0.3),\n'
      '               "\'tau\' must be in", fixed = TRUE)\n')
t += ('  expect_error(pfsos_fast(4, 12, model = "gumbel", tau = 1),\n'
      '               "\'tau\' must be in", fixed = TRUE)\n')
t += ('  expect_error(pfsos_fast(4, 12, model = "gumbel", tau = NA_real_),\n'
      '               "tau")\n')
t += ('  expect_error(pfsos_fast(6, 6, model = "gumbel", tau = 0.9),\n'
      '               "must be larger than \'median.pfs\'", fixed = TRUE)\n')
t += "})\n\n"

t += 'test_that("print.simargs_fast prints the arguments of pfsos_fast(model = \\"gumbel\\")", {\n'
t += '  x <- pfsos_fast(4, 12, model = "gumbel", tau = 0.6)\n'
t += '  out <- capture.output(res <- print(x))\n'
t += '  expect_identical(res, x)\n'
t += "  expect_true(grepl('from pfsos_fast(model = \"gumbel\")', out[1], fixed = TRUE))\n"
t += f'  expect_true(any(grepl("gumbel.theta = {p4(c1["theta"])}", out, fixed = TRUE)))\n'
t += f'  expect_true(any(grepl("h01.hazard = {p4(c1["h01"])}", out, fixed = TRUE)))\n'
t += "})\n"

for name, ok, detail in checks:
    # The details in parentheses, as in make_tests_m7c.py
    print(("PASS " if ok else "FAIL ") + name + ("  (" + detail + ")" if detail else ""))
n_fail = sum(1 for c in checks if not c[1])
print(f"{len(checks)} checks, {n_fail} FAIL")
if n_fail > 0:
    sys.exit(1)
with open(f"{out_dir}/test-pfsos_fast_gumbel.R", "w", newline="\n") as fh:
    fh.write(t)
print(f"wrote {out_dir}/test-pfsos_fast_gumbel.R")
