"""Expected values of the tests of dropout_fast() (FastSurvival 2.1.0, M7c),
computed independently of the R code, and the test file written from them.

Run (Python 3 with numpy and scipy):
    python3 -I tools/helpers/make_tests_m7c.py <output folder>
It writes test-dropout_fast.R to the output folder and prints the checks. It
stops (exit status 1) when a check fails.

Independent computations:
- Weibull through two times (t1, p1) and (t2, p2), with the survival function
  exp(-(t / b)^a): the closed form a = log(H2 / H1) / log(t2 / t1) and
  b = t1 / H1^(1 / a), H = -log(1 - p) (the formula of weibullDropout() of
  TrialSimulator), against the shape solved by brentq from
  (t2 / t1)^a = H2 / H1; the cumulative proportions of dropout at the times
  from scipy.stats.weibull_min; the median from weibull_min.median().
- Exponential through one time: the hazard -log(1 - p) / t, checked by
  scipy.stats.expon; the median log(2) / hazard.
- Piecewise exponential: the hazards of the intervals from the differences of
  log(1 - p), checked by the cumulative hazard at the times.
"""
import sys
import math
import numpy as np
from scipy import optimize, stats

out_dir = sys.argv[1]
checks = []


def check(name, ok, detail=""):
    checks.append((name, bool(ok), detail))


# ---- Weibull ----------------------------------------------------------------
def weibull_closed(t, p):
    h1, h2 = -math.log1p(-p[0]), -math.log1p(-p[1])
    a = math.log(h2 / h1) / math.log(t[1] / t[0])
    b = t[0] / h1 ** (1.0 / a)
    return a, b


def weibull_solved(t, p):
    h1, h2 = -math.log1p(-p[0]), -math.log1p(-p[1])
    a = optimize.brentq(lambda s: s * math.log(t[1] / t[0]) - math.log(h2 / h1), 1e-6, 1e3,
                        xtol=1e-15, rtol=1e-15)
    b = t[0] * math.exp(-math.log(h1) / a)
    return a, b


def weibull_case(t, p):
    a, b = weibull_closed(t, p)
    a2, b2 = weibull_solved(t, p)
    lab = f"weibull {t} {p}"
    check(f"{lab}: closed form = brentq", abs(a - a2) < 1e-12 * a and abs(b - b2) < 1e-11 * b,
          f"shape {a:.15g} {a2:.15g}, scale {b:.15g} {b2:.15g}")
    cdf = stats.weibull_min.cdf(np.array(t), a, scale=b)
    check(f"{lab}: proportions at the times", np.max(np.abs(cdf - np.array(p))) < 1e-13, str(cdf))
    med = b * math.log(2.0) ** (1.0 / a)
    check(f"{lab}: median", abs(med - stats.weibull_min.median(a, scale=b)) < 1e-11 * med,
          f"{med:.15g}")
    return dict(shape=a, scale=b, median=med)


w1 = weibull_case((12.0, 24.0), (0.05, 0.15))
w2 = weibull_case((6.0, 24.0), (0.08, 0.15))
w3 = weibull_case((12.0, 24.0), (0.10, 0.20))
w4 = weibull_case((6.0, 24.0), (0.05, 0.15))
check("shape below 1 for (6, 24), (0.08, 0.15)", w2["shape"] < 1, f"{w2['shape']:.6g}")
check("shape above 1 for (12, 24), (0.05, 0.15)", w1["shape"] > 1, f"{w1['shape']:.6g}")


# ---- Exponential --------------------------------------------------------------
def expo_case(t, p):
    h = -math.log1p(-p) / t
    check(f"exponential {t} {p}: proportion", abs(stats.expon.cdf(t, scale=1.0 / h) - p) < 1e-14,
          f"{h:.15g}")
    return dict(hazard=h, median=math.log(2.0) / h)


e1 = expo_case(12.0, 0.10)
e2 = expo_case(12.0, 0.05)


# ---- Piecewise exponential ----------------------------------------------------
def pw_case(t, p):
    t = np.array(t, dtype=float)
    s = 1.0 - np.array(p, dtype=float)
    start = np.concatenate((np.zeros(1), t[:-1]))
    logs = np.concatenate((np.zeros(1), np.log(s)))
    h = -np.diff(logs) / (t - start)
    cum = np.cumsum(h * (t - start))
    check(f"piecewise {t.tolist()} {list(p)}: proportions",
          np.max(np.abs(1.0 - np.exp(-cum) - np.array(p))) < 1e-14, str(h))
    return h


p1 = pw_case((6.0, 12.0, 24.0), (0.02, 0.05, 0.15))
p2 = pw_case((6.0, 12.0), (0.02, 0.05))
p_one = pw_case((12.0,), (0.10,))
check("piecewise with one time = exponential", abs(p_one[0] - e1["hazard"]) < 1e-15,
      f"{p_one[0]:.17g}")


def f(x):
    return format(float(x), ".17g")


def vec(xs):
    return "c(" + ", ".join(f(x) for x in xs) + ")"


def lst(*xs):
    return "list(" + ", ".join(xs) + ")"


def p4(x):
    # print.simargs_fast() rounds to 4 significant digits and deparses
    if not (1e-3 <= abs(x) < 1e5):
        raise ValueError(f"{x} is outside the range where %.4g equals the deparse() of R")
    return format(float(x), ".4g")


hdr = ("# Expected values: tools/helpers/make_tests_m7c.py (Python, independent of the\n"
       "# R code; see the header of that file).\n\n")

t = hdr
t += 'test_that("dropout_fast gives the Weibull distribution through two times", {\n'
t += "  x <- dropout_fast(time = c(12, 24), prob = c(0.05, 0.15))\n"
t += '  expect_s3_class(x, "simargs_fast")\n'
t += '  expect_identical(names(x), c("d.dist", "d.shape", "d.scale"))\n'
t += '  expect_identical(x$d.dist, "weibull")\n'
t += f"  expect_equal(x$d.shape, {f(w1['shape'])}, tolerance = 1e-12)\n"
t += f"  expect_equal(x$d.scale, {f(w1['scale'])}, tolerance = 1e-12)\n"
t += "  # The cumulative proportions of dropout at the times\n"
t += ("  expect_equal(stats::pweibull(c(12, 24), x$d.shape, x$d.scale), c(0.05, 0.15),\n"
      "               tolerance = 1e-12)\n")
t += '  d <- attr(x, "details")\n'
t += ('  expect_identical(names(d), c("time1", "prob1", "time2", "prob2", "shape", "scale",\n'
      '                               "median"))\n')
t += f"  expect_equal(d$median, {f(w1['median'])}, tolerance = 1e-12)\n"
t += "  # A hazard of dropout that decreases with time (shape below 1)\n"
t += "  y <- dropout_fast(time = c(6, 24), prob = c(0.08, 0.15))\n"
t += f"  expect_equal(y$d.shape, {f(w2['shape'])}, tolerance = 1e-12)\n"
t += f"  expect_equal(y$d.scale, {f(w2['scale'])}, tolerance = 1e-12)\n"
t += "  expect_lt(y$d.shape, 1)\n"
t += "})\n\n"

t += 'test_that("dropout_fast gives the exponential and the piecewise exponential dropout", {\n'
t += '  x <- dropout_fast(time = 12, prob = 0.1, dist = "exponential")\n'
t += '  expect_identical(names(x), "d.hazard")\n'
t += f"  expect_equal(x$d.hazard, {f(e1['hazard'])}, tolerance = 1e-12)\n"
t += '  expect_identical(names(attr(x, "details")), c("time", "prob", "hazard", "median"))\n'
t += f'  expect_equal(attr(x, "details")$median, {f(e1["median"])}, tolerance = 1e-12)\n'
t += ('  y <- dropout_fast(time = c(6, 12, 24), prob = c(0.02, 0.05, 0.15),\n'
      '                    dist = "piecewise")\n')
t += '  expect_identical(names(y), c("d.hazard", "d.time"))\n'
t += f"  expect_equal(y$d.hazard, {vec(p1)}, tolerance = 1e-12)\n"
t += "  expect_identical(y$d.time, c(0, 6, 12, Inf))\n"
t += '  expect_identical(names(attr(y, "details")), c("start", "end", "prob", "hazard"))\n'
t += "  # The hazards of pwexp_fast() with the survival probabilities 1 - prob\n"
t += ('  z <- pwexp_fast(c(6, 12, 24), 1 - c(0.02, 0.05, 0.15), prefix = "d")\n'
      "  expect_identical(y$d.hazard, z$d.hazard)\n")
t += "  # One time: the exponential dropout, without breakpoints\n"
t += '  w <- dropout_fast(time = 12, prob = 0.1, dist = "piecewise")\n'
t += '  expect_identical(names(w), "d.hazard")\n'
t += f"  expect_equal(w$d.hazard, {f(p_one[0])}, tolerance = 1e-12)\n"
t += "  # No dropout in an interval: a zero hazard\n"
t += ('  v <- dropout_fast(time = c(6, 12), prob = c(0, 0.05), dist = "piecewise")\n'
      "  expect_equal(v$d.hazard, c(0, -log(0.95) / 6), tolerance = 1e-12)\n")
t += ('  u <- dropout_fast(time = c(6, 12), prob = c(0.05, 0.05), dist = "piecewise")\n'
      "  expect_equal(u$d.hazard, c(-log(0.95) / 6, 0), tolerance = 1e-12)\n")
t += "})\n\n"

t += 'test_that("dropout_fast keeps the structure of groups and subgroup cells", {\n'
t += "  x <- dropout_fast(c(12, 24), list(c(0.05, 0.15), c(0.10, 0.20)))\n"
t += '  expect_identical(x$d.dist, "weibull")\n'
t += f"  expect_equal(x$d.shape, {lst(f(w1['shape']), f(w3['shape']))}, tolerance = 1e-12)\n"
t += f"  expect_equal(x$d.scale, {lst(f(w1['scale']), f(w3['scale']))}, tolerance = 1e-12)\n"
t += '  expect_identical(attr(x, "details")$group, 1:2)\n'
t += '  expect_false("cell" %in% names(attr(x, "details")))\n'
t += ("  y <- dropout_fast(list(c(12, 24), c(6, 24)),\n"
      "                    list(c(0.05, 0.15), list(c(0.08, 0.15), c(0.05, 0.15))))\n")
t += (f"  expect_equal(y$d.shape, {lst(f(w1['shape']), lst(f(w2['shape']), f(w4['shape'])))},\n"
      "               tolerance = 1e-12)\n")
t += (f"  expect_equal(y$d.scale, {lst(f(w1['scale']), lst(f(w2['scale']), f(w4['scale'])))},\n"
      "               tolerance = 1e-12)\n")
t += '  expect_identical(attr(y, "details")$group, c(1L, 2L, 2L))\n'
t += '  expect_identical(attr(y, "details")$cell, c(NA, 1L, 2L))\n'
t += '  e <- dropout_fast(12, list(0.10, 0.05), dist = "exponential")\n'
t += f"  expect_equal(e$d.hazard, {lst(f(e1['hazard']), f(e2['hazard']))}, tolerance = 1e-12)\n"
t += '  p <- dropout_fast(list(12, c(6, 12)), list(0.1, c(0.02, 0.05)), dist = "piecewise")\n'
t += f"  expect_equal(p$d.hazard, {lst(f(p_one[0]), vec(p2))}, tolerance = 1e-12)\n"
t += "  expect_identical(p$d.time, list(c(0, Inf), c(0, 6, Inf)))\n"
t += "})\n\n"

t += 'test_that("dropout_fast gives arguments of simdata_fast()", {\n'
t += "  x <- dropout_fast(c(12, 24), list(c(0.05, 0.15), c(0.10, 0.20)))\n"
t += ("  base <- list(nsim = 20, n = c(50, 50), a.time = c(0, 10), a.rate = 10,\n"
      "               e.median = list(12, 18), seed = 5)\n")
t += "  d1 <- do.call(simdata_fast, c(base, x))\n"
t += ('  d2 <- do.call(simdata_fast, c(base, list(d.dist = "weibull", d.shape = x$d.shape,\n'
      "                                            d.scale = x$d.scale)))\n")
t += "  expect_identical(d1, d2)\n"
t += '  expect_false(inherits(c(base, x), "simargs_fast"))\n'
t += '  y <- dropout_fast(c(6, 12, 24), c(0.02, 0.05, 0.15), dist = "piecewise")\n'
t += "  d3 <- do.call(simdata_fast, c(base, y))\n"
t += "  d4 <- do.call(simdata_fast, c(base, list(d.hazard = y$d.hazard, d.time = y$d.time)))\n"
t += "  expect_identical(d3, d4)\n"
t += "  # The illness-death model\n"
t += ("  bi <- list(nsim = 5, n = c(50, 50), a.time = c(0, 10), a.rate = 10,\n"
      "             h01.median = list(6, 9), h02.median = 30, seed = 6)\n")
t += "  d5 <- do.call(simdata_fast, c(bi, x))\n"
t += ('  d6 <- do.call(simdata_fast, c(bi, list(d.dist = "weibull", d.shape = x$d.shape,\n'
      "                                          d.scale = x$d.scale)))\n")
t += "  expect_identical(d5, d6)\n"
t += "})\n\n"

t += 'test_that("dropout_fast checks its input", {\n'
t += '  expect_error(dropout_fast(12, 0.1), "two values")\n'
t += '  expect_error(dropout_fast(c(12, 24), c(0.1, 0.2), dist = "exponential"), "one value")\n'
t += '  expect_error(dropout_fast(c(12, 24), 0.1, dist = "piecewise"), "same length")\n'
t += '  expect_error(dropout_fast(c(24, 12), c(0.1, 0.2)), "increasing")\n'
t += '  expect_error(dropout_fast(c(0, 12), c(0.1, 0.2)), "positive")\n'
t += '  expect_error(dropout_fast(c(12, 24), c(0.2, 0.1)), "must increase")\n'
t += '  expect_error(dropout_fast(c(12, 24), c(0.1, 0.1)), "must increase")\n'
t += '  expect_error(dropout_fast(c(12, 24), c(0, 0.1)), "in \\\\(0, 1\\\\)")\n'
t += '  expect_error(dropout_fast(12, 1, dist = "exponential"), "in \\\\(0, 1\\\\)")\n'
t += '  expect_error(dropout_fast(c(6, 12), c(0.1, 0.05), dist = "piecewise"), "must not decrease")\n'
t += '  expect_error(dropout_fast(c(6, 12), c(0.1, 1), dist = "piecewise"), "\\\\[0, 1\\\\)")\n'
t += '  expect_error(dropout_fast(c(12, 24), c(0.1, 0.2), dist = "gamma"), "should be one of")\n'
t += '  expect_error(dropout_fast("a", c(0.1, 0.2)), "\'time\' must be a numeric vector")\n'
t += ('  expect_error(dropout_fast(list(c(12, 24), c(12, 24)),\n'
      '                            list(c(0.1, 0.2), c(0.1, 0.2), c(0.1, 0.2))),\n'
      '               "same number of groups")\n')
t += "})\n\n"

t += 'test_that("print.simargs_fast prints the arguments of dropout_fast()", {\n'
t += "  x <- dropout_fast(c(12, 24), c(0.05, 0.15))\n"
t += "  out <- capture.output(res <- print(x))\n"
t += "  expect_identical(res, x)\n"
t += '  expect_match(out[1], "from dropout_fast\\\\(dist = \\"weibull\\"\\\\)")\n'
t += "  expect_true(any(grepl('d.dist = \"weibull\"', out, fixed = TRUE)))\n"
t += f'  expect_true(any(grepl("d.shape = {p4(w1["shape"])}", out, fixed = TRUE)))\n'
t += f'  expect_true(any(grepl("d.scale = {p4(w1["scale"])}", out, fixed = TRUE)))\n'
t += '  expect_true(any(grepl("median", out)))\n'
t += "  y <- dropout_fast(c(12, 24), list(c(0.05, 0.15), c(0.10, 0.20)))\n"
t += "  out <- capture.output(print(y))\n"
t += (f'  expect_true(any(grepl("d.shape = list({p4(w1["shape"])}, {p4(w3["shape"])})", out,\n'
      "                         fixed = TRUE)))\n")
t += "})\n"

for name, ok, detail in checks:
    # The details in parentheses: a numpy array in brackets would give two opening
    # and two closing brackets, which check_pkg.py reads as a placeholder
    print(("PASS " if ok else "FAIL ") + name + ("  (" + detail + ")" if detail else ""))
n_fail = sum(1 for c in checks if not c[1])
print(f"{len(checks)} checks, {n_fail} FAIL")
if n_fail > 0:
    sys.exit(1)
with open(f"{out_dir}/test-dropout_fast.R", "w", newline="\n") as fh:
    fh.write(t)
print(f"wrote {out_dir}/test-dropout_fast.R")
