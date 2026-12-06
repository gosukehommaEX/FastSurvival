"""Expected values of the tests of the bounds at the observed information
(FastSurvival 2.1.0, M7e), computed independently of the R and C++ code, and
the test file written from them.

Run from the root of the package (Python 3 with numpy and scipy):
    python3 -I -B tools/helpers/make_tests_m7e.py <output folder>
It writes test-gsbound_observed.R to the output folder and prints the
checks. It stops (exit status 1) when a check fails.

The bounds are those of reference() of tools/gsbound/gsbound_reference.py:
the recursion of Armitage, McPherson and Rowe on a fine uniform grid (4001
points, Simpson's rule) with the densities by sums over the grid and the
bounds by scipy.optimize.brentq, with the spending functions written again
in Python (O'Brien-Fleming type, Pocock type, Hwang-Shih-DeCani, power) at
min(I_k / I_max, 1) and all of alpha at the final look. Checks:
- the reference with 8001 points agrees to 1e-7;
- the emulation of the C++ code (emulate() of gsbound_reference.py, r = 18
  and 48) is within the tolerances used in the tests (1e-4 and 1e-5 for
  bounds below 4.5, 1e-3 and 3e-4 above), so that the tests check the C++
  code against the reference with margins;
- the bound of a look with the same information as the previous one equals
  the closed form qnorm(pnorm(c_1) - (a_2 - a_1)) (first look c_1);
- the statistics of the test of graphtest_fast(info.type = "observed") are
  0.01 away from the bounds, and the decisions follow from the rule of
  Bretz et al. (2009) with two hypotheses (weights 1/2, full transfer).
gsbound_fast() (R, mvtnorm) is compared with the reference to 1e-6, in
designs whose information increases by at least 25 per cent between looks
with finite bounds (on the PC, 2026-12-06, its bounds differed from those of
the C++ code with r = 150 by at most 1.2e-7 in these designs); the C++ code
(gsbound_core(), graphtest_fast()) with the tolerances above.
"""
import math
import os
import sys

from scipy import stats

sys.path.insert(0, os.path.join(os.getcwd(), "tools", "gsbound"))
from gsbound_reference import cumulative_alpha, emulate, reference  # noqa: E402

out_dir = sys.argv[1]
checks = []
INF = math.inf


def check(name, ok, detail=""):
    checks.append((name, bool(ok), detail))


def f(x):
    if isinstance(x, float) and math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    if isinstance(x, float) and math.isnan(x):
        return "NA"
    return format(float(x), ".17g")


def rvec(v):
    return "c(" + ", ".join(f(x) for x in v) + ")"


def tol_of(b, r):
    big = b >= 4.5
    return {18: 1e-3 if big else 1e-4, 48: 3e-4 if big else 1e-5}[r]


def ref_checked(lab, info, acum):
    b = reference(info, acum, 4001)
    b8 = reference(info, acum, 8001)
    d = max((abs(x - y) for x, y in zip(b, b8) if math.isfinite(x)), default=0.0)
    check(f"{lab}: reference with 4001 and 8001 points", d < 1e-7, f"{d:.2e}")
    return b


def emu_checked(lab, info, acum, b):
    for r in (18, 48):
        e = emulate(info, acum, r)
        ok = all((math.isfinite(x) == math.isfinite(y)) and
                 (not math.isfinite(y) or abs(x - y) < tol_of(y, r)) for x, y in zip(e, b))
        d = max((abs(x - y) for x, y in zip(e, b) if math.isfinite(y)), default=0.0)
        check(f"{lab}: emulation of the C++ code with r = {r} within the tolerance", ok,
              f"{d:.2e}")


# ---------------------------------------------------------------------------
# gsbound_fast(info = ): designs with increases of at least 25 per cent
# ---------------------------------------------------------------------------
designs = [
    ("rpact example", [205.0, 285.0, 393.0], 387.0, "OF", None, True),
    ("over-running at an interim look", [200.0, 400.0, 450.0], 387.0, "OF", None, True),
    ("under-running at the final look", [100.0, 200.0, 300.0], 400.0, "OF", None, True),
    ("last look not final", [100.0, 200.0], 400.0, "OF", None, False),
    ("Pocock", [80.0, 170.0, 260.0, 330.0], 300.0, "Pocock", None, True),
    ("HSD -2", [80.0, 170.0, 260.0, 330.0], 300.0, "HSD", -2.0, True),
    ("power 3", [80.0, 170.0, 260.0, 330.0], 300.0, "power", 3.0, True),
]
res = {}
for lab, info, imax, kind, param, final in designs:
    acum = cumulative_alpha(info, imax, 0.025, kind, param, final)
    b = ref_checked(lab, info, acum)
    emu_checked(lab, info, acum, b)
    res[lab] = dict(info=info, imax=imax, kind=kind, param=param, final=final, acum=acum, b=b)
check("over-running: the last bound is Inf", res["over-running at an interim look"]["b"][2] == INF)
check("over-running: all of alpha at the interim look",
      res["over-running at an interim look"]["acum"][1] == 0.025)
# user: cumulative proportions 0.1, 0.4, 1
acum_user = [0.0025, 0.01, 0.025]
b_user = ref_checked("user", [100.0, 200.0, 300.0], acum_user)
emu_checked("user", [100.0, 200.0, 300.0], acum_user, b_user)

# ---------------------------------------------------------------------------
# gsbound_core(): equal information, no data, five and six looks, small
# increases, a look not reached
# ---------------------------------------------------------------------------
core = [
    ("same information at look 2", [100.0, 100.0, 250.0], [0.01, 0.02, 0.025]),
]
for lab, info, imax in [
        ("no data at look 1", [0.0, 150.0, 300.0], 300.0),
        ("five looks", [60.0, 120.0, 180.0, 240.0, 300.0], 300.0),
        ("small increases", [200.0, 204.0, 208.0, 300.0], 300.0),
        ("six looks with the same information and small increases",
         [50.0, 50.0, 52.0, 100.0, 150.0, 151.0], 150.0),
        ("last look not reached", [100.0, 200.0, math.nan], 300.0)]:
    core.append((lab, info, cumulative_alpha(info, imax, 0.025, "OF", None, True)))
core_res = []
for lab, info, acum in core:
    b = ref_checked(lab, info, acum)
    emu_checked(lab, info, acum, b)
    core_res.append((lab, info, acum, b))
b_same = core_res[0][3]
c1 = stats.norm.isf(0.01)
closed = stats.norm.ppf(stats.norm.cdf(c1) - 0.01)
check("same information: the closed form", abs(b_same[1] - closed) < 1e-9,
      f"{b_same[1]:.12g} {closed:.12g}")
check("no data at look 1: Inf", core_res[1][3][0] == INF)
check("last look not reached: Inf", core_res[5][3][2] == INF)
check("six looks: Inf after all of alpha", core_res[4][3][5] == INF)

# ---------------------------------------------------------------------------
# graphtest_fast(info.type = "observed"): two hypotheses, weights 1/2, full
# transfer, O'Brien-Fleming type spending, two looks at calendar times
# ---------------------------------------------------------------------------
ev = {"H1": [[110.0, 205.0], [95.0, 190.0], [120.0, 240.0]],
      "H2": [[60.0, 150.0], [70.0, 140.0], [55.0, 160.0]]}
imax_g = {"H1": 200.0, "H2": 150.0}
bnd = {}
for h in ("H1", "H2"):
    for lev in (0.0125, 0.025):
        for s in range(3):
            info = ev[h][s]
            acum = cumulative_alpha(info, imax_g[h], lev, "OF", None, True)
            b = ref_checked(f"graph {h} level {lev} trial {s + 1}", info, acum)
            bnd[(h, lev, s)] = b
z = {"H1": [[bnd[("H1", 0.0125, 0)][0] + 0.01, 0.0],
            [bnd[("H1", 0.0125, 1)][0] - 0.01, bnd[("H1", 0.0125, 1)][1] + 0.01],
            [0.5, bnd[("H1", 0.0125, 2)][1] - 0.01]],
     "H2": [[bnd[("H2", 0.025, 0)][0] + 0.01, 0.0],
            [0.0, bnd[("H2", 0.025, 1)][1] - 0.01],
            [bnd[("H2", 0.0125, 2)][0] + 0.01, 0.0]]}
# trial 1: H1 at look 1 (level 1/2 alpha); then H2 at look 1 with alpha
check("graph trial 1: H2 below its bound at level alpha / 2",
      z["H2"][0][0] < bnd[("H2", 0.0125, 0)][0] - 0.01)
# trial 2: H1 at look 2 (level alpha / 2); H2 just below its bound at alpha
check("graph trial 2: H1 below its bound at look 1",
      z["H1"][1][0] < bnd[("H1", 0.0125, 1)][0])
# trial 3: H2 at look 1 (level alpha / 2); H1 at look 2 with alpha
check("graph trial 3: H1 above its bound at look 2 with alpha",
      z["H1"][2][1] > bnd[("H1", 0.025, 2)][1] + 0.01, f"{z['H1'][2][1] - bnd[('H1', 0.025, 2)][1]:.4f}")
check("graph trial 3: H1 below its bound at look 1 with alpha",
      z["H1"][2][0] < bnd[("H1", 0.025, 2)][0] - 0.01)
exp_bound = {"H1": [bnd[("H1", 0.0125, 0)][0], bnd[("H1", 0.0125, 1)][1],
                    bnd[("H1", 0.025, 2)][1]],
             "H2": [bnd[("H2", 0.025, 0)][0], None, bnd[("H2", 0.0125, 2)][0]]}

# ---------------------------------------------------------------------------
# Test file
# ---------------------------------------------------------------------------
t = ("# Expected values: tools/helpers/make_tests_m7e.py (Python: the recursion on\n"
     "# a fine uniform grid of tools/gsbound/gsbound_reference.py, independent of\n"
     "# the R and C++ code; see the header of that file).\n\n")
t += ("expect_bounds <- function(b, expected, tol) {\n"
      "  expect_identical(is.finite(b), is.finite(expected))\n"
      "  f <- is.finite(expected)\n"
      "  expect_lt(max(abs(b[f] - expected[f]), 0), tol)\n"
      "}\n\n")

r = res["rpact example"]
t += 'test_that("gsbound_fast computes the bounds at the observed information", {\n'
t += '  b <- gsbound_fast(info = c(205, 285, 393), info.max = 387)\n'
t += '  expect_s3_class(b, "gsbound_fast")\n'
t += ('  expect_identical(names(b), c("look", "info", "info.frac", "alpha.spent", "beta.spent",\n'
      '                              "upper", "lower", "nominal.p"))\n')
t += '  expect_equal(b$info, c(205, 285, 393))\n'
t += '  expect_equal(b$info.frac, c(205, 285, 393) / 387)\n'
t += '  expect_identical(attr(b, "info.max"), 387)\n'
t += f'  expect_equal(b$alpha.spent, {rvec(r["acum"])}, tolerance = 1e-12)\n'
t += f'  expect_bounds(b$upper, {rvec(r["b"])}, 1e-6)\n'
t += '  expect_equal(b$lower, c(-Inf, -Inf, b$upper[3]))\n'
for lab in ("over-running at an interim look", "under-running at the final look", "Pocock",
            "HSD -2", "power 3"):
    r = res[lab]
    extra = ""
    if r["kind"] != "OF":
        extra = f', sf.eff = "{r["kind"]}"'
        if r["param"] is not None:
            extra += f', param.eff = {f(r["param"])}'
    t += f'  # {lab}\n'
    t += f'  b <- gsbound_fast(info = {rvec(r["info"])}, info.max = {f(r["imax"])}{extra})\n'
    t += f'  expect_equal(b$alpha.spent, {rvec(r["acum"])}, tolerance = 1e-12)\n'
    t += f'  expect_bounds(b$upper, {rvec(r["b"])}, 1e-6)\n'
    if lab == "over-running at an interim look":
        t += '  expect_identical(b$nominal.p[3], 0)\n'
        t += '  expect_equal(b$info.frac, c(200, 400, 450) / 387)\n'
r = res["last look not final"]
t += '  # the last given look is an interim look\n'
t += '  b <- gsbound_fast(info = c(100, 200), info.max = 400, final = FALSE)\n'
t += f'  expect_equal(b$alpha.spent, {rvec(r["acum"])}, tolerance = 1e-12)\n'
t += f'  expect_bounds(b$upper, {rvec(r["b"])}, 1e-6)\n'
t += '  expect_identical(b$lower, c(-Inf, -Inf))\n'
t += '  # user: cumulative proportions of alpha at the looks\n'
t += ('  b <- gsbound_fast(info = c(100, 200, 300), sf.eff = "user",\n'
      '                    param.eff = c(0.1, 0.4, 1))\n')
t += f'  expect_bounds(b$upper, {rvec(b_user)}, 1e-6)\n'
t += '  expect_equal(b$info.frac, c(1, 2, 3) / 3)\n'
t += "})\n\n"

t += 'test_that("gsbound_fast with info equals the planned bounds at the planned information", {\n'
t += '  b1 <- gsbound_fast(info = c(100, 200, 300), info.max = 300)\n'
t += '  b2 <- gsbound_fast(info.frac = c(1, 2, 3) / 3)\n'
t += '  expect_equal(b1$upper, b2$upper, tolerance = 1e-10)\n'
t += '  expect_equal(b1$alpha.spent, b2$alpha.spent, tolerance = 1e-14)\n'
t += ('  b3 <- gsbound_fast(info = c(100, 200, 300), info.max = 300, futility = "fixed",\n'
      '                     fut.bound = c(0, 1), events = c(100, 200, 300))\n')
t += ('  b4 <- gsbound_fast(info.frac = c(1, 2, 3) / 3, futility = "fixed", fut.bound = c(0, 1),\n'
      '                     events = c(100, 200, 300))\n')
t += '  expect_equal(b3$hr.upper, b4$hr.upper, tolerance = 1e-10)\n'
t += '  expect_equal(b3$lower, b4$lower)\n'
t += ('  b5 <- gsbound_fast(info = c(100, 200), info.max = 300, final = FALSE,\n'
      '                     futility = "fixed", fut.bound = c(0, 1))\n')
t += '  expect_equal(b5$lower, c(0, 1))\n'
t += '  expect_equal(b5$upper, b3$upper[1:2], tolerance = 1e-10)\n'
t += "})\n\n"

t += 'test_that("gsbound_fast checks the arguments of the observed information", {\n'
t += ('  expect_error(gsbound_fast(info.frac = c(0.5, 1), info = c(100, 200), info.max = 200),\n'
      '               "either \'info.frac\' or \'info\'", fixed = TRUE)\n')
t += '  expect_error(gsbound_fast(), "Give \'info.frac\'", fixed = TRUE)\n'
t += ('  expect_error(gsbound_fast(info.frac = c(0.5, 1), info.max = 200),\n'
      '               "used only with \'info\'", fixed = TRUE)\n')
t += ('  expect_error(gsbound_fast(info.frac = c(0.5, 1), final = FALSE),\n'
      '               "used only with \'info\'", fixed = TRUE)\n')
t += ('  expect_error(gsbound_fast(info = c(200, 100), info.max = 200),\n'
      '               "strictly increasing", fixed = TRUE)\n')
t += ('  expect_error(gsbound_fast(info = c(0, 100), info.max = 200),\n'
      '               "positive", fixed = TRUE)\n')
t += ('  expect_error(gsbound_fast(info = c(100, 200)), "\'info.max\' must be a positive number",\n'
      '               fixed = TRUE)\n')
t += ('  expect_error(gsbound_fast(info = c(100, 200), info.max = 200, futility = "beta",\n'
      '                          mean = c(1, 2)), "not available with \'info\'", fixed = TRUE)\n')
t += ('  expect_error(gsbound_fast(info = c(100, 200), info.max = 200, corr = diag(2)),\n'
      '               "do not give it", fixed = TRUE)\n')
t += ('  expect_error(gsbound_fast(info = c(100, 200), sf.eff = "user", param.eff = c(0.3, 0.9)),\n'
      '               "must end at 1", fixed = TRUE)\n')
t += ('  expect_error(gsbound_fast(info = c(100, 200), info.max = 200, final = NA),\n'
      '               "TRUE or FALSE", fixed = TRUE)\n')
t += "})\n\n"

t += 'test_that("the C++ bounds at the observed information agree with the reference", {\n'
t += '  core <- gsbound_core\n'
for lab, info, acum, b in core_res:
    t += f'  # {lab}\n'
    t += f'  info <- {rvec(info)}\n'
    t += f'  acum <- {rvec(acum)}\n'
    t += f'  expected <- {rvec(b)}\n'
    t += '  for (r in c(18L, 48L)) {\n'
    t += '    got <- core(matrix(info, 1), matrix(acum, 1), r)[1, ]\n'
    t += '    expect_identical(is.finite(got), is.finite(expected))\n'
    t += '    f <- is.finite(expected)\n'
    t += ('    tol <- if (r == 18L) ifelse(expected[f] >= 4.5, 1e-3, 1e-4) else\n'
          '      ifelse(expected[f] >= 4.5, 3e-4, 1e-5)\n')
    t += '    expect_true(all(abs(got[f] - expected[f]) < tol))\n'
    t += '  }\n'
t += ('  # one row per sequence of information, as in graphtest_fast()\n'
      f'  info <- rbind({rvec(core_res[1][1])}, {rvec(core_res[2][1][:3])})\n'
      f'  acum <- rbind({rvec(core_res[1][2])}, {rvec([0.001, 0.005, 0.025])})\n')
t += '  both <- core(info, acum, 18L)\n'
t += '  expect_identical(both[1, ], core(info[1, , drop = FALSE], acum[1, , drop = FALSE], 18L)[1, ])\n'
t += '  expect_identical(both[2, ], core(info[2, , drop = FALSE], acum[2, , drop = FALSE], 18L)[1, ])\n'
t += "})\n\n"

t += 'test_that("graphtest_fast computes the bounds at the information of each trial", {\n'
t += '  mk <- function(z, ev) {\n'
t += ('    data.frame(sim = rep(1:3, each = 2), look = rep(1:2, 3), cutoff = rep(c(1, 2), 3),\n'
      '               logrank.z = -as.vector(t(z)), n.event = as.vector(t(ev)))\n')
t += '  }\n'
for h in ("H1", "H2"):
    zz = ", ".join(rvec(row) for row in z[h])
    ee = ", ".join(rvec(row) for row in ev[h])
    t += f'  {h.lower()} <- mk(rbind({zz}),\n'
    t += f'             rbind({ee}))\n'
t += '  g <- graph_fast(c(H1 = 0.5, H2 = 0.5), matrix(c(0, 1, 1, 0), 2))\n'
t += ('  r <- graphtest_fast(list(H1 = h1, H2 = h2), g, info.type = "observed",\n'
      '                      info.max = c(200, 150))\n')
t += '  d <- r$decisions\n'
t += '  rej <- matrix(d$rejected, 3, 2, byrow = TRUE)\n'
t += '  expect_identical(rej, rbind(c(TRUE, TRUE), c(TRUE, FALSE), c(TRUE, TRUE)))\n'
t += '  expect_identical(matrix(d$look, 3, 2, byrow = TRUE), rbind(c(1L, 1L), c(2L, NA), c(2L, 1L)))\n'
t += ('  expect_equal(matrix(d$level, 3, 2, byrow = TRUE),\n'
      '               rbind(c(0.0125, 0.025), c(0.0125, NA), c(0.025, 0.0125)))\n')
t += '  b <- matrix(d$bound, 3, 2, byrow = TRUE)\n'
t += f'  expect_lt(max(abs(b[, 1] - {rvec(exp_bound["H1"])})), 1e-4)\n'
t += (f'  expect_lt(max(abs(b[c(1, 3), 2] - {rvec([exp_bound["H2"][0], exp_bound["H2"][2]])})),'
      ' 1e-4)\n')
t += '  expect_null(r$bounds)\n'
t += '  expect_identical(r$info.type, "observed")\n'
t += '  expect_identical(r$levels$hypothesis, c("H1", "H1", "H2", "H2"))\n'
t += '  expect_equal(r$levels$level, c(0.0125, 0.025, 0.0125, 0.025))\n'
t += '  expect_equal(r$levels$info.max, c(200, 200, 150, 150))\n'
t += "})\n"

for name, ok, detail in checks:
    print(("PASS " if ok else "FAIL ") + name + ("  (" + detail + ")" if detail else ""))
n_fail = sum(1 for c in checks if not c[1])
print(f"{len(checks)} checks, {n_fail} FAIL")
if n_fail > 0:
    sys.exit(1)
with open(f"{out_dir}/test-gsbound_observed.R", "w", newline="\n") as fh:
    fh.write(t)
print(f"wrote {out_dir}/test-gsbound_observed.R")
