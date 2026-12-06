# Expected values of the tests of the helper functions

`pfsos_fast()`, `pwexp_fast()`, `mixexp_fast()` and `dropout_fast()` (FastSurvival
2.1.0) give parameters of the simulation models of `simdata_fast()`. The files
in this folder compute the expected values of their tests in Python (numpy and
scipy), independently of the R code, and writes the test files.

| File | Content |
|------|---------|
| `make_tests_m7a.py` | Expected values and the test files `test-pfsos_fast.R`, `test-pwexp_fast.R`, `test-mixexp_fast.R` and `test-print.simargs_fast.R`. The hazards of the Markov illness-death model from `h12` use the survival function of OS with the integral computed by `scipy.integrate.quad`; the closed formula of the Pearson correlation of PFS and OS is checked against the covariance of the joint survival function of the illness-death model with constant hazards (Meller, Beyersmann and Rufibach 2019, Appendices A.1 and B) by numerical integration, and the correlation must increase with `h12` on a grid (so that the root for a given correlation is unique). Every case of the Markov model must be a model (`0 <= h01 <= lambda`, so that `h02 >= 0`); a self-check makes sure that a case with `h02 < 0` stops the script |
| `make_tests_m7a_output.txt` | Output of the run (2026-12-05): the checks and the values of the example of `solveThreeStateModel()` of TrialSimulator |
| `make_tests_m7c.py` | Expected values and the test file `test-dropout_fast.R` of `dropout_fast()` (M7c): the shape and scale of the Weibull distribution through two times by the closed form (the formula of `weibullDropout()` of TrialSimulator) and by `scipy.optimize.brentq`, checked by `scipy.stats.weibull_min` at the times and at the median; the exponential hazard checked by `scipy.stats.expon`; the piecewise exponential hazards checked by the cumulative hazard at the times. The script stops when a check fails |
| `make_tests_m7c_output.txt` | Output of the run (2026-12-05): the checks |
| `make_tests_m7d.py` | Expected values and the test file `test-pfsos_fast_gumbel.R` of `pfsos_fast(model = "gumbel")` (M7d): `theta` from Kendall's tau by `scipy.optimize.brentq` on the closed form, checked by Kendall's tau of PFS and OS computed from the joint survival function of the Gumbel copula by numerical integration (`scipy.integrate.dblquad` and `quad`: the absolutely continuous and the singular part); the medians of PFS and OS and the probability that progression comes first checked in the same way. The script stops when a check fails |
| `make_tests_m7d_output.txt` | Output of the run (2026-12-06): the checks |
| `make_tests_m7e.py` | Not a helper function: expected values and the test file `test-gsbound_observed.R` of the bounds at the observed information (M7e: `gsbound_fast(info = )`, `gsbound_core()` and `graphtest_fast(info.type = "observed")`), from `reference()` of `tools/gsbound/gsbound_reference.py` (the recursion of Armitage, McPherson and Rowe on a fine uniform grid, bounds by `scipy.optimize.brentq`); checks: the reference with 8001 points, the emulation of the C++ code within the tolerances of the tests, the closed form at a look with the same information as the previous one, and the decisions of the test of `graphtest_fast()` from the rule of Bretz et al. (2009) with statistics 0.01 away from the bounds. The script stops when a check fails |
| `make_tests_m7e_output.txt` | Output of the run (2026-12-06): the checks |

Run from the package root, with the folder of the tests as the argument:

```
python3 -I tools/helpers/make_tests_m7a.py tests/testthat
python3 -I tools/helpers/make_tests_m7c.py tests/testthat > tools/helpers/make_tests_m7c_output.txt
python3 -I tools/helpers/make_tests_m7d.py tests/testthat > tools/helpers/make_tests_m7d_output.txt
python3 -I -B tools/helpers/make_tests_m7e.py tests/testthat > tools/helpers/make_tests_m7e_output.txt
```

The comparisons with DesignComplexSurvival, TrialSimulator and simulated
data are in `inst/validation/validate_helpers.R`.
