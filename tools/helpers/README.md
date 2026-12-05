# Expected values of the tests of the helper functions

`pfsos_fast()`, `pwexp_fast()` and `mixexp_fast()` (FastSurvival 2.1.0) give
parameters of the simulation models of `simdata_fast()`. The file in this
folder computes the expected values of their tests in Python (numpy and
scipy), independently of the R code, and writes the test files.

| File | Content |
|------|---------|
| `make_tests_m7a.py` | Expected values and the test files `test-pfsos_fast.R`, `test-pwexp_fast.R`, `test-mixexp_fast.R` and `test-print.simargs_fast.R`. The hazards of the Markov illness-death model from `h12` use the survival function of OS with the integral computed by `scipy.integrate.quad`; the closed formula of the Pearson correlation of PFS and OS is checked against the covariance of the joint survival function of the illness-death model with constant hazards (Meller, Beyersmann and Rufibach 2019, Appendices A.1 and B) by numerical integration, and the correlation must increase with `h12` on a grid (so that the root for a given correlation is unique). Every case of the Markov model must be a model (`0 <= h01 <= lambda`, so that `h02 >= 0`); a self-check makes sure that a case with `h02 < 0` stops the script |
| `make_tests_m7a_output.txt` | Output of the run (2026-12-05): the checks and the values of the example of `solveThreeStateModel()` of TrialSimulator |

Run from the package root, with the folder of the tests as the argument:

```
python3 -I tools/helpers/make_tests_m7a.py tests/testthat
```

The comparisons with DesignComplexSurvival, TrialSimulator and simulated
data are in `inst/validation/validate_helpers.R`.
