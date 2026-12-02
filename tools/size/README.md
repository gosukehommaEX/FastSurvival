# Checks of eventtime_fast() and size_fast()

`eventtime_fast()` and `size_fast()` (FastSurvival 2.1.0, M5) are the
simulation counterparts of `ms_event_time()` and `ms_size()` of
DesignComplexSurvival.

| File | Content |
|------|---------|
| `test_expected.py` | Inputs and expected values of `tests/testthat/test-eventtime_fast.R`: four small trials (with shared event times), the time at which the mean number of events reaches each target found by counting the events of all trials at every event time, and the time of each trial found by counting its events in order (independently of the formula of the R code, the `ceiling(d * nsim)`-th smallest event time) |
| `test_template_eventtime.R`, `make_r_test.py` | Write `tests/testthat/test-eventtime_fast.R` from the template and the output of `test_expected.py`, and read the values back from the written file (no value is copied by hand) |
| `formula_check.py` | Checks of the formula of `eventtime_fast()` and of the search of `.size_solve()` copied to Python |
| `*_output.txt` | Outputs of the runs (2026-12-02; Python 3.13, numpy 2.5.3) |

Run from this folder:

```
python3 -B test_expected.py > test_expected_output.txt
python3 -B make_r_test.py ../../tests/testthat/test-eventtime_fast.R
```

The tests of `size_fast()` (`tests/testthat/test-size_fast.R`) need no
external values: they evaluate the candidate designs directly with
`simdata_fast()`, `cutoff_fast()`, `analysis_fast()` and `graphtest_fast()`,
independently of the search, and check that the power reaches the target at
the solution and not at the candidate just below it, for each unknown.
`inst/validation/validate_size.R` does the same with more simulated trials
and compares the solutions with `ms_size()` of DesignComplexSurvival.

`formula_check.py` (output `formula_check_output.txt`) holds the checks
made in Python before R could be run: the formula of `eventtime_fast()`
copied to Python gives the expected values of both test cases, and the
search of `.size_solve()` copied to Python returns the smallest whole number,
or a value within the tolerance, at which a monotone condition holds, and
the status at the ends of the range, in 20000 random cases each (whole and
real numbers, widening factors 2 and 1.1).
