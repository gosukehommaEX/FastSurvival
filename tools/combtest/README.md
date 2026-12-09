# Check of the closed combination test of combtest_fast()

`combtest_fast()` (FastSurvival 2.1.0) applies the inverse normal combination
test with weights fixed in advance to the increments of the log-rank
statistics of every simulated trial, and, with bounds, tests the hypotheses
by the closed testing principle with intersection tests of Bonferroni, Simes,
Sidak, or Dunnett type and hypotheses dropped at the interim looks, with the
inverse normal or (since 2026-12-08) the Fisher combination test. The R
code (`R/combtest_fast.R`, `R/dot-intersection_p.R`, `R/dot-dunnett_p.R`,
`R/dot-dunnett_lp.R`, `R/dot-gauss_hermite.R`, `R/dot-combtest_selected.R`,
`R/dot-fisher_crit.R`, `R/dot-gauss_legendre.R`) is vectorized over the
simulated trials.

The files in this folder give the expected values of
`tests/testthat/test-combtest_fast.R` from an independent implementation in
Python, written from the papers (Lehmacher and Wassmer 1999; Wassmer 2006,
equations 3.1 to 3.4; Bauer and Kieser 1999, Section 3; Simes 1986; Dunnett
1955) and from the source of rpact 5.0.0 (tag v5.0.0 on GitHub,
`R/f_analysis_multiarm.R`: `.performClosedCombinationTest()`), not from the
R code of the package.

| File | Content |
|------|---------|
| `combtest_reference.py` | Independent reference: one trial at a time, the intersections enumerated with itertools, the Sidak p-value in exact rational arithmetic, the Dunnett probability by adaptive quadrature of the one-dimensional integral, and the rejection of a hypothesis checked look by look over all its intersections |
| `test_expected.py` | Inputs and expected values of the tests (cases 1 to 7: three hypotheses with hypotheses dropped at looks 2 and 3 and the four intersection tests; missing statistics and no new events; stage-wise statistics given; Dunnett probabilities, also for thresholds far below zero; an intersection rejected at look 1 but not at look 2, and the truncation of a large statistic; Dunnett with stage-wise statistics far below zero; Dunnett probabilities with hypotheses that share an allocation ratio) |
| `test_template.R`, `make_r_test.py` | Write `tests/testthat/test-combtest_fast.R` from the template and the output of `test_expected.py`, and read the values back from the written file (no value is copied by hand) |
| `mutation_check.py` | Self-check: eleven changed copies of the reference, each with an error that an implementation could make, must change some of the expected values |
| `rcode_copy.py`, `rcode_copy_check.py` | A line-by-line copy of the R code in Python (vectorized over the trials as in R), compared with the expected values, to check the logic of the R code before it could be run in R |
| `dunnett_check.py` | Compares the one-dimensional integral of the Dunnett probabilities with the multivariate normal distribution function of scipy (a different method) and with the Gauss-Hermite rule of 128 points of the package |
| `dunnett_p_all_rows.R` | Copy of `R/dot-dunnett_p.R` before the change for speed of 2026-12-02 (commit 15221ee; MD5 72a67f5f42893adf45fe9747a853feb3), which integrates every trial |
| `dunnett_same_values.py`, `dunnett_same_values.R` | Check that the change for speed keeps the values: the code before and after the change on random inputs, bitwise in Python (with the column-by-column matrix-vector product of the reference BLAS) and by `identical()` in R, with self-checks, and `combtest_fast()` before and after the change in R (identical results and the time) |
| `before_j1/` | Copies of `R/combtest_fast.R`, `R/dot-intersection_p.R` and `R/dot-dunnett_p.R` before the change for speed of 2026-12-08 (J1; MD5 with LF line ends 04209c409440c27792888053f03dee52, 57cee731e276161d0752566a648f84b2 and 6351721a8cb73d8b09477254024b6178) |
| `shared_same_values.R` | Check in R that the change of 2026-12-08 keeps the results: `combtest_fast()` before and after the change by `identical()` on random inputs and on the calls of the timings, with self-checks, and the time of both |
| `*_output.txt` | Outputs of the runs (2026-11-30 to 2026-12-02; Python 3.13, numpy 2.5.3, scipy 1.18.1); `dunnett_same_values_R_output.txt` and `shared_same_values_R_output.txt` are written by the R scripts of the same names |

Run from this folder:

```
python3 -B test_expected.py > test_expected_output.txt
python3 -B make_r_test.py ../../tests/testthat/test-combtest_fast.R
python3 -B mutation_check.py > mutation_output.txt
python3 -B dunnett_check.py > dunnett_check_output.txt
python3 -B rcode_copy_check.py > rcode_copy_check_output.txt
python3 -B dunnett_same_values.py > dunnett_same_values_output.txt
```

Results (2026-11-30): every one of the eleven changed copies changes some
expected values (`mutation_output.txt`; about one minute). The
one-dimensional integral agrees with the multivariate normal distribution
function of scipy within 4.7e-9 (the error of its quasi-Monte Carlo
integration) and with the Gauss-Hermite rule of 128 points within 6.7e-16
(`dunnett_check_output.txt`). Before R could be run, the line-by-line copy
of the R code gave the expected values of all the cases within 3e-15
(`rcode_copy_check_output.txt`).

Change of 2026-12-01: part b of `inst/validation/validate_adapt.R` found
combined statistics of `NaN` for Dunnett intersections whose largest
stage-wise statistic was about -9. The probability was the sum of the
complements over the Gauss-Hermite nodes, and the weights add up to 1 only
up to rounding (in R slightly above 1, in numpy slightly below), so that
the probability exceeded 1 and `qnorm()` returned `NaN`. `.dunnett_p()` now
computes a probability above 0.5 as `1 - F` from the integral `F` of the
product, which is exactly 1 for such thresholds on every platform; the
line-by-line copy `rcode_copy.py` follows the change. Case 4 has the
thresholds -9 and -40 (probability 1, not above it) and the new case 6 a
Dunnett test with stage-wise statistics of -40 and -9 (finite statistics,
the truncation). The copy of the R code gives all the expected values
within 3.6e-15, the eleven changed copies still change some expected
values, and `dunnett_check_output.txt` is unchanged. The code before the
change fails the new tests: with weights that add up to less than 1 the
probability at -9 and -40 is 0.9999999999999994, not 1.

Change of 2026-12-02 (M4f): `combtest_fast()` with Dunnett intersections took
7.4 s for 10000 trials, three hypotheses and two looks
(`tools/timings/time_adapt_combtest_log.txt` of 2026-12-01), because
`.dunnett_p()` integrated every trial, also those with one selected
hypothesis, computed the matrix of `pnorm(log.p = TRUE)` for every
hypothesis even when the allocation ratios are equal, and computed both
`-expm1()` and `exp()` for every trial. It now integrates only the trials
with another number of selected hypotheses than one, computes the matrix
once for each distinct ratio (and drops it after its last hypothesis) but
adds it for each hypothesis in their order as before, does not multiply by
the selection when the hypothesis is selected in all these trials, and
computes `-expm1()` only where it is used. Each trial gets the same
arithmetic as before, so that the values do not change when the
matrix-vector product sums each row in the same order whatever the other
rows (the reference BLAS of R). `dunnett_same_values.py` finds the values
before and after the change bitwise equal in 600 random cases (61202
trials, ratios equal, two values, or all different, one to eight
hypotheses, also trials without a selected hypothesis), finds a change of
one unit in the last place and two changed copies of the new code, and
shows the time in Python on the call of the timings: 1.20 s before and
0.27 s after with three hypotheses, 6.90 s and 1.67 s with five, with the
normal distribution function evaluated 25.6 and 5.1 million times (three
hypotheses) and 163.8 and 33.3 million times (five). The new case 7 has
Dunnett probabilities with hypotheses that share a ratio (hypothesis 1
selected in every trial, and in 7b a hypothesis selected only in a trial
with one selected hypothesis); the copy of the R code gives all the
expected values of cases 1 to 7 within 3.6e-15 (cases 1 to 6 as before),
and the eleven changed copies of the reference still change some expected
values. In R, `dunnett_same_values.R` compares the code before and after
the change by `identical()` on random inputs and `combtest_fast()` on the
call of the timings, and times both
(`dunnett_same_values_R_output.txt`).

Change of 2026-12-08 (J1): with Dunnett intersections most of the time went
to the matrices of `pnorm(log.p = TRUE)` and their `exp()`, computed again
for every intersection. The intersections are now computed from the largest
to the smallest, for blocks of trials. Without details, a trial is not
computed for an intersection each of whose hypotheses belongs to an
intersection already found not rejected at any look in that trial (none of
these hypotheses can then be rejected), nor at the looks after the
rejection of the intersection, which is kept. With Dunnett intersections
the threshold of an intersection is the stage-wise statistic of one of its
selected hypotheses, so that the matrices of each look are computed once,
after the global intersection and for the trials still needed, for the
selected hypotheses of each trial (`R/dot-dunnett_lp.R`), and taken by the
other intersections. Each intersection, trial and look that is computed
gets the same arithmetic as before. `shared_same_values.R` finds the results
before and after the change identical in 120 random cases (one to six
hypotheses, one to four looks, the four intersection tests, the three kinds
of allocation ratios, random selection, missing statistics, with and
without details), also with small blocks of trials, and on the calls (c)
and (d) of `tools/timings/time_adapt_combtest.R`; a change of one unit in
the last place and two changed copies of the new code are found. In the
run recorded in `shared_same_values_R_output.txt` (development computer,
2026-12-08 16:11, R 4.6.1; medians of three alternate runs of 10000 trials
and two looks without details) the time went from 1.60 s to 1.11 s with
three hypotheses, from 9.67 s to 2.36 s with five, and from 18.26 s to
5.13 s with five and no selection; the check took 4.5 minutes.

Fisher combination test (J2, 2026-12-08): `combination = "fisher"` combines
the stage-wise p-values of the intersections into the product with the
exponents `w_k / w_1`, as `getDesignFisher()` and
`.performClosedCombinationTest()` of rpact 5.0.0 do, without truncation of
the p-values. The critical values come from `bounds` or from the cumulative
alpha spent (`R/dot-fisher_crit.R`, Gauss-Legendre panels; an error when a
critical value would increase, as in rpact). The expected values of the new
tests of `tests/testthat/test-combtest_fast.R` come from the closed form of
two looks (computed in the test) and from rpact 5.0.0 (critical values,
products and rejections of `getClosedCombinationTestResults()` for one data
set and two intersection tests), not from the R code of the package. These
tests, and the earlier test of looks at calendar times, have no
placeholders; they were added at the end of `test_template.R` as well, so
that `make_r_test.py` writes the whole test file. Part b
of `inst/validation/validate_adapt.R` compares the Fisher closed tests with
rpact on its random data sets, part c checks their familywise error rate,
and part e compares the critical values with rpact and with an independent
numerical integration.

Change of 2026-12-08 (stage-wise statistics that cannot be computed): such a
statistic (a missing statistic or number of events, or no new events) was
0, that is the p-value 0.5, so that a look without new data could reject a
hypothesis: with the statistic 2.9 at the first look, no new events at the
second and O'Brien-Fleming type bounds, the combined statistic of the
second look was 2.05 and the hypothesis was rejected. It now gets the
p-value 1 (the statistic `-qnorm(1e-100, lower.tail = FALSE)`, the
truncation), so that the stage adds no evidence against the null
hypothesis; without bounds, the stage-wise and the combined statistics of
such a look are `NA`, so that `graphtest_fast()` does not test it.
`combtest_reference.py`, `test_expected.py` (case 2) and the copy of the R
code `rcode_copy.py` follow the change, M11 of `mutation_check.py` is now
the earlier rule (the statistic 0), and a new test without placeholders
checks the rule with expected values from the formulas: a look without new
events between two looks, the Fisher combination test, and the combined
statistics of a dropped group passed to `graphtest_fast()`. In the run of
2026-12-08 (Python 3.13.18, numpy 2.5.3, scipy 1.18.1) only the values of
case 2 changed: the stage-wise and the combined statistics of the three
looks without a stage-wise statistic are `NA`, and three combined
statistics of the closed test fall from about 1 to about -16; the
decisions are the same. The eleven changed copies are all detected (M11,
the earlier rule, changes three values), and the copy of the R code gives
the same output as before (`rcode_copy_check_output.txt` unchanged).

`shared_same_values.R` and its output are the record of the check of J1:
the copies in `before_j1/` give the statistic 0 to these stages, so that
the script, run again after the change of 2026-12-08 above, finds
differences in its cases with missing statistics. In that script the third
kind of `selected`, an array of trials, hypotheses and looks, is not
accepted by `.combtest_selected()` and was replaced by no selection, so that
the selections that change at each look were not compared there; the
independent review of 2026-12-08 compared 96 further calls with selections
given as a list per look, before and after J1, and found all of them
identical.

Findings in the source of rpact 5.0.0 that the package follows:

- The intersection p-values use the hypotheses that are selected at the
  stage (the Bonferroni factor is their number); an intersection without a
  selected hypothesis is not tested at that stage.
- An intersection rejected at a stage stays rejected, and a hypothesis is
  rejected at stage k when every intersection that contains it has been
  rejected at stage k or before.
- `qnorm(1 - p)` is truncated at plus or minus `qnorm(1e-100)`
  (`C_QNORM_EPSILON`).
- The Dunnett correlation of the simulations
  (`.performClosedCombinationTestForSimulationMultiArm()`) is
  `sqrt(r_i / (1 + r_i)) sqrt(r_j / (1 + r_j))` with the planned allocation
  ratio `r`; the analysis functions use the allocation ratios of the data
  set. The argument `correlationComputation` of
  `getSimulationMultiArmSurvival()` applies only to
  `simulationType = "testStatisticBased"`.
- In the simulations, the closed test at the last stage stops evaluating the
  intersections when the global intersection is not rejected at that stage,
  so that it can differ from `getClosedCombinationTestResults()` when the
  global intersection was rejected at an earlier stage only.
