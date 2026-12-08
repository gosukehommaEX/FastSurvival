# Check of the graphical procedure of graphtest_fast()

`graphtest_fast()` (FastSurvival 2.1.0) applies the Bonferroni-based
graphical procedure with group sequential tests to every simulated trial in
C++ (`src/graphtest_algo.h`, a header without R so that it can be compiled
alone, and the Rcpp interface `src/graphtest_core.cpp`). The C++ code looks up
the bounds of the set J of hypotheses not yet rejected; R computes the
weights w(J) by removing the hypotheses outside J in increasing order
(`R/dot-graph_weights.R`) and the bounds at the levels alpha w_i(J).

The files in this folder check the C++ code against an independent
implementation in Python that updates the graph along the path of the
rejections, as written in the equations of Bretz et al. (2009) and Maurer
and Bretz (2013) (Section 2 of Le, Yi and He 2026, arXiv:2611.27052).

Since 2026-12-05 (M7b) the futility bounds are given to the C++ code for
each trial (a matrix of trials by looks), so that bounds given as hazard
ratios can be converted with the number of events of each trial
(`futility$scale = "hr"`); with bounds on the Z scale every row holds the
same bounds.

Since 2026-12-06 (M7e) the efficacy bounds can also differ between the
trials (`graphtest_fast(info.type = "observed")`, bounds at the observed
information of each trial): the table of bounds then has one row for each set
J and trial (`Design::ntrial`), and `run_trial()` looks up the row of its own
trial. The harness checks this in a third mode, in which the bounds, the
statistics and the futility bounds of trial s are those of the case shifted
by 0.25 ((s mod 7) - 3), so that the decisions equal those of the first mode
only when every trial looks up its own bounds.

Since 2026-12-08 (J3) the futility rule can be binding
(`futility$binding = TRUE`): R computes the efficacy bounds of the hypothesis
with the futility rule at every level with the futility bounds as binding
bounds (`R/dot-gs_bounds_binding.R`, with the bounds -Inf where the futility
bounds leave no trial at the level to continue), and the C++ code is
unchanged. `size_fast()` computes futility bounds by beta spending for each
candidate design with the same function (binding) or `gsbound_fast()`
(non-binding). `test_expected_binding.py` gives the expected bounds of the
tests from the definitions, with nested quadrature over the independent
increments of the scores, and `mutation_binding.R` checks that the tests
detect changes of the R code.

| File | Content |
|------|---------|
| `graph_reference.py` | Independent reference: graph update (equations (1) and (2)), testing at each analysis with retest after a rejection, look back, futility stop, and the canonical weights w(J) |
| `make_cases.py` | Random cases: 2 to 6 hypotheses, random graphs (zero initial weights, total weight below 1, rows of the transition matrix below 1), 1 to 3 looks per hypothesis, tied and unreached analyses, missing statistics, nested bounds of a fixed family; 300 trials per case; in about half of the cases futility bounds that differ between the trials (drawn from a second generator, so that the graphs, statistics and times are those of the run of 2026-11-27); the reference decisions and the bounds of every set J |
| `to_text.py` | Writes the cases as text for the harness |
| `harness.cpp` | Compares `run_trial()` of `graphtest_algo.h` with the reference decisions, with the full table of sets and with the table filled as the trials need it (as in R); also compares the levels at the rejections; the futility bounds are those of each trial; since 2026-12-06 a third mode with bounds for each trial (shifted bounds, statistics and futility bounds) must give the decisions of the first |
| `mutation_check.sh` | Self-check: five changed copies of `graphtest_algo.h` (including the futility bound of the first look used at every look, and, since 2026-12-06, the bounds of the first trial used for every trial in the third mode) and a changed copy of `harness.cpp` (the futility bounds of the design passed in place of those of the trial) must give mismatches |
| `test_expected.py` | Expected decisions of `tests/testthat/test-graphtest_fast.R` |
| `test_expected_hr.py` | Expected decisions of the test of `futility$scale = "hr"` in `tests/testthat/test-graphtest_fast.R` (added on 2026-12-05): futility bounds converted from a hazard ratio with the number of events of each trial |
| `test_expected_hp.py` | Expected bounds of the test of `sf.eff = "HP"` in `tests/testthat/test-graphtest_fast.R` (added on 2026-12-04), from the rule of `?graphtest_fast` with bivariate normal probabilities |
| `test_expected_binding.py` | Expected bounds of `tests/testthat/test-gs_bounds_binding.R`, of the test of binding futility bounds in `tests/testthat/test-graphtest_fast.R` and of the test of beta spending in `tests/testthat/test-size_fast.R` (added on 2026-12-08): efficacy bounds with binding futility bounds, futility bounds by beta spending, and the bounds -Inf of `?graphtest_fast` |
| `mutation_binding.R` | Self-check of these tests (2026-12-08): six changes of the R code, made one at a time in a copy of the package (binding ignored by `graphtest_fast()`, no bounds -Inf when the probability of continuing is too small, half the beta in `size_fast()` with binding and with non-binding bounds, the mean statistic not turned to the benefit-positive scale, no stop when a futility bound reaches the efficacy bound), must make the named test files fail |
| `make_validation_reference.py` | Designs, statistics of the shared set of simulated trials, and the decisions and bounds of the reference for `inst/validation/validate_graph.R`, written to `inst/validation/reference/graph_*` |
| `lrstat_d1_emulation.py`, `lrstat_d1_mismatches_20261129.csv` | Check of the explanation of the differences between `graphtest_fast()` and `lrstat::fseqbon()` 0.3.4 for D1 of `validate_graph.R` (the rows of lrstat of `validate_graph_mismatches.csv` of the run of 2026-11-29) |
| `*_output.txt` | Outputs of the runs (2026-11-27, 2026-11-29 for `make_validation_reference_output.txt`, 2026-12-04 for `test_expected_hp_output.txt`, 2026-12-05 for `test_expected_hr_output.txt`, 2026-12-06 for `harness_output.txt` and `mutation_output.txt`, and 2026-12-08 for `test_expected_binding_output.txt` (Python 3.13.18, numpy 2.5.3, scipy 1.18.1) and `mutation_binding_output.txt` (R 4.6.1); Python 3.13, numpy 2.5.3, scipy 1.18.1, g++ 13 with -std=c++11) |

Run from this folder:

```
g++ -O2 -std=c++11 -o harness harness.cpp
for s in 1 2 3; do
  python3 make_cases.py $s 40 c$s.json && python3 to_text.py c$s.json c$s.txt
  ./harness c$s.txt
done
sh mutation_check.sh
export PYTHONPATH=../dcs_port/py     # gsref.py
python3 test_expected.py
python3 -B test_expected_hp.py
python3 -B test_expected_hr.py
python3 -B test_expected_binding.py
python3 -B make_validation_reference.py > make_validation_reference_output.txt
```

and, from the root of a copy of the package,

```
Rscript tools/graphtest/mutation_binding.R <root of the original package>
```

Result (2026-12-08, binding futility bounds): the bounds of
`test_expected_binding.py` (about 10 seconds) agree with those of the R code
within 1e-7, and the tests compare them within 1e-6; where
`gsbound_fast(binding = TRUE)` gives bounds, those of
`R/dot-gs_bounds_binding.R` are identical. Each of the six changes of
`mutation_binding.R` makes the named test files fail
(`mutation_binding_output.txt`).

Result (2026-12-05, with futility bounds for each trial): 36,000 trials, no
mismatch in the decisions, in the table filled as needed, or in the levels at
the rejections; each of the five changed copies gave mismatches
(`mutation_output.txt`). The run of 2026-11-27 (one futility bound for all
trials) also had no mismatch. With the change of 2026-12-05,
`test_expected.py` and `make_validation_reference.py` give the same output
as before (the five CSV files of `inst/validation/reference/` have the same
MD5).

Result (2026-12-06, with the third mode): 36,000 trials, no mismatch in the
decisions, in the table filled as needed, in the table with the bounds of
each trial (third mode), or in the levels at the rejections; each of the six
changed copies gave mismatches, the sixth (the bounds of the first trial for
every trial) 6,419 in the third mode (`mutation_output.txt`; a copy that does
not compile now stops `mutation_check.sh`). `test_expected.py`,
`test_expected_hr.py` and `make_validation_reference.py` give the same output
as before (the five CSV files have the same MD5), with
`PYTHONPATH=../dcs_port/py` for `gsref.py` (`test_expected_hr.py` is then run
without `-I`, which ignores `PYTHONPATH`).

`make_validation_reference.py` (2026-11-29, about one minute) writes the
reference data of `inst/validation/validate_graph.R` to
`inst/validation/reference/`. The statistics are drawn with fixed seeds, so
that a run writes the same CSV files (their MD5 are in
`inst/validation/reference/graph_reference_info.txt`, whose date line changes).

In the first complete run of `validate_graph.R` (2026-11-29), `lrstat::fseqbon()`
0.3.4 differed from `graphtest_fast()` only for D1, where PFS has no look at
analysis 3 (80 of the 300 shared trials with `lookback = FALSE`), while
`graphtest_fast()` agreed with the Python reference, graphicalMCP and
`gs_prob_mtp()` of DesignComplexSurvival. In the source of lrstat 0.3.4,
`fseqboncpp()` (`src/multiplicity.cpp`) passes the information and spending
times of PFS to `getBoundcpp()` with a missing value, and `getBoundcpp()`
(`src/generic_design.cpp`) then uses equally spaced values with the current
look as the last one. `lrstat_d1_emulation.py` emulates `fseqbon()` as read
and agrees with lrstat in all 300 trials; with the correct bounds of PFS it
agrees with the reference instead (`lrstat_d1_emulation_output.txt`):

```
python3 -B lrstat_d1_emulation.py ../../inst/validation/reference lrstat_d1_mismatches_20261129.csv
python3 -B lrstat_d1_emulation.py ../../inst/validation/reference lrstat_d1_mismatches_20261129.csv --correct
```

`validate_graph.R` therefore compares lrstat only up to the last analysis up
to which every hypothesis has a look at every analysis.
