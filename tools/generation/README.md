# Check of the data generation added in FastSurvival 2.1.0

FastSurvival 2.1.0 adds to `simdata_fast()` the censoring of the first
endpoint only (`d1.*`), switching from a calendar time (`switch.start`), the
distributions of `e.dist`, the survival times of a function of the user
(`e.fun`), the distributions of the dropout (`d.dist`, `d.shape`,
`d.scale`), the Gumbel copula of the latent times of the illness-death model
(`gumbel.theta`), and the generation in one enrollment stream per simulated trial
(`adaptable = TRUE`, and more than two groups with the illness-death model or
subgroups), with the stages that change the trials after interim analyses
(`adapt_fast()`). The subject-level rules of the illness-death model are in
`src/idsubject_algo.h` (moved from `src/simdata_core_id.cpp`), and the
generation in one enrollment stream in `src/trial_rng.h` and
`src/trial_algo.h`; the three headers have no R, so that they can be compiled
alone. The files in this folder check them against independent
implementations in Python. The comparison of the simulated data with the
expected numbers of events of DesignComplexSurvival is in
`inst/validation/validate_generation.R`.

| File | Content |
|------|---------|
| `idsubject_reference.py` | Independent reference of the subject-level rules (latent times, switching before, at, and after the intermediate event, the clocks, the acceleration factor, switching from a calendar time as in `.os_avail()` of DesignComplexSurvival, the observed times with the censoring of the first endpoint only, and the Gumbel copula of the latent times by the construction of Marshall and Olkin, with the positive stable variable in the form of Chambers, Mallows and Stuck computed with mpmath at 40 digits, where the header uses the form of Kanter) |
| `idsubject_cases.py` | Random cases of one subject (flags, piecewise hazards, random numbers) and their reference values; after them a quarter as many cases of the Gumbel copula (theta 1, 10, or in (1, 10), without switching, `u_sw` = 0 in some), and then a twentieth as many with theta 50, 100, 200, or 1000 |
| `harness_idsubject.cpp` | Runs `id_subject()` and `id_observe()` of `src/idsubject_algo.h` on the cases; also runs `id_subject()` of 2.0.0 (`idsubject_2.0.0.inc`) and counts the cases without switching from a calendar time and without the copula in which the two differ (they must agree bit for bit) |
| `idsubject_2.0.0.inc` | The code removed from `src/simdata_core_id.cpp` (commit `b3f65d3`): `inv_cum_hazard()`, `event_first()`, `IdCellSpec`, and the switching rules with `id_subject()` |
| `idsubject_compare.py` | Compares the harness with the reference (times within a relative error of 1e-12, indicators exactly) |
| `mutation_check_idsubject.sh` | Self-check: seven changed copies of `src/idsubject_algo.h` must give mismatches (see the head of the script); a copy that does not compile stops the script |
| `trial_reference.py` | Independent reference of the generation in one enrollment stream: splitmix64 and xoroshiro128++, the entry times, the permuted allocation by the ranks of the keys of the patients and the simple allocation, the subgroup cells, the event times, the dropout times (the piecewise exponential, or the Weibull, lognormal or log-logistic distribution of `d.dist` from the same draw), and the stages (the accrual after a cutoff written as a chain of functions, where the header has one piecewise linear function) |
| `trial_cases.py` | Random specifications (one to four groups, subgroups, the single endpoint with the four distributions or the illness-death model with the switching rules or the Gumbel copula, the dropout with the four distributions, negative seeds, streams, and in about half of them one or two stages with cutoffs per trial, dropped and added groups, the three kinds of targets, allocation ratios, accrual rates, allowed cells, stopped follow-up, and new specifications) and their reference rows; for the specifications without stages also a copy with a stage that changes nothing |
| `harness_trial.cpp` | Runs `trial_generate()` of `src/trial_algo.h` on the specifications (an error of a stage gives the line `error <trial> <stage> <code>`); a specification written before `d.dist` or `gumbel.theta` (without the fourth number on its first line, or with 1) has the piecewise exponential dropout or no copula |
| `trial_compare.py` | Compares the rows of the harness with the reference (relative error 1e-12, and the error lines exactly) |
| `trial_noop_check.py` | Checks that a stage that changes nothing gives the rows of the specification without it, character for character (all columns but the stage) |
| `mutation_check_trial.sh` | Self-check: seventeen changed copies of `src/trial_algo.h`, `src/trial_rng.h` and `src/idsubject_algo.h` must give mismatches (see the head of the script); a copy that does not compile stops the script |
| `dropout_old_header_check.sh` | Checks that the specifications whose cells all have the piecewise exponential dropout and no copula give, character for character, the rows of the headers of 2.1.0 before `d.dist` was added (given as a folder) |
| `gumbel_old_header_check.sh` | Checks that the specifications without the copula give, character for character, the rows of the headers of 2.1.0 before `gumbel.theta` was added (given as a folder) |
| `test_expected.py` | Expected values of the tests of the generation in one enrollment stream in `tests/testthat/test-simdata_fast.R` and of the stages of `adapt_fast()` in `tests/testthat/test-adapt_fast.R` |
| `harness_output.txt`, `test_expected_output.txt` | Outputs of the runs (2026-11-30, and 2026-12-07 for `harness_output.txt`; Python 3.13, numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1, g++ 13.3 with -std=c++11) |

Run from this folder (`trial_reference.py` needs scipy for the lognormal
quantile, and `idsubject_reference.py` needs mpmath for the copula):

```
g++ -O2 -std=c++11 -o harness_idsubject harness_idsubject.cpp
for s in 1 2 3; do
  python3 -B idsubject_cases.py $s 20000 c$s.txt r$s.txt
  ./harness_idsubject c$s.txt > o$s.txt
  python3 -B idsubject_compare.py r$s.txt o$s.txt
done
sh mutation_check_idsubject.sh          # needs c1.txt and r1.txt
g++ -O2 -std=c++11 -o harness_trial harness_trial.cpp
for s in 1 2 3; do
  python3 -B trial_cases.py $s 300 tc$s
  mkdir -p to$s
  for f in tc$s/spec*.txt; do
    i=$(basename $f .txt | sed 's/spec//'); ./harness_trial $f > to$s/out$i.txt
  done
  python3 -B trial_compare.py tc$s to$s
  for f in tc$s/noop*.txt; do
    i=$(basename $f .txt | sed 's/noop//'); ./harness_trial $f > to$s/onoop$i.txt
  done
  python3 -B trial_noop_check.py tc$s to$s
done
sh dropout_old_header_check.sh OLD        # OLD: the headers before d.dist
sh gumbel_old_header_check.sh OLD2        # OLD2: the headers before gumbel.theta
cp -r tc1 tc && sh mutation_check_trial.sh   # needs tc
python3 -B test_expected.py > test_expected_output.txt
```

Result (2026-12-07, `harness_output.txt`): 60,000 subjects, no mismatch with
the reference, and no difference from `id_subject()` of 2.0.0 in the 39,121
subjects without switching from a calendar time; 18,000 subjects with the
Gumbel copula (9,016 with the intermediate event first, 901 with `u_sw` = 0),
3,000 of them with theta of 50, 100, 200 or 1000, no mismatch (the times agree
within 3e-14, and within 1e-13 with theta of 50 or more; with
`src/idsubject_algo.h` before `gumbel_stable()` returned log V, 419 subjects
with theta of 200 or 1000 gave mismatches); 101,825 rows and 229 error lines
of 900 specifications (445 with stages, 534 with dropout from a distribution
of `d.dist` in some cell, 160 with the copula and 16,722 rows), no mismatch
(the times agree within 2e-14, also the lognormal times, with the normal
quantile computed by bisection in the harness and by `scipy.special.ndtri_exp`
in the reference); a stage that changes nothing gave the same rows in 455
specifications (56,493 rows, 18,115 of patients enrolled after the cutoff);
each changed copy gave mismatches (changed copy 7 of
`mutation_check_idsubject.sh` in the three cases with T01 = T02, both infinite).
With the headers before `gumbel.theta` (`gumbel_old_header_check.sh`), the
1,118 specifications and no-op copies without the copula gave the same rows
(132,822 lines); with the headers before `d.dist`
(`dropout_old_header_check.sh`), the 82 without a dropout distribution and
the copula gave the same rows (6,368 lines). The 1,334 specifications and
no-op copies written by `trial_cases.py` of 2026-12-05 (before
`gumbel.theta`), read by this harness and by the harness of 2026-12-05 with
the headers before `gumbel.theta`, also gave the same rows (161,040 lines).
The run of 2026-12-05 gave 105,709 rows and 229 error lines of other random
specifications, and no mismatch; the run of 2026-12-04 gave 104,430 rows
and 231 error lines of other random specifications, and no mismatch. The run
of 2026-11-30 gave 100,474 rows and 286 error lines: with `fixed.alloc`, a
group without patients after the cutoff (a dropped group) was given the fixed counts of the cells of its patients enrolled by the
cutoff and stopped with an error when they differed; such a group now keeps
the cells of its patients (changed copy 13 restores the old rule).

The Rcpp interfaces (`src/simdata_core_id.cpp`, `src/simdata_core_trial.cpp`,
`src/idcell_rcpp.h`) cannot be compiled without R; they are checked by the
tests of `simdata_fast()` in R, which compare the data of
`simdata_fast(adaptable = TRUE)` with the values of `test_expected.py`, and
by the tests of `adapt_fast()`, which compare two staged cases (a single
endpoint with a dropped and an added group and a total, and the illness-death
model with subgroups, enrichment, stopped follow-up, and a second stage with
group sizes and switching) with the values of `test_expected.py`; there the
stages that `adapt_fast()` passes to `simdata_core_trial()` are written out by
hand from the rules of `?adapt_fast`. `test_expected_output.txt` was made
again on 2026-11-30 with these two cases, and its first part (the cases of
`simdata_fast()`) is unchanged.
