# Check of the data generation added in FastSurvival 2.1.0

FastSurvival 2.1.0 adds to `simdata_fast()` the censoring of the first
endpoint only (`d1.*`), switching from a calendar time (`switch.start`), the
distributions of `e.dist`, the survival times of a function of the user
(`e.fun`), and the generation in one enrollment stream per simulated trial
(`adaptable = TRUE`, and more than two groups with the illness-death model or
subgroups). The subject-level rules of the illness-death model are in
`src/idsubject_algo.h` (moved from `src/simdata_core_id.cpp`), and the
generation in one enrollment stream in `src/trial_rng.h` and
`src/trial_algo.h`; the three headers have no R, so that they can be compiled
alone. The files in this folder check them against independent
implementations in Python. The comparison of the simulated data with the
expected numbers of events of DesignComplexSurvival is in
`inst/validation/validate_generation.R`.

| File | Content |
|------|---------|
| `idsubject_reference.py` | Independent reference of the subject-level rules (latent times, switching before, at, and after the intermediate event, the clocks, the acceleration factor, switching from a calendar time as in `.os_avail()` of DesignComplexSurvival, and the observed times with the censoring of the first endpoint only) |
| `idsubject_cases.py` | Random cases of one subject (flags, piecewise hazards, random numbers) and their reference values |
| `harness_idsubject.cpp` | Runs `id_subject()` and `id_observe()` of `src/idsubject_algo.h` on the cases; also runs `id_subject()` of 2.0.0 (`idsubject_2.0.0.inc`) and counts the cases without switching from a calendar time in which the two differ (they must agree bit for bit) |
| `idsubject_2.0.0.inc` | The code removed from `src/simdata_core_id.cpp` (commit `b3f65d3`): `inv_cum_hazard()`, `event_first()`, `IdCellSpec`, and the switching rules with `id_subject()` |
| `idsubject_compare.py` | Compares the harness with the reference (times within a relative error of 1e-12, indicators exactly) |
| `mutation_check_idsubject.sh` | Self-check: three changed copies of `src/idsubject_algo.h` must give mismatches |
| `trial_reference.py` | Independent reference of the generation in one enrollment stream: splitmix64 and xoroshiro128++, the entry times, the permuted and the simple allocation, the subgroup cells, and the event times |
| `trial_cases.py` | Random specifications (one to four groups, subgroups, the single endpoint with the four distributions or the illness-death model with the switching rules, negative seeds, streams) and their reference rows |
| `harness_trial.cpp` | Runs `trial_generate()` of `src/trial_algo.h` on the specifications |
| `trial_compare.py` | Compares the rows of the harness with the reference (relative error 1e-12) |
| `mutation_check_trial.sh` | Self-check: six changed copies of `src/trial_algo.h` and `src/trial_rng.h` must give mismatches (the last two compute the draws of the switching rules before and after the intermediate event only in the cells that do not use them) |
| `test_expected.py` | Expected values of the tests of the generation in one enrollment stream in `tests/testthat/test-simdata_fast.R` |
| `harness_output.txt`, `test_expected_output.txt` | Outputs of the runs (2026-11-29; Python 3.13, numpy 2.5.3, scipy 1.18.1, g++ 13.3 with -std=c++11) |

Run from this folder (`trial_reference.py` needs scipy for the lognormal
quantile):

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
done
cp -r tc1 tc && sh mutation_check_trial.sh   # needs tc
python3 -B test_expected.py > test_expected_output.txt
```

Result (2026-11-29, `harness_output.txt`): 60,000 subjects, no mismatch with
the reference, and no difference from `id_subject()` of 2.0.0 in the 39,121
subjects without switching from a calendar time; 108,060 rows of 900
specifications, no mismatch (the lognormal times agree within 2e-15, with the
normal quantile computed by bisection in the harness and by
`scipy.special.ndtri_exp` in the reference); each changed copy gave
mismatches.

The Rcpp interfaces (`src/simdata_core_id.cpp`, `src/simdata_core_trial.cpp`,
`src/idcell_rcpp.h`) cannot be compiled without R; they are checked by the
tests of `simdata_fast()` in R, which compare the data of
`simdata_fast(adaptable = TRUE)` with the values of `test_expected.py`.
