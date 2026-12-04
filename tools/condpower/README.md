# Check of the conditional power of condpower_fast()

`condpower_fast()` (FastSurvival 2.1.0) computes, for statistics with
independent increments (`under = "trend"`, `"hr"` and `"null"`), the
conditional power of every simulated trial in C++ (`src/condpower_algo.h`, a
header without R so that it can be compiled alone, and the Rcpp interface
`src/condpower_core.cpp`): the recursion of Armitage, McPherson and Rowe
(1969) on the grid of Jennison and Turnbull (2000, Section 19.2) with
Simpson's rule, as in `gsCP()` of gsDesign.

The files in this folder check the C++ code against a reference written
independently in Python: the same recursion with Simpson's rule on a fine
uniform grid (6001 points over 12 standard deviations on each side of the
mean, cut to the continuation region). The reference agreed to 1e-12 with
grids of 3001 and 9001 points in the case of the largest error below.

| File | Content |
|------|---------|
| `cp_reference.py` | Independent reference on the fine uniform grid, and an emulation in Python of the grid of Jennison and Turnbull, written from the same formulas, to check the C++ code point by point |
| `make_cases.py` | Random cases: 1 to 4 later looks, information of 40 to 900 events, drift per event from -0.1 to 0.25, the interim statistic from -2 to 3, efficacy bounds from 1.7 to 4.5, futility bounds or none, the grid parameters r = 18 and 48 |
| `harness.cpp` | Runs `cond_power()` of `condpower_algo.h` on the cases |
| `compare.py` | The C++ code must equal the emulation (1e-12) and differ from the reference by at most 1e-6 with r = 18 and by the same bound scaled by r^-4 (the rate of the error of the grid) with r = 48, that is 2e-8 |
| `mutation_check.sh` | Self-check: three changed copies of `condpower_algo.h` must give failures |
| `test_expected.py` | Expected values of `tests/testthat/test-condpower_fast.R`, written into the placeholders of `test-condpower_fast.R.in` |
| `test_expected_three_later.py` | Expected values of the test with three later looks (added on 2026-12-04, in `test-condpower_fast.R` and `test-condpower_fast.R.in` with the values written out), by a recursion on the score scale with `scipy.integrate.quad`, independent of the grid of the C++ code and of `cp_reference.py` |
| `*_output.txt`, `versions.txt` | Outputs of the runs (2026-11-28, and 2026-12-04 for `test_expected_three_later_output.txt`) and the versions of Python, numpy, scipy and g++ |

Run from this folder:

```
g++ -O2 -std=c++11 -I ../../src -o harness harness.cpp
for s in 1 2 3; do
  python3 make_cases.py $s 200 && ./harness cases.txt > out$s.txt && python3 compare.py out$s.txt
done
sh mutation_check.sh
python3 test_expected.py
python3 -B test_expected_three_later.py
```

Result (2026-11-28): 600 cases (1200 values), no failure; the largest
difference between the C++ code and the emulation was 8.9e-16, and from the
reference 5.4e-7 with r = 18 and 1.1e-8 with r = 48; each of the three
changed copies gave failures (`mutation_output.txt`). The reference of 200
cases takes about four minutes.
