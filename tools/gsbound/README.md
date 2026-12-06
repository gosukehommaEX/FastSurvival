# Check of the bounds at the observed information

`graphtest_fast(info.type = "observed")` (FastSurvival 2.1.0, M7e) computes
the efficacy bounds of every simulated trial at its observed information in
C++ (`src/gsbound_algo.h`, a header without R so that it can be compiled
alone, and the Rcpp interface `src/gsbound_core.cpp`): the recursion of
Armitage, McPherson and Rowe (1969) on the grid of Jennison and Turnbull with
Simpson's rule (`jt_grid()` of `src/condpower_algo.h`, r = 18 as in gsDesign,
refined at a look before or after an increase of the information of less
than 10 per cent),
with the densities of the statistics of the first three looks in closed form
(bivariate normal probabilities by the algorithm of BVND of TVPACK), and the
bounds by Newton's method within a bracket. `gsbound_fast(info = )` computes
the same bounds in R with `.gs_bounds()` (mvtnorm).

The files in this folder check the C++ code against a reference written
independently in Python, and against an emulation of the C++ code written
again from its formulas.

| File | Content |
|------|---------|
| `gsbound_reference.py` | `reference()`: the recursion on a fine uniform grid (4001 points from -12 standard deviations to the end of the continuation region, Simpson's rule), the densities by sums over the grid, the bounds by `scipy.optimize.brentq`; `emulate()`: the algorithm of `gsbound_algo.h`; the spending functions of `gsspend_fast()` and the cumulative alpha at the observed information |
| `make_cases.py` | Random cases: 1 to 6 looks, the same information at two looks, small (1 to 10 per cent) and large increases, interim looks that reach the maximum information, looks without data, the last look not reached, four spending families, four levels, final or not; r = 18 and 48 |
| `harness.cpp` | Runs `bounds_observed()` of `gsbound_algo.h` on the cases |
| `compare.py` | The kind of every bound (number, inf, NaN) must agree; the C++ code must equal the emulation (1e-10) and differ from the reference by at most 1e-4 (r = 18) or 1e-5 (r = 48) for bounds below 4.5, and 1e-3 or 3e-4 for larger bounds |
| `ref_convergence.py` | The reference with 2001, 4001 and 8001 points |
| `mutation_check.sh` | Self-check: seven changed copies of `gsbound_algo.h` must give failures against the reference |

Run from this folder (Python 3 with numpy and scipy; g++):

```
g++ -O2 -std=c++11 -I ../../src -o harness harness.cpp
for s in 1 2 3; do
  python3 -B make_cases.py $s 100 && ./harness cases.txt > out$s.txt && python3 -B compare.py out$s.txt
done
sh mutation_check.sh
python3 -B ref_convergence.py 9 30
```

The outputs are in `harness_output.txt`, `mutation_output.txt` and
`ref_convergence_output.txt`, with the versions in `versions.txt`.

Result (2026-12-06): 2104 bounds of 300 cases (seeds 1 to 3), no failure and
no disagreement in the kind of a bound; the C++ code equals the emulation to
4.9e-13; the largest differences from the reference are 2.5e-5 (r = 18) and
5.0e-7 (r = 48) for bounds below 4.5, and 9.6e-5 and 1.9e-6 for larger
bounds. Each of the seven changed copies gave failures against the reference
(changed copy 6, the grid not refined after a small increase, in one bound).
The reference with 2001 and 4001 points differs from that with 8001 points
by at most 1.4e-9 and 8.1e-11 (30 cases, seed 9).

Before this check (2026-12-06, on the PC, in C++ only): `bvn_upper()` agreed
with `pmvnorm()` of mvtnorm to 2.2e-16 and with `integrate()` of R to
3.3e-16 on 3000 random points; `bounds_observed()` with r = 18 agreed with
`gsBound()` of gsDesign (r = 18) to 1e-9 in the example of the boundary
update of rpact (information 205, 285 and 393, maximum 387) before the
closed forms and the finer grid were added, and the earlier version without
them (sums over two grids, bisection) with r = 150 agreed with the current
one with r = 150 to 5e-8.

That earlier version with r = 150 also served as a stand-in for the
reference on the PC, with random cases drawn like those of `make_cases.py`
and the tolerances of `compare.py`. The unchanged code failed once (a
difference of 1.7e-4): the grid was refined only at a look before a small
increase of the information, and not at the look after it. `grid_r()` now
refines on both sides (the same change in `emulate()`). After the change,
1200 cases (seeds 21 to 23, 400 cases each) gave no failure and no
disagreement in the kind of a bound, with largest differences of 3.7e-5
(r = 18) and 7.2e-7 (r = 48) for bounds below 4.5, and 4.2e-4 and 4.8e-6
for larger bounds.
