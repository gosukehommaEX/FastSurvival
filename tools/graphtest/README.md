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

| File | Content |
|------|---------|
| `graph_reference.py` | Independent reference: graph update (equations (1) and (2)), testing at each analysis with retest after a rejection, look back, futility stop, and the canonical weights w(J) |
| `make_cases.py` | Random cases: 2 to 6 hypotheses, random graphs (zero initial weights, total weight below 1, rows of the transition matrix below 1), 1 to 3 looks per hypothesis, tied and unreached analyses, missing statistics, nested bounds of a fixed family; 300 trials per case; the reference decisions and the bounds of every set J |
| `to_text.py` | Writes the cases as text for the harness |
| `harness.cpp` | Compares `run_trial()` of `graphtest_algo.h` with the reference decisions, with the full table of sets and with the table filled as the trials need it (as in R); also compares the levels at the rejections |
| `mutation_check.sh` | Self-check: three changed copies of `graphtest_algo.h` must give mismatches |
| `test_expected.py` | Expected decisions of `tests/testthat/test-graphtest_fast.R` |
| `*_output.txt` | Outputs of the runs (2026-11-27, Python 3.13, numpy 2.5.3, scipy 1.18.1, g++ with -std=c++11) |

Run from this folder:

```
g++ -O2 -std=c++11 -o harness harness.cpp
for s in 1 2 3; do
  python3 make_cases.py $s 40 c$s.json && python3 to_text.py c$s.json c$s.txt
  ./harness c$s.txt
done
sh mutation_check.sh
python3 test_expected.py
```

Result (2026-11-27): 36,000 trials, no mismatch in the decisions, in the
table filled as needed, or in the levels at the rejections; each of the three
changed copies gave mismatches (`mutation_output.txt`).
