# Regression check for the development of FastSurvival 2.1.0

FastSurvival 2.1.0 adds functions and arguments, and every call that
FastSurvival 2.0.0 accepts must give the same result as before. The scripts in
this folder check this. They are not part of the package build (`tools/` is
listed in `.Rbuildignore`).

The check runs the test files of 2.0.0 (`test_files_2.0.0.txt` lists them with
their MD5 sums) in a recording mode. The expectations and skips of testthat
are replaced by stubs that evaluate their arguments and check nothing, and
every call that a `test_that()` block makes to an exported function of
FastSurvival is recorded with an MD5 hash of its value (the serialization
without the header that holds the version of R, and without environments).
The reference holds these hashes for FastSurvival 2.0.0 from CRAN; the check
computes them again with the development version and compares them call by
call. A change in any value is detected, also when the expectations of the
tests would still pass.

A second hash of each value is computed with every double rounded to 10
significant digits. A block whose hashes differ only in the first kind is
EXPLAINED (reason E1 in `explained.csv`): the reference comes from the binary
of CRAN and the check from the code compiled by `devtools::load_all()`, whose
compiler options can change the last digits of a floating-point result
without a change of the code (on 2026-11-27, `cox.p` of one call of
`analysis_fast()` differed in its 16th significant digit). Any other
difference is FAIL.

| File | Content |
|------|---------|
| `regression_core.R` | Functions shared by the two scripts |
| `test_files_2.0.0.txt` | The test files of 2.0.0 and their MD5 sums |
| `explained.csv` | The reason E1 for the verdict EXPLAINED |
| `make_reference.R` | Makes the reference with FastSurvival 2.0.0 from CRAN (once) |
| `check_unchanged.R` | Compares the development version with the reference |
| `reference/` | `reference_2.0.0.rds` (hashes, summaries and the code of the test files), the list of blocks, and the MD5 sum of the reference |
| `output/` | `check_unchanged.csv` and `check_unchanged_summary.txt` |

## How to run

The reference is made once, with FastSurvival 2.0.0 installed from CRAN, in
an R session in which the development version has not been loaded with
`devtools::load_all()` (the script stops otherwise). A smoke run of three test
files measures the time first; the full run can follow in the same session:

```r
options(regression.smoke = TRUE)
source("tools/regression/make_reference.R")
options(regression.smoke = FALSE)
source("tools/regression/make_reference.R")
```

The blocks that are not checked because they stop with an error or are
skipped under 2.0.0 are listed at the end of the run.

Every file is run twice, and a block whose values differ between the two runs
is marked nondeterministic and is not checked; blocks that are skipped or
stop with an error under 2.0.0 are not checked either. The list of blocks with
their status is written to `reference/reference_2.0.0_blocks.csv`.

The check is run after each stage of the development:

```r
devtools::load_all()
source("tools/regression/check_unchanged.R")
```

It runs only the blocks that were checked in the reference, with the code of
the test files stored in the reference (so that later changes of the test
files do not affect it). Before it reports the result it runs one block again
with one element of the value of its first call changed by 1 and changed in
its last digits (relative 1e-14), and stops unless the block is FAIL and
EXPLAINED, respectively (self-checks). A reference made before the second
hash was added (format 1) is refused; make it again.
