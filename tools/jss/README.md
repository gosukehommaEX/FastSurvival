# Scripts for the article in the Journal of Statistical Software

These scripts produce the comparisons reported in the article on FastSurvival
for the Journal of Statistical Software. They are not part of the package
build (`tools/` is listed in `.Rbuildignore`). The scripts of the article for
The R Journal are in `tools/paper/` and are not changed.

The first script compares FastSurvival with lrstat and rpact, which simulate
group-sequential log-rank designs in compiled code, and with simtrial and
TrialSimulator, on the design of `tools/paper/data/bench_gsd.R`. The second
compares FastSurvival with rpact on a design that selects one of three arms
at an interim analysis. The third runs the case study of the article, and the
fourth collects the results of the validation scripts in `inst/validation/`.
The article describes FastSurvival 2.1.0 from CRAN (`paper_fs_version` in
`data/machine_info.R`); the first run of `bench_gsd.R`, on 2026-11-27, used
FastSurvival 2.0.0 and was used to plan FastSurvival 2.1.0.

Install the packages and restart R, open `FastSurvival.Rproj`, and run each
script from the package root:

```r
install.packages(c("FastSurvival", "lrstat", "rpact", "simtrial",
                   "TrialSimulator", "gsDesign", "dplyr"))
# After restarting R:
options(paper.smoke = TRUE)    # few simulated trials, a temporary folder
source("tools/jss/data/bench_gsd.R")
source("tools/jss/data/bench_adapt.R")
source("tools/jss/data/case_study.R")
options(paper.smoke = FALSE)   # full runs
source("tools/jss/data/bench_gsd.R")
source("tools/jss/data/bench_adapt.R")
source("tools/jss/data/case_study.R")
# After the validation scripts of inst/validation/ (see their headers):
source("tools/jss/data/validation_summary.R")
```

Each script sources `data/machine_info.R`, which stops if another version of
FastSurvival is installed and writes the computing environment to
`machine_info.csv` in the output folder. Each script writes its results and
the session information to `tools/jss/output/`, and the article reads only
these output files.

| Script | Content | Packages used |
|--------|---------|---------------|
| `data/bench_gsd.R` | Two-arm group-sequential design with two event-driven looks: power, mean Z statistic and calendar time at each look, and elapsed time per simulated trial | gsDesign, lrstat, rpact, simtrial, TrialSimulator |
| `data/bench_adapt.R` | Three arms and a shared control; at the interim analysis the arm with the largest log-rank statistic is selected and the later patients go to it and the control; the closed Dunnett combination test at the final analysis: probabilities of selecting each arm and of rejecting each hypothesis, mean analysis times, with z statistics of the differences, and elapsed time per simulated trial (`bench_adapt.csv`, `bench_adapt_time.csv`) | rpact |
| `data/case_study.R` | Case study of Section 4.2 (seamless phase II/III trial with the selection of a dose, PFS and OS): the design, the share selecting each dose, conditional power, the power of the graphical procedure and of the closed tests, and the familywise error rates under two global null hypotheses (`case_study.csv`) | FastSurvival only |
| `data/validation_summary.R` | Numbers of comparisons by verdict for each validation script and reference, the date and versions of each run, the packages whose version differs from the installed one, the numbers of test files and `test_that()` blocks, and the largest standardized differences and simulated type I error rates (`validation_summary.csv`, `validation_runs.csv`, `validation_tests.csv`, `validation_extremes.csv`) | none (reads `inst/validation/results/`) |
| `data/bench_versions.R` (with `data/bench_versions_worker.R`) | The FastSurvival part of `bench_gsd.R` with FastSurvival 1.2.0 and 2.0.0, each downloaded from CRAN, installed into a temporary library by `R CMD INSTALL` in a separate R process and timed in its own R process; time of `simdata_fast()` and `analysis_fast()` per simulated trial (for the plan of 2.1.0; it does not use `machine_info.R`) | FastSurvival 1.2.0 and 2.0.0 (compiled from source) |

The operating characteristics of the packages should agree within Monte Carlo
error. The output gives each estimate with its Monte Carlo standard error and
the difference from FastSurvival in units of the combined standard error. The
enrollment models differ between the packages (see the comments in the
script), which can change the analysis times slightly. Every package runs with
one thread; lrstat is also run with the default number of threads of
RcppParallel (column `threads`), after the setting that the runs with one
thread leave in the R session is removed. The column `cpu_per_elapsed`, the CPU
time of all threads divided by the elapsed time, shows that the runs used these
numbers of threads. FastSurvival, lrstat, and rpact simulate the
whole study in one call, and their time per simulated trial is the median over
five runs of the whole study; simtrial and TrialSimulator are timed in batches
of 1,000 trials, as in `tools/paper/`.
