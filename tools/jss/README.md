# Scripts for the article in the Journal of Statistical Software

These scripts produce the comparisons reported in the article on FastSurvival
for the Journal of Statistical Software. They are not part of the package
build (`tools/` is listed in `.Rbuildignore`). The scripts of the article for
The R Journal are in `tools/paper/` and are not changed.

The first script compares FastSurvival with lrstat and rpact, which simulate
group-sequential log-rank designs in compiled code, and with simtrial and
TrialSimulator, on the design of `tools/paper/data/bench_gsd.R`. Its first run
uses FastSurvival 2.0.0 from CRAN and is used to plan FastSurvival 2.1.0; the
article will rerun the scripts with the version it describes (set
`paper_fs_version` in `data/machine_info.R`).

Install the packages and restart R, open `FastSurvival.Rproj`, and run each
script from the package root:

```r
install.packages(c("FastSurvival", "lrstat", "rpact", "simtrial",
                   "TrialSimulator", "gsDesign", "dplyr"))
# After restarting R:
options(paper.smoke = TRUE)    # few simulated trials, a temporary folder
source("tools/jss/data/bench_gsd.R")
options(paper.smoke = FALSE)   # full run
source("tools/jss/data/bench_gsd.R")
```

Each script sources `data/machine_info.R`, which stops if another version of
FastSurvival is installed and writes the computing environment to
`machine_info.csv` in the output folder. Each script writes its results and
the session information to `tools/jss/output/`, and the article reads only
these output files.

| Script | Content | Packages used |
|--------|---------|---------------|
| `data/bench_gsd.R` | Two-arm group-sequential design with two event-driven looks: power, mean Z statistic and calendar time at each look, and elapsed time per simulated trial | gsDesign, lrstat, rpact, simtrial, TrialSimulator |
| `data/bench_versions.R` (with `data/bench_versions_worker.R`) | The FastSurvival part of `bench_gsd.R` with FastSurvival 1.2.0 and 2.0.0, each downloaded from CRAN, installed into a temporary library by `R CMD INSTALL` in a separate R process and timed in its own R process; time of `simdata_fast()` and `analysis_fast()` per simulated trial (for the plan of 2.1.0; it does not use `machine_info.R`) | FastSurvival 1.2.0 and 2.0.0 (compiled from source) |

The operating characteristics of the packages should agree within Monte Carlo
error. The output gives each estimate with its Monte Carlo standard error and
the difference from FastSurvival in units of the combined standard error. The
enrollment models differ between the packages (see the comments in the
script), which can change the analysis times slightly. Every package runs with
one thread; lrstat is also run with the default number of threads of
RcppParallel (column `threads`). FastSurvival, lrstat, and rpact simulate the
whole study in one call, and their time per simulated trial is the median over
five runs of the whole study; simtrial and TrialSimulator are timed in batches
of 1,000 trials, as in `tools/paper/`.
