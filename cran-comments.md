## Update

This is an update from version 2.0.0 to 2.1.0. It adds functions and
arguments; calls that were valid in version 2.0.0 give the same results as
before (checked against the results of the tests of version 2.0.0). The
main additions are:

* group sequential efficacy and futility bounds by alpha and beta spending,
  at the planned or the observed information, and from trials simulated
  under the null hypothesis (gsspend_fast(), gsbound_fast(), gsprob_fast(),
  simbound_fast());
* the conditional power of simulated trials (condpower_fast(),
  zmoments_fast());
* graphical multiple testing procedures with group sequential tests and
  non-binding or binding futility bounds (graph_fast(), graphtest_fast());
* changes of simulated trials at interim analyses and the inverse normal
  and Fisher combination tests (adapt_fast(), combtest_fast());
* the sample size and the calendar times of the analyses by simulation,
  also with futility bounds by beta spending (size_fast(), plot.size_fast(),
  eventtime_fast());
* new options of simdata_fast() (Weibull, lognormal and log-logistic
  survival and dropout times, a Gumbel copula of two endpoints) and helper
  functions for its parameters (pfsos_fast(), pwexp_fast(), mixexp_fast(),
  dropout_fast());
* diagrams of the states and transitions of the data generation
  (statediagram_fast()).

The package DesignComplexSurvival (same author, on CRAN) was added to
Suggests. The tests and vignettes that use it are skipped or shortened when
it is not installed. See NEWS.md for the full list of changes.

## Notes for the reviewer

If the incoming check reports possibly misspelled words in the DESCRIPTION,
"Kalbfleisch" and "Pepe" are author surnames, used to name the
Kalbfleisch-Prentice average hazard ratio and the Pepe-Fleming weighted
Kaplan-Meier test. The spelling is correct.

As in the previous releases, no example uses \dontrun{}. Examples that exceed
the 5-second limit are wrapped in \donttest{}, and examples that use Suggests
packages other than the recommended package 'survival' are guarded with
requireNamespace(). The package was checked with --run-donttest.

## Test environments

* Local: Windows 11 x64 (build 26300), R 4.6.1
* win-builder: R-release (R 4.6.2)
* win-builder: R-devel (2026-11-17 r90926)
* GitHub Actions (R-CMD-check workflow):
  - ubuntu-latest (R release)
  - ubuntu-latest (R devel)
  - windows-latest (R release)
  - macos-latest (R release)

## R CMD check results

0 errors | 0 warnings | 0 notes

## Downstream dependencies

There are no reverse dependencies on CRAN (checked on 2026-12-08 with
`tools::package_dependencies()`, `reverse = TRUE`, `which = "all"`).
