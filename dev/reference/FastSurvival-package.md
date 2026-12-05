# FastSurvival: Fast Survival Analysis and Simulation for Clinical Trials

FastSurvival provides fast alternatives to the standard survival
analysis functions in the survival package, together with a simulation
layer for designing and evaluating time-to-event trials. Every function
is designed for repeated evaluation inside large simulation loops, such
as adaptive sample-size re-estimation, probability-of-success
calculations, and regional consistency evaluation in multi-regional
clinical trials. Core computations are implemented in C++ via Rcpp.

## Details

Most estimation and testing functions return S3-class objects that are
internally named numeric vectors, so a result can be used directly in
arithmetic, subsetting, and aggregation after stripping the class with
[`unclass`](https://rdrr.io/r/base/class.html). The exceptions are
[`milestone_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/milestone_fast.md)
and
[`ahr_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/ahr_fast.md),
which return named lists whose elements are extracted with `$`. Each
class has a [`print()`](https://rdrr.io/r/base/print.html) method that
formats the result similarly to the corresponding survival package
output. All these results also have the class `"fastsurv"`, whose
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) method
returns any of them as a data frame with the same columns, and whose
[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`confint()`](https://rdrr.io/r/stats/confint.html) methods return the
estimates and their confidence limits
([`as.data.frame.fastsurv`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/as.data.frame.fastsurv.md)).
Besides vectors, the functions accept a model formula
`Surv(time, event) ~ group` with a data frame
([`formula_interface`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/formula_interface.md)).

Estimation and testing:

- [`survfit_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/survfit_fast.md):

  Kaplan-Meier survival probability, standard error, and confidence
  interval at a single specified time point. The C++ backend locates the
  evaluation cutoff by binary search and accumulates the Kaplan-Meier
  product and the Greenwood sum in a single scan over event positions
  only.

- [`survdiff_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/survdiff_fast.md):

  Log-rank test for two-group survival data, including
  Fleming-Harrington, modestly-weighted, Gehan-Breslow, and Tarone-Ware
  weights, and stratified and stratified-weighted variants. The C++
  backend uses a two-pointer merge scan over pooled sorted vectors.

- [`coxph_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/coxph_fast.md):

  Cox proportional hazards model for two groups: the maximum partial
  likelihood estimate of the hazard ratio by Newton-Raphson iteration on
  the counts at the distinct event times, with the Efron or Breslow
  handling of tied event times, a Wald confidence interval, and an
  optional stratified model.

- [`rmst_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/rmst_fast.md):

  Restricted mean survival time for a single group or a two-group
  comparison, with difference and ratio contrasts.

- [`wmst_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/wmst_fast.md):

  Window mean survival time over an interval, generalizing
  [`rmst_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/rmst_fast.md)
  to a nonzero lower window limit.

- [`milestone_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/milestone_fast.md):

  Two-group comparison of Kaplan-Meier survival at a milestone
  timepoint, with Wald, log-log, and MOVER inference methods.

- [`medsurv_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/medsurv_fast.md):

  Median survival time for a single group or a two-group difference,
  with a kernel-hazard variance method and a local-constant-hazard
  method.

- [`maxcombo_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/maxcombo_fast.md):

  Max-combo test over a set of Fleming-Harrington weighted log-rank
  statistics, with the joint p-value obtained from the implied
  multivariate normal distribution.

- [`rmw_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/rmw_fast.md):

  Robust modestly-weighted log-rank test, the maximum of the standard
  log-rank and a modestly-weighted log-rank statistic.

- [`wkm_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/wkm_fast.md):

  Weighted Kaplan-Meier (Pepe-Fleming) test, the weighted integrated
  difference between two Kaplan-Meier curves.

- [`ahsw_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/ahsw_fast.md):

  Average hazard with survival weight, reporting the ratio and
  difference contrasts.

- [`ahr_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/ahr_fast.md):

  Kalbfleisch-Prentice average hazard ratio over a restricted interval,
  with a test on the group-share scale and an equivalent test and
  confidence interval on the log scale.

Simulation and sequential analysis:

- [`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md):

  Individual patient data simulator for one-group, two-group, and K-arm
  time-to-event trials. Supports piecewise uniform accrual, piecewise
  exponential survival and dropout times, Weibull, lognormal,
  log-logistic, and user-supplied survival times, subgroups, and
  correlated two-endpoint illness-death generation with treatment
  switching, and the generation in one enrollment stream for
  [`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md).
  Random number generation uses dqrng.

- [`cutoff_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md):

  Per-simulation calendar cutoffs of the analysis looks from combined
  event, calendar-time, and enrollment trigger rules.

- [`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md):

  Modification of simulated trials after an interim analysis at
  per-simulation cutoffs (dropping or adding groups, sample size,
  allocation, accrual, enrichment, new hazards), with the same random
  numbers for every patient.

- [`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md):

  Interim and final analyses of simulated trials at a set of information
  times, calendar cutoffs, or per-simulation cutoffs, returning one row
  of test statistics per replicate and look.

- [`switch_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/switch_fast.md):

  Treatment switching in simulated data, at an intermediate event or
  after an interim analysis, changing only the outcomes after the
  switch.

- [`pairwise_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md):

  Pairwise comparisons of each experimental arm against a shared control
  in a multi-arm trial.

- [`simsummary_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simsummary_fast.md):

  Aggregation of replicate-level results into operating characteristics,
  given efficacy and futility boundaries, with
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

Model parameters:

- [`pfsos_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pfsos_fast.md):

  Transition hazards of the illness-death model from the medians of PFS
  and OS.

- [`pwexp_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pwexp_fast.md):

  Piecewise exponential hazards from survival probabilities.

- [`mixexp_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/mixexp_fast.md):

  Medians of a mixture of exponential distributions.

- [`dropout_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/dropout_fast.md):

  Weibull, exponential, or piecewise exponential dropout from
  proportions of dropout.

Group sequential bounds:

- [`gsspend_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsspend_fast.md):

  Error spending functions.

- [`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md):

  Efficacy bounds by alpha spending and fixed (Z or hazard ratio scale)
  or beta-spending futility bounds, and bounds of Haybittle-Peto type,
  with [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

- [`gsprob_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsprob_fast.md):

  Probabilities of stopping at each look.

- [`simbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simbound_fast.md):

  Efficacy bounds from trials simulated under the null hypothesis.

Conditional power:

- [`condpower_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/condpower_fast.md):

  Conditional power of every simulated trial at an interim look.

- [`zmoments_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/zmoments_fast.md):

  Moments of the Z statistics of simulated trials.

Multiple testing:

- [`graph_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graph_fast.md):

  Graph of a Bonferroni-based graphical multiple testing procedure, with
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

- [`graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md):

  The graphical procedure with group sequential tests applied to every
  simulated trial, with [`print()`](https://rdrr.io/r/base/print.html)
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

- [`combtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md):

  Closed combination test of simulated trials with changes at the
  interim looks.

Design by simulation:

- [`size_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/size_fast.md):

  Number of events, follow-up, sample size or accrual duration for a
  target power, solved by simulation.

- [`eventtime_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/eventtime_fast.md):

  Calendar times at which numbers of events are reached.

Visualization:

- [`gen_scenario_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gen_scenario_fast.md):

  Design-stage assembly of survival, dropout, and accrual scenarios,
  with [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`print()`](https://rdrr.io/r/base/print.html) methods.

- [`statediagram_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/statediagram_fast.md):

  States and transitions of the data generation of each group, with
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

- [`kmcurve_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/kmcurve_fast.md):

  Analysis-stage Kaplan-Meier curves of a single data set, with
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (optionally
  with restricted-mean shading, a smoothed hazard-ratio panel, and a
  number-at-risk table), [`print()`](https://rdrr.io/r/base/print.html),
  and [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)
  methods.

## References

Collett, D. (2023). *Modelling Survival Data in Medical Research* (4th
ed.). Chapman and Hall/CRC.

## See also

Useful links:

- <https://github.com/gosukehommaEX/FastSurvival>

- <https://gosukehommaEX.github.io/FastSurvival/>

- Report bugs at <https://github.com/gosukehommaEX/FastSurvival/issues>

## Author

**Maintainer**: Gosuke Homma <my.name.is.gosuke@gmail.com>
([ORCID](https://orcid.org/0000-0002-6854-5627))

Authors:

- Gosuke Homma <my.name.is.gosuke@gmail.com>
  ([ORCID](https://orcid.org/0000-0002-6854-5627))
