# Introduction to FastSurvival

## Overview

FastSurvival provides fast alternatives to the standard survival
analysis functions in the
[survival](https://cran.r-project.org/package=survival) package,
together with a simulation layer for designing and evaluating
time-to-event trials. Every function is designed for repeated evaluation
inside large simulation loops, where the iterative or object-building
overhead of the standard implementations becomes a bottleneck. Core
computations are implemented in C++ via Rcpp.

``` r

library(FastSurvival)
```

## Function families

The package has three families of functions. Collett (2023) gives the
methodological background of the standard methods they implement.

The estimation and testing functions operate on a single dataset and
return an S3 object with a
[`print()`](https://rdrr.io/r/base/print.html) method.
[`survfit_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/survfit_fast.md)
evaluates the Kaplan-Meier estimate at a single time point.
[`survdiff_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/survdiff_fast.md)
computes the log-rank test and its weighted and stratified variants.
[`coxph_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/coxph_fast.md)
fits the Cox proportional hazards model for two groups.
[`rmst_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/rmst_fast.md)
returns the restricted mean survival time, and
[`wmst_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/wmst_fast.md)
the window mean survival time over an interval.
[`milestone_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/milestone_fast.md)
compares survival at a milestone timepoint, and
[`medsurv_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/medsurv_fast.md)
compares median survival times.
[`maxcombo_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/maxcombo_fast.md)
computes the max-combo test,
[`rmw_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/rmw_fast.md)
the robust modestly-weighted log-rank test, and
[`wkm_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/wkm_fast.md)
the weighted Kaplan-Meier (Pepe-Fleming) test.
[`ahsw_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/ahsw_fast.md)
computes the average hazard with survival weight, and
[`ahr_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/ahr_fast.md)
the Kalbfleisch-Prentice average hazard ratio.

The simulation functions support a full simulation study.
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
generates individual patient data for one-group, two-group, or multi-arm
trials, and
[`pfsos_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pfsos_fast.md),
[`pwexp_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pwexp_fast.md),
[`mixexp_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/mixexp_fast.md),
and
[`dropout_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/dropout_fast.md)
give its arguments from medians, survival probabilities, correlations,
and proportions of dropout.
[`cutoff_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md)
determines the calendar time of every analysis look in every simulated
trial from combined event and calendar-time rules.
[`analysis_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
performs interim or sequential analyses of the simulated data at one or
more looks, and can compute any of the estimation and testing statistics
above, optionally within subgroups.
[`switch_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/switch_fast.md)
applies treatment switching to the simulated data, at progression or
after an interim analysis.
[`pairwise_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md)
compares each experimental arm of a multi-arm trial with a shared
control.
[`simsummary_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simsummary_fast.md)
aggregates the operating characteristics from the analysis output
against supplied boundaries.

The design and testing functions work with group sequential designs and
with the simulated trials.
[`gsspend_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsspend_fast.md)
gives the error spending functions,
[`gsbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
the bounds of a group sequential design, at the planned or the observed
information,
[`gsprob_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsprob_fast.md)
the probabilities of stopping at each look, and
[`simbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simbound_fast.md)
bounds from trials simulated under the null hypothesis.
[`zmoments_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/zmoments_fast.md)
estimates the moments of the Z statistics of simulated trials,
[`condpower_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/condpower_fast.md)
the conditional power at an interim look,
[`eventtime_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/eventtime_fast.md)
the calendar times at which numbers of events are reached, and
[`size_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/size_fast.md)
the number of events, sample size, accrual duration, or follow-up for a
target power.
[`graph_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graph_fast.md)
defines a graphical multiple testing procedure and
[`graphtest_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md)
applies it with group sequential tests of the hypotheses.
[`adapt_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md)
modifies the simulated trials after an interim analysis, for example
their sample size or their arms, and
[`combtest_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md)
applies a closed combination test to the modified trials.
[`statediagram_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/statediagram_fast.md)
describes the states and transitions by which
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
generates the data.

Several results have a
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method, drawn
with base graphics: the Kaplan-Meier curves of
[`kmcurve_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/kmcurve_fast.md),
the scenarios of
[`gen_scenario_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gen_scenario_fast.md),
the operating characteristics of
[`simsummary_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simsummary_fast.md),
the bounds of
[`gsbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md),
the graphs of
[`graph_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graph_fast.md)
and
[`graphtest_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md),
and the diagrams of
[`statediagram_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/statediagram_fast.md).
The vignettes listed at the end show each of them where it is used.

## A minimal example

The following example uses the `ovarian` dataset from the survival
package, with a one-sided test of treatment benefit (`side = 1`).

``` r

library(survival)

# Single-time-point Kaplan-Meier estimate
ord <- order(ovarian$futime)
survfit_fast(ovarian$futime[ord], ovarian$fustat[ord],
             t_eval = 500, conf.type = "log")
#> Kaplan-Meier survival estimate (single time point)
#> 
#>         survival std.err lower 95% upper 95%
#> t = 500   0.5961  0.0999    0.4291    0.8279
#> 
#>  Confidence interval type: log

# Log-rank test
survdiff_fast(ovarian$futime, ovarian$fustat, ovarian$rx,
              control = 1, side = 1)
#> Log-rank test (two-group)
#> 
#>   N = 26,  control = 1
#> 
#>           Observed Expected (O-E)^2/E (O-E)^2/V
#> control          7   5.2335    0.5962    1.0627
#> treatment        5   6.7665    0.4612    1.0627
#> 
#>  Z = -1.031,  one-sided p-value = 0.1513  
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Hazard ratio from the Cox model
coxph_fast(ovarian$futime, ovarian$fustat, ovarian$rx,
           control = 1, side = 1)
#> Cox proportional hazards model for two groups
#> 
#>   control = 1
#>   ties = efron
#>   alternative = one.sided
#> 
#> Coefficients:
#>          coef exp(coef) se(coef)      z Pr(<z)
#> group -0.5964    0.5508   0.5870 -1.016  0.155
#> 
#> Hazard ratio and 95% Wald confidence interval:
#>       exp(coef) exp(-coef) lower .95 upper .95
#> group    0.5508     1.8155    0.1743    1.7404
```

## Formulas, data frames, and plots

For the analysis of a single data set the functions also accept a model
formula with a data frame, as the functions of the survival package do.
The control group is then the first level of the group variable, unless
`control` is given. Inside simulation loops the vector interface remains
the faster choice. Every result has an
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) method
that returns its estimates and tests with the same columns, and
[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`confint()`](https://rdrr.io/r/stats/confint.html) methods for the
estimates; ratios are reported on the log scale.

``` r

fit <- coxph_fast(Surv(futime, fustat) ~ rx, data = ovarian, side = 1)
as.data.frame(fit)
#>   term estimate std.error  conf.low conf.high statistic   p.value
#> 1 coef -0.59638 0.5869895 -1.746858 0.5540983 -1.015998 0.1548152
exp(confint(fit))
#>          2.5 %   97.5 %
#> coef 0.1743207 1.740371

rmst_fast(Surv(futime, fustat) ~ rx, data = ovarian, tau = 500) |>
  as.data.frame()
#>        term    estimate  std.error     conf.low   conf.high statistic
#> 1 rmst.ctrl 373.6923077 44.9503848 285.59117234 461.7934430        NA
#> 2  rmst.trt 472.5726496 13.9339045 445.26269865 499.8826005        NA
#> 3      diff  98.8803419 47.0605014   6.64345409 191.1172297  2.101132
#> 4 log.ratio   0.2347587  0.1238482  -0.00797928   0.4774968  1.895536
#>      p.value
#> 1         NA
#> 2         NA
#> 3 0.03562935
#> 4 0.05802142
```

[`kmcurve_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/kmcurve_fast.md)
builds the Kaplan-Meier curves of a data set, and its
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method can add
the numbers at risk below the curves.

``` r

kmcurve_fast(Surv(futime, fustat) ~ rx, data = ovarian) |>
  plot(risk_table = TRUE, conf.style = "band")
```

![](FastSurvival_files/figure-html/km-plot-1.png)

## Chaining with the native pipe

The functions can be chained with the native pipe `|>` of R. A data
frame piped into an estimation or testing function is used as the data
of its formula interface. The simulation functions take the data, or the
result of the previous step, as their first argument, and `cutoff.looks`
of
[`analysis_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
and
[`pairwise_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md),
like `cutoff` of
[`switch_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/switch_fast.md),
also accepts a function of the data, so that cutoffs from a rule of
[`cutoff_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md)
are computed inside the chain. Here the final analysis is at 180 events
or at month 36, whichever comes first, and the nominal one-sided levels
of the two looks are only for illustration.

``` r

ovarian |> coxph_fast(Surv(futime, fustat) ~ rx, side = 1) |> as.data.frame()
#>   term estimate std.error  conf.low conf.high statistic   p.value
#> 1 coef -0.59638 0.5869895 -1.746858 0.5540983 -1.015998 0.1548152

simdata_fast(nsim = 200, n = c(150, 150), a.time = c(0, 12),
             a.rate = 300 / 12, e.median = list(12, 18),
             d.hazard = 0.01, seed = 1) |>
  analysis_fast(control = 1, side = 1,
                cutoff.looks = function(x)
                  cutoff_fast(x, event.looks = c(120, 180),
                              max.time = c(NA, 36))) |>
  simsummary_fast(p.col = "logrank.p", alpha = c(0.003, 0.024))
#> Group-Sequential Operating Characteristics (simsummary_fast)
#>   Simulations: 200
#>   Boundaries: nominal p-value on 'logrank.p'
#> 
#> Stopping Boundaries: Look by Look
#>  Look Info. Frac. Events (s) Sample (n) Nominal p Cum. Cross. Eff.
#>     1        0.67      120.0      300.0    0.0030           0.3000
#>     2        1.00      180.0      300.0    0.0240           0.7850
#> 
#> Events, Sample Size, Dropouts, Pipeline and Analysis Times: Look by Look
#>  Look Info. Frac. Sample (n) Events (s) Dropouts (d) Pipeline Analysis Time
#>     1        0.67      300.0      120.0         25.0    155.0         17.92
#>     2        1.00      300.0      180.0         38.0     82.0         29.18
#>  Cross. Eff.
#>       0.3000
#>       0.4850
#> 
#> Overall
#>   Rejection rate (efficacy):      0.7850
#>   Expected events at stop:        162.0
#>   Expected sample size at stop:   300.0
#>   Expected analysis time at stop: 25.79
```

## Where to go next

Several further vignettes cover the package in depth. *Simulation
studies with the native pipe* writes complete simulation studies as
chains of the functions above. *Validation of FastSurvival* checks
numerical agreement with established packages on a real clinical-trial
dataset. *Speed comparison* quantifies the performance gain. *Group
sequential design with the simulation trio* demonstrates
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md),
[`analysis_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md),
and
[`simsummary_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simsummary_fast.md)
against a closed-form reference. *Graphical multiple testing*, *Adaptive
designs*, and *Design calculations* cover the design and testing
functions. Further applied vignettes work the simulation functions
through nonproportional-hazards, correlated multiple-endpoint,
multi-arm, multiregional, and treatment-switching settings, and *Using
your own data generator* analyzes data generated outside the package
with the same functions.

## References

Collett, D. (2023). *Modelling Survival Data in Medical Research* (4th
ed.). Chapman and Hall/CRC.
