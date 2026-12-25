## Estimation and testing one data set, or the statistics of `analysis_fast()` for every simulated trial

| Function | Result | Groups | Main arguments | `stat` in `analysis_fast()` |
|----|----|----|----|----|
| [`survfit_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/survfit_fast.md) | Kaplan-Meier estimate at one time (vectors sorted by time) | 1 | `t_eval`, `conf.type` | `"km"` |
| [`survdiff_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/survdiff_fast.md) | Log-rank test, also stratified or weighted (Fleming-Harrington, modestly weighted, Gehan-Breslow, Tarone-Ware) | 2 | `weight`, `rho`, `gamma`, `t_star`, `strata` | `"logrank"` |
| [`coxph_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/coxph_fast.md) | Hazard ratio of the Cox model, also stratified | 2 | `ties`, `strata` | `"coxph"` |
| [`rmst_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/rmst_fast.md) | Restricted mean survival time, difference and ratio | 1 or 2 | `tau` | `"rmst"` |
| [`wmst_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/wmst_fast.md) | Window mean survival time, difference | 1 or 2 | `tau1`, `tau2` | `"wmst"` |
| [`milestone_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/milestone_fast.md) | Difference of the survival probabilities at a milestone | 2 | `tau`, `method` | `"milestone"` |
| [`medsurv_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/medsurv_fast.md) | Median survival time, difference | 1 or 2 | `conf.type`, `bw` | `"medsurv"` |
| [`maxcombo_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/maxcombo_fast.md) | Max-combo test: maximum of Fleming-Harrington statistics | 2 | `rho`, `gamma` | `"maxcombo"` |
| [`rmw_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/rmw_fast.md) | Robust modestly weighted test: maximum of the log-rank and a modestly weighted statistic | 2 | `s_star` | `"rmw"` |
| [`wkm_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/wkm_fast.md) | Weighted Kaplan-Meier (Pepe-Fleming) test | 2 | `weight` | `"wkm"` |
| [`ahsw_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/ahsw_fast.md) | Average hazard with survival weight, ratio and difference | 2 | `tau` | `"ahsw"` |
| [`ahr_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/ahr_fast.md) | Kalbfleisch-Prentice average hazard ratio | 2 | `tau` | `"ahr"` |

## Conventions

- **Groups**: in the data of `simdata_fast()` the groups are 1, 2, … in
  the order of `n`. Give the control group first and analyze with
  `control = 1`.
- **Sign**: `logrank.z` and `cox.z` are negative when the treatment is
  better. The bounds of `gsbound_fast()` are on the scale on which a
  large value favors the treatment, so `simsummary_fast()` takes
  `efficacy = -bnd$upper`.
- **Sides**: p-values are two-sided by default (`side = 2`). The `alpha`
  of the bounds is one-sided, so use `side = 1` when p-values are
  compared with `nominal.p`.
- **Random numbers**: `simdata_fast()` has its own generator. Use its
  argument `seed`, not `set.seed()`, which matters only for an `e.fun`
  that draws random numbers in R.
- **Per group**: a list gives one element per group; a vector with
  breakpoints (`e.time`, last element `Inf`) gives piecewise hazards.
- **Log scale**: `as.data.frame()`, `coef()` and `confint()` report
  ratios on the log scale.

## Analyze one data set

With a
[formula](https://gosukehommaEX.github.io/FastSurvival/dev/reference/formula_interface.md)
and a data frame, or with vectors. All results have
[`as.data.frame()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/as.data.frame.fastsurv.md)
with the same columns, and the estimates have `coef()` and `confint()`.

``` r
library(FastSurvival)
library(survival)   # for the data set ovarian

fit <- coxph_fast(Surv(futime, fustat) ~ rx, data = ovarian)
fit
as.data.frame(fit)   # log hazard ratio and its test
exp(confint(fit))    # confidence limits of the hazard ratio

ovarian |> survdiff_fast(Surv(futime, fustat) ~ rx, side = 1)
ovarian |> rmst_fast(Surv(futime, fustat) ~ rx, tau = 500)

# Stratified log-rank test
survdiff_fast(Surv(futime, fustat) ~ rx + strata(resid.ds), data = ovarian)

# Vectors: no formula to evaluate, for use inside loops
coxph_fast(ovarian$futime, ovarian$fustat, ovarian$rx, control = 1)
```

``` r
km <- kmcurve_fast(Surv(futime, fustat) ~ rx, data = ovarian)
plot(km, risk_table = TRUE, conf.style = "band")
```

![Kaplan-Meier curves of two groups with confidence bands and the
numbers at risk below.](figures/km.png)

[`kmcurve_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/kmcurve_fast.md):
`plot()` can also show the hazard ratio over time (`hr = TRUE`) and the
restricted mean (`rmst = TRUE`, `tau`).

## Generate trials [`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)

|  |  |
|----|----|
| Size | `nsim`, and `n`: sizes of the groups, or a total with `alloc` |
| Accrual | `a.time` with `a.rate` (patients per unit time) or `a.prop` (proportions) |
| Survival | `e.hazard` or `e.median`, with `e.time` when piecewise; `e.dist`, `e.shape`, `e.scale` for `"weibull"`, `"lognormal"` and `"loglogistic"`; `e.fun` for a function of your own |
| Dropout | `d.hazard` or `d.median`, `d.time`; `d.dist`, `d.shape`, `d.scale` |
| PFS and OS | `h01.*`, `h02.*`, `h12.*` of the illness-death model, or a Gumbel copula with `gumbel.theta` |
| Subgroups | `prevalence`, `fixed.alloc` |
| Batches | `seed` with `stream = 1, 2, ...` gives independent batches, one after the other or in parallel |

``` r
# Proportional hazards: medians 12 and 17.1 months (hazard ratio 0.7)
trials <- simdata_fast(nsim = 2000, n = c(250, 250),
                       a.time = c(0, 25), a.rate = 20,
                       e.median = list(12, 12 / 0.7),
                       d.hazard = 0.005, seed = 1)
head(trials)

# Delayed effect: the hazard of group 2 changes at month 6
delayed <- simdata_fast(nsim = 2000, n = c(250, 250),
                        a.time = c(0, 25), a.rate = 20,
                        e.hazard = list(log(2) / 12, log(2) / c(12, 20)),
                        e.time = c(0, 6, Inf), seed = 2)
```

One row per patient, with `sim`, `group`, `accrual_time`, `tte` and
`event`. Data of another generator with these columns can be analyzed in
the same way
([guide](https://gosukehommaEX.github.io/FastSurvival/dev/articles/external-data.md)).

## Parameters from medians and proportions

|  |  |
|----|----|
| [`pfsos_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pfsos_fast.md) | Transition hazards from the medians of PFS and OS; `model` is `"fleischer"` (default), `"markov"` with `corr` or `h12`, or `"gumbel"` with Kendall's `tau` |
| [`pwexp_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pwexp_fast.md) | Piecewise hazards from survival probabilities at given times |
| [`dropout_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/dropout_fast.md) | Dropout distribution from cumulative proportions at given times |
| [`mixexp_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/mixexp_fast.md) | Median of a mixture of subgroups, or of one subgroup |
| [`statediagram_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/statediagram_fast.md) | States and transitions of the data generation, with `plot()` |

``` r
hz <- pfsos_fast(median.pfs = c(6, 9), median.os = c(14, 18))
dr <- dropout_fast(time = 12, prob = 0.05, dist = "exponential")
size <- list(n = c(250, 250), a.time = c(0, 25), a.rate = 20)

# PFS is endpoint 1 (e1_tte, e1_event), OS endpoint 2 (e2_tte, e2_event)
onc <- do.call(simdata_fast, c(list(nsim = 1000, seed = 3), size, hz, dr))

statediagram_fast(c(size, hz)) |>
  plot(group = 1, labels = c("0" = "Progression-free",
                             "1" = "Progressed", "2" = "Death"))
```

![Diagram of the states progression-free, progressed and death with the
hazards of the transitions.](figures/diagram.png)

Control group of `onc`: the hazards of the transitions given by
`pfsos_fast()`.

## Looks and statistics

[`analysis_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
cuts every trial at its looks and computes the statistics in `stat`. The
looks are `event.looks`, `time.looks`, or the `cutoff.looks` of
[`cutoff_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md),
whose cutoff is the latest of

- the planned calendar time `time.looks`,
- the time of the target number of events `event.looks`,
- `min.gap` after the previous look, and
- `min.followup` after the `min.enrolled`-th patient,

but not later than `max.time`.

``` r
# Looks at 165 and 330 events
res <- analysis_fast(trials, control = 1, event.looks = c(165, 330),
                     stat = c("logrank", "coxph"), side = 1)
head(res)

# PFS and OS at the same looks: 280 PFS events, then 400 PFS events
# or month 48, whichever comes first
cuts <- cutoff_fast(onc, event.looks = c(280, 400), max.time = c(NA, 48),
                    tte.col = "e1_tte", event.col = "e1_event")
pfs <- analysis_fast(onc, control = 1, cutoff.looks = cuts,
                     tte.col = "e1_tte", event.col = "e1_event")
os <- analysis_fast(onc, control = 1, cutoff.looks = cuts,
                    tte.col = "e2_tte", event.col = "e2_event")
```

- `tau` is needed for `"rmst"`, `"milestone"`, `"ahsw"` and `"ahr"`,
  `t.eval` for `"km"`, and `wmst.tau1`, `wmst.tau2` set the window of
  `"wmst"`.
- `strata` names subgroup columns for stratified tests;
  `by.subgroup = TRUE` repeats the analysis in every subgroup.
- For `"maxcombo"`, `mc.alpha` integrates only the p-values that are not
  clear from simple bounds.

## Group sequential bounds

|  |  |
|----|----|
| [`gsbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md) | Efficacy bounds by alpha spending, with fixed or beta-spending futility bounds (`futility`, `binding`); `info` and `info.max` for the observed numbers of events |
| [`gsspend_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsspend_fast.md) | Spending functions: `"OF"`, `"Pocock"`, `"HSD"`, `"power"`, `"user"`; `gsbound_fast()` also has `"HP"` (Haybittle-Peto) |
| [`gsprob_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsprob_fast.md) | Probabilities of stopping at each look for given means |
| [`simbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simbound_fast.md) | Bounds from trials simulated under the null hypothesis, for example for the max-combo test |

``` r
# Two looks, O'Brien-Fleming type spending, one-sided alpha 0.025
bnd <- gsbound_fast(info.frac = c(0.5, 1), alpha = 0.025, sf.eff = "OF")
bnd

# Three looks with non-binding futility bounds by beta spending
events <- c(165, 248, 330)
bnd_fut <- gsbound_fast(info.frac = events / 330, futility = "beta",
                        sf.fut = "HSD", param.fut = -2, beta = 0.1,
                        mean = -log(0.7) * sqrt(events) / 2,
                        events = events)
plot(bnd_fut)
```

![Efficacy and futility bounds on the Z scale against the number of
events, meeting at the final look.](figures/bounds.png)

Bounds of `bnd_fut` on the Z scale; `scale = "hr"` or `"p"` shows hazard
ratios or nominal p-values.

## Power and timing [`simsummary_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simsummary_fast.md)

Compares every trial with the bounds, look by look: `eff.col` with
`efficacy` (and `futility`), or p-values `p.col` with the nominal levels
`alpha`. The rejection rate is the power, or the type I error when the
trials are generated under the null hypothesis.

``` r
oc <- simsummary_fast(res, eff.col = "logrank.z", efficacy = -bnd$upper)
oc
plot(oc, xaxis = "events")

# The same decisions from the one-sided p-values
simsummary_fast(res, p.col = "logrank.p", alpha = bnd$nominal.p)
```

![Cumulative probability of stopping for efficacy against the expected
number of events at the two looks.](figures/oc.png)

Cumulative probability of stopping; `xaxis` is `"look"`, `"events"` or
`"time"`.

## Events or sample size for a target power

|  |  |
|----|----|
| [`size_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/size_fast.md) | Solves for `"events"`, `"n"`, `"a.duration"` or `"followup"` by simulation with common random numbers, and gives an interval from the Monte Carlo error |
| [`eventtime_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/eventtime_fast.md) | Calendar times at which numbers of events are reached |

``` r
design <- list(nsim = 1000, n = c(250, 250), a.time = c(0, 25),
               a.rate = 20, e.median = list(12, 12 / 0.7),
               d.hazard = 0.005, seed = 4)
sz <- size_fast(design, looks = list(fraction = c(0.5, 1)), power = 0.9)
sz
plot(sz)

eventtime_fast(trials, events = c(165, 330))
```

![Simulated power of candidate designs against the final number of
events, with the target power, the solution and its
interval.](figures/size.png)

Candidates of the search with the solution and its interval. For the
sample size: `solve.for = "n"` with `followup`.

## Conditional power

|  |  |
|----|----|
| [`condpower_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/condpower_fast.md) | Conditional power of every trial at an interim look; `under` is `"trend"` (default), `"hr"`, `"null"` or `"mean"` |
| [`zmoments_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/zmoments_fast.md) | Means, standard deviations and correlations of the statistics, for `under = "mean"` |

``` r
cp <- condpower_fast(res, look = 1, bounds = bnd)
head(cp)

zm <- zmoments_fast(res)
cp_mean <- condpower_fast(res, look = 1, bounds = bnd, under = "mean",
                          mean = zm$mean, sigma = zm$sigma)
```

## Several hypotheses graphical procedures

|  |  |
|----|----|
| [`graph_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graph_fast.md) | Initial weights and transition matrix (Holm, fixed sequence, fallback, gatekeeping) |
| [`graphtest_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md) | The procedure with group sequential tests in every trial; `sf.eff` per hypothesis, `futility`, `look.back`, `info.type = "observed"` |

``` r
g <- graph_fast(c(PFS = 0.8, OS = 0.2), rbind(c(0, 1), c(1, 0)))

os_events <- tapply(os$n.event, os$look, mean)
gt <- graphtest_fast(list(PFS = pfs, OS = os), g, alpha = 0.025,
                     info.frac = list(c(280, 400) / 400,
                                      os_events / max(os_events)))
gt
plot(gt)
```

![Graph of the hypotheses PFS and OS with their initial levels,
transition weights and probabilities of rejection.](figures/graph.png)

`plot(g)` shows the weights, `plot(gt)` also the probabilities of
rejection.

## Several arms [`pairwise_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md)

Compares each experimental arm with the shared control. With
`event.looks`, `primary` names the arm whose comparison sets the looks.
The result has a column `arm` and goes to `simsummary_fast()`,
`graphtest_fast()` or `combtest_fast()`.

``` r
arms <- simdata_fast(nsim = 1000, n = c(150, 150, 150), a.time = c(0, 18),
                     a.rate = 25, e.median = list(12, 16, 18), seed = 5)
pw <- pairwise_fast(arms, control = 1, event.looks = c(200, 280),
                    primary = 3)

# Holm procedure for the two comparisons
graphtest_fast(pw, graph_fast(c("2" = 0.5, "3" = 0.5),
                              rbind(c(0, 1), c(1, 0))))
```

## Adaptive designs

|  |  |
|----|----|
| [`adapt_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md) | Changes the trials after an interim look: `arms` that continue, `n`, `alloc`, `a.rate`, enriched subgroups (`cells`), `stop.followup`. The data must come from `adaptable = TRUE` |
| [`combtest_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md) | Closed combination test with weights fixed in advance; `intersection` is `"bonferroni"`, `"simes"`, `"sidak"` or `"dunnett"`, `combination` is `"normal"` or `"fisher"`, and `selected` gives the hypotheses that continue |

``` r
# More patients and events when the interim result is promising
ad <- simdata_fast(nsim = 1000, n = c(150, 150), a.time = c(0, 20),
                   a.rate = 15, e.median = list(12, 16), seed = 6,
                   adaptable = TRUE)
cut1 <- cutoff_fast(ad, event.looks = 100)
cp1 <- analysis_fast(ad, control = 1, cutoff.looks = cut1) |>
  condpower_fast(look = 1, bounds = bnd, events = 200)
more <- cp1$crossed == "none" & cp1$cond.power >= 0.36 &
  cp1$cond.power < 0.8

ad2 <- adapt_fast(ad, cutoff = ifelse(more, cut1[, 1], NA), n = 450)
looks <- cbind(100, ifelse(more, 300, 200))
analysis_fast(ad2, control = 1,
              cutoff.looks = cutoff_fast(ad2, event.looks = looks)) |>
  combtest_fast(bounds = bnd)
```

## Treatment switching [`switch_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/switch_fast.md)

Changes only the outcomes after the switch. `when` is `"intermediate"`
(at progression), `"cutoff"` (from a calendar time on) or `"later"` (the
later of the two); `sims` limits it to the trials with a given interim
result. The effect is `aft.factor`, `hazard` or `median`.

``` r
# Control patients switch with probability 0.6: at progression, or at the
# first look if they progressed before it
sw <- switch_fast(onc, group = 1, prob = 0.6, when = "later",
                  cutoff = cuts[, 1], aft.factor = 1.3, seed = 7)
os_sw <- analysis_fast(sw, control = 1, cutoff.looks = cuts,
                       stat = "coxph",
                       tte.col = "e2_tte", event.col = "e2_event")
tapply(os_sw$cox.coef, os_sw$look, function(x) exp(mean(x)))
```

Switching rules inside the illness-death model: `switch.prop`, `h1s.*`,
`h0s.*` and `h12.switch.*` of `simdata_fast()`.

## Scenarios [`gen_scenario_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gen_scenario_fast.md)

``` r
scn <- gen_scenario_fast(
  scenarios = list(
    "Null"    = list(e.median = list(12, 12), null = TRUE),
    "PH"      = list(e.median = list(12, 12 / 0.7)),
    "Delayed" = list(e.hazard = list(log(2) / 12, log(2) / c(12, 20)),
                     e.time = c(0, 6, Inf))),
  shared = list(n = c(250, 250), a.time = c(0, 25), a.rate = 20))
scn   # plot(scn) draws the survival curves and the hazard ratio

power <- sapply(scn$scenarios, function(s) {
  do.call(simdata_fast, c(s$args, list(nsim = 1000, seed = 8))) |>
    analysis_fast(control = 1, event.looks = c(165, 330), side = 1) |>
    simsummary_fast(p.col = "logrank.p", alpha = bnd$nominal.p) |>
    subset(look == "overall", select = cum.reject, drop = TRUE)
})
power
```

## One chain with the native pipe

``` r
simdata_fast(nsim = 1000, n = c(250, 250), a.time = c(0, 25), a.rate = 20,
             e.median = list(12, 12 / 0.7), seed = 9) |>
  analysis_fast(control = 1, side = 1,
                cutoff.looks = \(x) cutoff_fast(x, event.looks = c(165, 330),
                                                max.time = c(NA, 42))) |>
  simsummary_fast(p.col = "logrank.p", alpha = bnd$nominal.p)
```

`cutoff.looks` of `analysis_fast()` and `pairwise_fast()`, and `cutoff`
of `switch_fast()` and `adapt_fast()`, accept a function of the data
([guide](https://gosukehommaEX.github.io/FastSurvival/dev/articles/simulation-pipe.md)).

## Install and documentation

``` r
install.packages("FastSurvival")                       # CRAN release
remotes::install_github("gosukehommaEX/FastSurvival")  # development version
vignette("FastSurvival", package = "FastSurvival")
```

- Basics:
  [introduction](https://gosukehommaEX.github.io/FastSurvival/dev/articles/FastSurvival.md),
  [native
  pipe](https://gosukehommaEX.github.io/FastSurvival/dev/articles/simulation-pipe.md),
  [your own data
  generator](https://gosukehommaEX.github.io/FastSurvival/dev/articles/external-data.md).
- Design and testing: [group sequential
  design](https://gosukehommaEX.github.io/FastSurvival/dev/articles/group-sequential-design.md),
  [design
  calculations](https://gosukehommaEX.github.io/FastSurvival/dev/articles/design-calculations.md),
  [graphical multiple
  testing](https://gosukehommaEX.github.io/FastSurvival/dev/articles/graphical-testing.md),
  [adaptive
  designs](https://gosukehommaEX.github.io/FastSurvival/dev/articles/adaptive-designs.md).
- Trial settings: [multi-arm
  trials](https://gosukehommaEX.github.io/FastSurvival/dev/articles/multi-arm-pairwise.md),
  [PFS and
  OS](https://gosukehommaEX.github.io/FastSurvival/dev/articles/correlated-pfs-os-gsd.md),
  [treatment
  switching](https://gosukehommaEX.github.io/FastSurvival/dev/articles/treatment-switching.md),
  [regional
  consistency](https://gosukehommaEX.github.io/FastSurvival/dev/articles/mrct-regional-consistency.md).
- Methods: [log-rank test and
  RMST](https://gosukehommaEX.github.io/FastSurvival/dev/articles/compare-logrank-rmst.md),
  [strong null
  scenario](https://gosukehommaEX.github.io/FastSurvival/dev/articles/investigate-freidlin-and-korn.md),
  [validation](https://gosukehommaEX.github.io/FastSurvival/dev/articles/validation.md),
  [speed
  comparison](https://gosukehommaEX.github.io/FastSurvival/dev/articles/speed-comparison.md).
- [Reference](https://gosukehommaEX.github.io/FastSurvival/dev/reference/index.md)
  of all functions and
  [changelog](https://gosukehommaEX.github.io/FastSurvival/dev/news/index.md).
  Issues:
  [github.com/gosukehommaEX/FastSurvival](https://github.com/gosukehommaEX/FastSurvival/issues).
