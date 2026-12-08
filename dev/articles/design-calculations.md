# Design calculations

``` r

library(FastSurvival)
```

## Overview

This vignette covers the functions that design a group sequential trial:
spending functions and bounds
([`gsspend_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsspend_fast.md),
[`gsbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md),
[`gsprob_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsprob_fast.md)),
with futility bounds on the hazard ratio scale and bounds at the
observed information, bounds from trials simulated under the null
hypothesis
([`simbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simbound_fast.md)),
the moments of the statistics and the conditional power of simulated
trials
([`zmoments_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/zmoments_fast.md),
[`condpower_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/condpower_fast.md)),
the calendar times at which numbers of events are reached
([`eventtime_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/eventtime_fast.md)),
and the number of events or the sample size for a target power
([`size_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/size_fast.md)),
also with futility bounds by beta spending, binding or non-binding, and
the helper functions that give the parameters of the simulation models
([`pwexp_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pwexp_fast.md),
[`dropout_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/dropout_fast.md),
[`mixexp_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/mixexp_fast.md)).
Where the DesignComplexSurvival package computes the same quantity
without simulation (`gs_bounds()`, `ms_event_time()`, `ms_size()`), its
value is shown alongside.

Two scenarios are used. In scenario A the hazards are proportional: the
control group has an exponential survival with a median of 12 months and
the hazard ratio is 0.7. In scenario B the treatment has no effect for 3
months and a hazard ratio of 0.65 afterwards. All tests are one-sided at
the level 0.025.

``` r

alpha <- 0.025
l2 <- log(2)
h0 <- l2 / 12
```

## Spending functions and bounds

[`gsspend_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsspend_fast.md)
gives the cumulative alpha spent at the information fractions: the
O’Brien-Fleming and Pocock types of Lan and DeMets (1983), the family of
Hwang, Shih, and DeCani (1990), and the power family of Kim and DeMets
(1987).

``` r

t3 <- c(0.5, 0.75, 1)
spend <- cbind(OF = gsspend_fast(t3, alpha, "OF"),
               Pocock = gsspend_fast(t3, alpha, "Pocock"),
               HSD_minus4 = gsspend_fast(t3, alpha, "HSD", -4),
               power_3 = gsspend_fast(t3, alpha, "power", 3))
round(spend, 5)
#>           OF Pocock HSD_minus4 power_3
#> [1,] 0.00153 0.0155    0.00298 0.00313
#> [2,] 0.00965 0.0207    0.00890 0.01055
#> [3,] 0.02500 0.0250    0.02500 0.02500
```

[`gsbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
computes the efficacy bounds by alpha spending and, here, non-binding
futility bounds by beta spending with the Hwang-Shih-DeCani function,
for the mean of the statistics in scenario A with a final analysis at
330 events. The mean is that of the usual large-sample approximation of
the log-rank statistic with equal groups, `-log(HR) * sqrt(d) / 2` after
`d` events.
[`gsprob_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsprob_fast.md)
gives the probabilities of crossing the bounds at each look.

``` r

d_final <- 330
mu_a <- -log(0.7) * sqrt(t3 * d_final) / 2
corr3 <- sqrt(outer(t3, t3, pmin) / outer(t3, t3, pmax))
bnd <- gsbound_fast(t3, alpha = alpha, futility = "beta", sf.fut = "HSD",
                    param.fut = -2, mean = mu_a)
bnd
#> Group sequential bounds with 3 looks, by the normal approximation
#>  look info.frac alpha.spent beta.spent upper  lower nominal.p
#>     1      0.50    0.001525    0.02689 2.963 0.3622  0.001525
#>     2      0.75    0.009649    0.05449 2.359 1.0977  0.009162
#>     3      1.00    0.025000    0.10000 2.014 2.0141  0.022000
prob_a <- gsprob_fast(bnd$lower, bnd$upper, mean = mu_a, sigma = corr3)
prob_0 <- gsprob_fast(bnd$lower, bnd$upper, mean = 0, sigma = corr3)
```

With the futility bounds applied, the power is 0.8817 and the type I
error is 0.02353; the efficacy bounds are those of the full level 0.025,
because the futility bounds are non-binding.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
bounds on the Z scale.

``` r

bnd |> plot()
```

![](design-calculations_files/figure-html/bounds-plot-1.png)

A bound of Haybittle-Peto type stops at an interim look only for a
nominal one-sided p-value below a fixed small value; Haybittle (1971)
proposed a difference of more than three standard errors, which is used
here.

``` r

gsbound_fast(t3, alpha = alpha, sf.eff = "HP", param.eff = stats::pnorm(-3))
#> Group sequential bounds with 3 looks, by the normal approximation
#>  look info.frac alpha.spent beta.spent upper lower nominal.p
#>     1      0.50    0.001350         NA 3.000  -Inf   0.00135
#>     2      0.75    0.002297         NA 3.000  -Inf   0.00135
#>     3      1.00    0.025000         NA 1.968 1.968   0.02452
```

The bounds are computed by the code of `gs_bounds()` of
DesignComplexSurvival:

``` r

bnd_dcs <- DesignComplexSurvival::gs_bounds(t3, alpha = alpha, futility = "beta",
                                            sf_fut = "HSD", param_fut = -2, mean = mu_a)
max(abs(c(bnd$upper - bnd_dcs$upper, bnd$lower - bnd_dcs$lower)))
#> [1] 0
```

### Futility bounds on the hazard ratio scale

A futility rule is often stated as a hazard ratio: the trial stops at an
interim look when the observed hazard ratio is above a given value. With
`fut.scale = "hr"`, the fixed futility bounds `fut.bound` are hazard
ratios, which are converted to the Z scale with
`z = -log(hr) * sqrt(p0 * p1 * d)` at the numbers of events `d` of
`events` and the allocation proportions `p0` and `p1` of `alloc` (equal
groups by default). With `events` the result also gives the bounds as
hazard ratios (`hr.upper` and `hr.lower`), here for a futility bound of
a hazard ratio of 1 at the two interim looks of scenario A:

``` r

bnd_hr <- gsbound_fast(t3, alpha = alpha, futility = "fixed", fut.bound = c(1, 1),
                       fut.scale = "hr", events = t3 * d_final)
bnd_hr
#> Group sequential bounds with 3 looks, by the normal approximation
#>  look info.frac alpha.spent beta.spent upper lower nominal.p events hr.upper
#>     1      0.50    0.001525         NA 2.963 0.000  0.001525  165.0   0.6305
#>     2      0.75    0.009649         NA 2.359 0.000  0.009162  247.5   0.7409
#>     3      1.00    0.025000         NA 2.014 2.014  0.022000  330.0   0.8011
#>  hr.lower
#>    1.0000
#>    1.0000
#>    0.8011
```

The efficacy bound of a look on this scale is the largest observed
hazard ratio that crosses it.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
bounds on the hazard ratio scale.

``` r

bnd_hr |> plot(scale = "hr")
```

![](design-calculations_files/figure-html/hr-futility-plot-1.png)

## Bounds at the observed information

In a trial the analyses rarely take place at exactly the planned numbers
of events, and the bounds are computed again at the information observed
at the looks. With `info` (the observed information, here the numbers of
events) and `info.max` (the planned maximum) in place of `info.frac`,
[`gsbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
evaluates the spending function at `min(info / info.max, 1)` at the
interim looks, spends the rest of alpha at the final look, whether the
final information is below or above the plan, and uses the correlations
`sqrt(info_j / info_k)` of the observed information, as in the maximum
information trials of Jennison and Turnbull (2025, Section 8.2.2) and in
Wassmer and Brannath (2025, Section 3.3). This is also the boundary
update of rpact (`getDesignGroupSequential()` with
`typeOfDesign = "asUser"` and the alpha spent at the looks), whose
example is a trial planned with 387 events and analyzed at 205, 285, and
393 events:

``` r

obs <- gsbound_fast(info = c(205, 285, 393), info.max = 387)
obs
#> Group sequential bounds with 3 looks, by the normal approximation
#>  look info info.frac alpha.spent beta.spent upper lower nominal.p
#>     1  205    0.5297    0.002073         NA 2.867  -Inf  0.002073
#>     2  285    0.7364    0.009005         NA 2.393  -Inf  0.008356
#>     3  393    1.0155    0.025000         NA 2.014 2.014  0.022021
```

When the final analysis has fewer events than planned (under-running),
its bound is lower than the planned bound, since the rest of alpha is
spent with a higher correlation with the earlier looks. When an interim
analysis already has the planned number of events (over-running), it
spends all of alpha, and the later looks have the bound `Inf`:

``` r

rbind(planned = gsbound_fast(c(205, 285, 387) / 387, alpha = alpha)$upper,
      under_running = gsbound_fast(info = c(205, 285, 350), info.max = 387)$upper,
      over_running = gsbound_fast(info = c(205, 400, 450), info.max = 387)$upper)
#>                   [,1]     [,2]     [,3]
#> planned       2.866898 2.392988 2.011165
#> under_running 2.866898 2.392987 1.993459
#> over_running  2.866898 1.972389      Inf
```

The example of Wassmer and Brannath (2025, Section 3.3) plans 100
observations with looks at 30 and 60 and the O’Brien-Fleming type
spending function at the two-sided level 0.05. The bounds 3.929 and
2.670 of the first two looks stay the same, and the final bound 1.981
becomes 1.989 when the final analysis has 120 observations and 1.969
when it has 80. The one-sided bounds at the level 0.025 give the same
numbers to three decimals:

``` r

rbind(planned = gsbound_fast(info = c(30, 60, 100), info.max = 100)$upper,
      over_running = gsbound_fast(info = c(30, 60, 120), info.max = 100)$upper,
      under_running = gsbound_fast(info = c(30, 60, 80), info.max = 100)$upper) |>
  round(3)
#>                [,1] [,2]  [,3]
#> planned       3.929 2.67 1.981
#> over_running  3.929 2.67 1.989
#> under_running 3.929 2.67 1.969
```

At an interim analysis the information of the later looks is not known
yet. With `final = FALSE` all the given looks are interim looks, and
their bounds are those that the update will give at these looks:

``` r

gsbound_fast(info = c(205, 285), info.max = 387, final = FALSE)$upper
#> [1] 2.866898 2.392987
obs$upper[1:2]
#> [1] 2.866898 2.392987
```

`graphtest_fast(info.type = "observed")` computes these bounds in every
simulated trial at its own numbers of events (vignette *Graphical
multiple testing*).

## Bounds for the max-combo test

The bounds of
[`gsbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
assume that the statistics at the looks are jointly normal with the
correlation of independent increments. The p-values of a max-combo test
(Lin et al., 2020) do not have this structure, and
[`simbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simbound_fast.md)
takes the bounds from trials simulated under the null hypothesis
instead: at each look, the bound is set so that the share of the trials
that cross it for the first time matches the alpha spent. The max-combo
test here combines the log-rank and the Fleming-Harrington (0, 1)
statistics, which gives weight to late differences. The trials of
scenario B have 240 patients per group enrolled at 20 per month and
looks at 160 and 320 events.

``` r

gen_b <- function(nsim, hr_late, seed) {
  simdata_fast(nsim = nsim, n = c(240, 240), a.time = c(0, 24), a.rate = 20,
               e.hazard = list(c(h0, h0), c(h0, hr_late * h0)), e.time = c(0, 3, Inf),
               seed = seed)
}
analyze_b <- function(d) {
  d |> analysis_fast(control = 1, event.looks = c(160, 320),
                     stat = c("logrank", "maxcombo"), mc.rho = c(0, 0),
                     mc.gamma = c(0, 1), side = 1)
}
nsim0 <- 5000
r0 <- gen_b(nsim0, hr_late = 1, seed = 51) |> analyze_b()
sb_mc <- r0 |> simbound_fast(col = "maxcombo.p", scale = "p")
sb_mc
#> Group sequential bounds with 2 looks, from 5000 trials simulated under the null hypothesis
#>  look info.frac alpha.spent beta.spent upper lower nominal.p alpha.empirical
#>     1       0.5    0.001525         NA 2.982  -Inf  0.001432          0.0014
#>     2       1.0    0.025000         NA 1.993 1.993  0.023114          0.0250
#>  alpha.empirical.se
#>           0.0005288
#>           0.0022079
gs2 <- gsbound_fast(c(0.5, 1), alpha = alpha)
```

The column `alpha.empirical` is the share of the simulated trials that
cross by each look, with its standard error. For the log-rank statistic
the same procedure gives bounds near those of the normal approximation;
the bound at the first look rests on the 7 trials that cross it, so that
it carries a larger Monte Carlo error than the bound at the last look.

``` r

rbind(simulation = simbound_fast(r0, col = "logrank.z")$upper, normal = gs2$upper)
#>                [,1]     [,2]
#> simulation 3.098735 1.958515
#> normal     2.962588 1.968596
```

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
bounds of the max-combo p-values on the p-value scale.

``` r

sb_mc |> plot(scale = "p", events = c(160, 320))
```

![](design-calculations_files/figure-html/maxcombo-plot-1.png)

Under the delayed effect of scenario B, the log-rank test with its
bounds and the max-combo test with the simulated bounds have the powers

``` r

nsim1 <- 2000
r1 <- gen_b(nsim1, hr_late = 0.65, seed = 52) |> analyze_b()
oc_lr <- r1 |> simsummary_fast(eff.col = "logrank.z", efficacy = -gs2$upper,
                               direction = "lower")
oc_mc <- r1 |> simsummary_fast(p.col = "maxcombo.p", alpha = sb_mc$nominal.p)
c(log_rank = oc_lr[oc_lr$look == "overall", "cum.reject"],
  max_combo = oc_mc[oc_mc$look == "overall", "cum.reject"])
#>  log_rank max_combo 
#>    0.8215    0.8575
```

## Moments of the statistics and conditional power

[`zmoments_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/zmoments_fast.md)
estimates the mean, the standard deviation, and the correlation of the
log-rank statistics at the looks from the simulated trials, on the scale
on which a large value favors the treatment. Under the delayed effect
the means are smaller than under a hazard ratio of 0.65 from the start,
and the correlation of the two looks stays close to that of independent
increments, `sqrt(0.5)`.

``` r

zm <- r1 |> zmoments_fast()
data.frame(look = 1:2, mean = zm$mean, se = zm$se.mean,
           ph_0.65 = -log(0.65) * sqrt(c(160, 320)) / 2, sd = zm$sd)
#>   look     mean         se ph_0.65       sd
#> 1    1 1.642652 0.02253492 2.72451 1.007792
#> 2    2 2.901940 0.02254876 3.85304 1.008411
c(correlation = zm$cor[1, 2], se = zm$se.cor[1, 2], independent = sqrt(0.5))
#> correlation          se independent 
#>  0.71558555  0.01091061  0.70710678
```

These moments can be used where the design needs the distribution of the
statistics under the alternative, for example for beta spending: with
the simulated means the futility bound at the interim look is lower than
with the means of a hazard ratio of 0.65 from the start.

``` r

fut_sim <- gsbound_fast(c(0.5, 1), alpha = alpha, futility = "beta", sf.fut = "HSD",
                        param.fut = -2, mean = zm$mean, sigma.alt = zm$sigma)
fut_ph <- gsbound_fast(c(0.5, 1), alpha = alpha, futility = "beta", sf.fut = "HSD",
                       param.fut = -2, mean = -log(0.65) * sqrt(c(160, 320)) / 2)
c(simulated_moments = fut_sim$lower[1], hazard_ratio_0.65 = fut_ph$lower[1])
#> simulated_moments hazard_ratio_0.65 
#>        -0.3009131         0.7959727
```

[`condpower_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/condpower_fast.md)
gives the conditional power of every simulated trial at the interim
look: under the current trend, under a given hazard ratio, or under the
joint normal distribution with given moments (`under = "mean"`), here
those of
[`zmoments_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/zmoments_fast.md).
For the trials that continue after the interim look, the mean
conditional power can be compared with the share of them that cross the
final bound.

``` r

cp_trend <- r1 |> condpower_fast(look = 1, bounds = gs2)
cp_hr <- r1 |> condpower_fast(look = 1, bounds = gs2, under = "hr", hr = 0.65)
cp_mean <- r1 |> condpower_fast(look = 1, bounds = gs2, under = "mean",
                                mean = zm$mean, sigma = zm$sigma)
go_on <- cp_trend$crossed != "efficacy" & !is.na(cp_trend$z)
z2 <- -r1$logrank.z[r1$look == 2][order(r1$sim[r1$look == 2])]
c(trend = mean(cp_trend$cond.power[go_on]),
  hazard_ratio_0.65 = mean(cp_hr$cond.power[go_on]),
  moments = mean(cp_mean$cond.power[go_on]),
  observed = mean(z2[go_on] >= gs2$upper[2], na.rm = TRUE))
#>             trend hazard_ratio_0.65           moments          observed 
#>         0.5447148         0.8533094         0.8035769         0.8024350
```

Under `"mean"` the conditional distribution comes from the moments of
the same simulated statistics, so its mean estimates the observed share.
A hazard ratio of 0.65 from the start of follow-up overstates the
effect, and the current trend, which uses the hazard ratio estimated at
the interim look (Ortega-Villa et al., 2025), understates it, since that
estimate includes the months without effect.

## Calendar times of the analyses

[`eventtime_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/eventtime_fast.md)
gives the calendar time at which the mean number of events of the
simulated trials reaches a target, and the distribution of the times at
which the trials reach it. In scenario A with 500 patients enrolled at
20 per month:

``` r

d_a <- simdata_fast(nsim = 2000, n = c(250, 250), a.time = c(0, 25), a.rate = 20,
                    e.hazard = list(h0, 0.7 * h0), seed = 61)
et <- d_a |> eventtime_fast(events = c(165, 330))
et
#>   events     time reached time.mean   time.sd  time.q5 time.q25 time.q50
#> 1    165 21.62730       1  21.59787 0.7858293 20.30678 21.06525 21.60195
#> 2    330 36.08634       1  36.03878 1.3071354 33.90970 35.18178 35.99308
#>   time.q75 time.q95
#> 1 22.14937 22.86482
#> 2 36.88669 38.33974
```

`ms_event_time()` of DesignComplexSurvival solves for the time at which
the expected number of events reaches the target:

``` r

scn_a <- DesignComplexSurvival::ms_scenario(
  DesignComplexSurvival::ms_model(death = h0),
  DesignComplexSurvival::ms_model(death = 0.7 * h0),
  accrual = DesignComplexSurvival::ms_accrual(rate = 20))
cbind(FastSurvival = et$time,
      DesignComplexSurvival = DesignComplexSurvival::ms_event_time(scn_a, n = 500,
                                                                   events = c(165, 330)))
#>      FastSurvival DesignComplexSurvival
#> [1,]     21.62730              21.63544
#> [2,]     36.08634              36.11157
```

## Number of events and sample size

[`size_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/size_fast.md)
solves by simulation for the final number of events, the follow-up, the
sample size, or the accrual duration that gives a target power. All the
candidate designs use the same random numbers for the patient in each
place of the enrollment order (common random numbers), so that the
simulated power changes smoothly with the unknown, and the solution
comes with an interval from the Monte Carlo error of the power. In
scenario A, with looks at half and all of the events and O’Brien-Fleming
type bounds, the number of events for a power of 0.9 with 500 patients
is

``` r

gen_a <- function(nsim, n, seed) {
  list(nsim = nsim, n = c(n / 2, n / 2), a.time = c(0, n / 20), a.rate = 20,
       e.hazard = list(h0, 0.7 * h0), seed = seed)
}
sz_ev <- size_fast(gen_a(2000, 500, 71), looks = list(fraction = c(0.5, 1)),
                   power = 0.9)
sz_ev
#> Design solved by simulation for the final number of events (2000 simulated trials)
#> Solution: 340 (95% interval from the Monte Carlo error: 322 to 350)
#> Power for H1: 0.9035 (target 0.9, standard error 0.006603)
#> Sample size: 250 + 250; end of accrual: 25; final number of events: 340; follow-up: -
#> Looks:
#>  look events time cutoff.mean reached n.event.H1
#>     1    170   NA       21.99       1        170
#>     2    340   NA       37.34       1        340
#> Probabilities:
#>  quantity probability       se
#>        H1      0.9035 0.006603
#>       any      0.9035 0.006603
#>       all      0.9035 0.006603
#>  futility      0.0000 0.000000
```

and the sample size with the final analysis 12 months after the end of
accrual, with fewer simulated trials, is

``` r

sz_n <- size_fast(gen_a(1000, 500, 72), looks = list(fraction = c(0.5, 1)),
                  power = 0.9, solve.for = "n", followup = 12)
sz_n
#> Design solved by simulation for the total sample size (1000 simulated trials)
#> Solution: 480 (95% interval from the Monte Carlo error: 448 to 504)
#> Power for H1: 0.901 (target 0.9, standard error 0.009445)
#> Sample size: 240 + 240; end of accrual: 24; final number of events: 321; follow-up: 12
#> Looks:
#>  look events time cutoff.mean reached n.event.H1
#>     1    161   NA       21.29       1        161
#>     2    321   NA       36.04       1        321
#> Probabilities:
#>  quantity probability       se
#>        H1       0.901 0.009445
#>       any       0.901 0.009445
#>       all       0.901 0.009445
#>  futility       0.000 0.000000
```

`ms_size()` of DesignComplexSurvival solves the same problems with the
normal approximation:

``` r

lk_a <- DesignComplexSurvival::ms_looks("os", fraction = c(0.5, 1))
ts_a <- DesignComplexSurvival::ms_test()
dcs_ev <- DesignComplexSurvival::ms_size(scn_a, looks = lk_a, test = ts_a, power = 0.9,
                                         solve_for = "events", n = 500)$solution
dcs_n <- DesignComplexSurvival::ms_size(scn_a, looks = lk_a, test = ts_a, power = 0.9,
                                        solve_for = "n", followup = 12)$solution
data.frame(unknown = c("events", "n"),
           FastSurvival = c(sz_ev$solution, sz_n$solution),
           lower = c(sz_ev$interval[["lower"]], sz_n$interval[["lower"]]),
           upper = c(sz_ev$interval[["upper"]], sz_n$interval[["upper"]]),
           DesignComplexSurvival = c(dcs_ev, dcs_n))
#>   unknown FastSurvival lower upper DesignComplexSurvival
#> 1  events          340   322   350              332.3169
#> 2       n          480   448   504              494.2722
```

The solutions of `ms_size()` are inside the intervals of
[`size_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/size_fast.md).

The width of the interval is set by the Monte Carlo error of the power
and by how fast the power changes with the unknown: its half-width is
about the standard error of the power times `qnorm(0.975)`, divided by
the slope of the power. The slope near the solution, from the evaluated
candidates (`curve`), gives

``` r

half_width <- function(sz) {
  cv <- sz$curve
  w <- unname(diff(sz$interval))
  near <- cv$value >= sz$interval[["lower"]] - w & cv$value <= sz$interval[["upper"]] + w
  slope <- unname(stats::coef(stats::lm(power ~ value, data = cv[near, ]))[2])
  c(slope = slope, se = sz$se, predicted = stats::qnorm(0.975) * sz$se / slope,
    observed = unname(diff(sz$interval)) / 2)
}
rbind(events = half_width(sz_ev), n = half_width(sz_n))
#>               slope          se predicted observed
#> events 0.0008992396 0.006602566  14.39082       14
#> n      0.0006469622 0.009444522  28.61206       28
```

With 1,000 simulated trials instead of 2,000, the standard error of the
power is about 1.4 times as large, which widens the interval in the same
proportion for a given slope; more trials narrow it.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
evaluated candidates of the number of events near the solution, with the
power against the unknown and intervals of plus or minus `qnorm(0.975)`
standard errors, the target power, the solution and its interval:

``` r

plot(sz_ev)
```

![](design-calculations_files/figure-html/size-plot-1.png)

### Futility bounds by beta spending

Futility bounds can be given as fixed values in `test$futility`
(`bound`), or computed by beta spending: with a spending function for
beta (`sf.fut`, `param.fut`),
[`size_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/size_fast.md)
computes the futility bounds of each candidate design again, with beta
equal to 1 minus the target power, the information fractions of the mean
numbers of events of its simulated trials, and the mean Z statistics of
these trials at each look as the means under the alternative, as
`ms_size()` of DesignComplexSurvival does with
`ms_test(futility = "beta")`. With `binding = TRUE` the efficacy bounds
are computed with the futility bounds as binding bounds, which lowers
them. For scenario A with O’Brien-Fleming type spending of beta:

``` r

fut_beta <- function(binding) {
  list(futility = list(hypothesis = "H1", sf.fut = "OF", binding = binding))
}
sz_nb <- size_fast(gen_a(2000, 500, 73), looks = list(fraction = c(0.5, 1)),
                   power = 0.9, test = fut_beta(FALSE))
sz_b <- size_fast(gen_a(2000, 500, 73), looks = list(fraction = c(0.5, 1)),
                  power = 0.9, test = fut_beta(TRUE))
sz_b
#> Design solved by simulation for the final number of events (2000 simulated trials)
#> Solution: 334 (95% interval from the Monte Carlo error: 321 to 356)
#> Power for H1: 0.9005 (target 0.9, standard error 0.006693)
#> Sample size: 250 + 250; end of accrual: 25; final number of events: 334; follow-up: -
#> Looks:
#>  look events time cutoff.mean reached n.event.H1
#>     1    167   NA       21.75       1        167
#>     2    334   NA       36.54       1        334
#> Futility bounds by beta spending:
#>  look info.frac z.mean beta.spent lower
#>     1       0.5  2.331    0.02001 0.277
#>     2       1.0  3.294    0.10000    NA
#> Probabilities:
#>  quantity probability       se
#>        H1      0.9005 0.006693
#>       any      0.9005 0.006693
#>       all      0.9005 0.006693
#>  futility      0.0235 0.003387
```

The futility bounds of the solution are in `futility`. The two settings
with the solutions of `ms_size()`:

``` r

dcs_beta <- lapply(c(FALSE, TRUE), function(binding) {
  DesignComplexSurvival::ms_size(scn_a, looks = lk_a,
                                 test = DesignComplexSurvival::ms_test(futility = "beta",
                                                                       binding = binding),
                                 power = 0.9, solve_for = "events", n = 500)
})
data.frame(binding = c(FALSE, TRUE),
           events = c(sz_nb$solution, sz_b$solution),
           lower = c(sz_nb$interval[["lower"]], sz_b$interval[["lower"]]),
           upper = c(sz_nb$interval[["upper"]], sz_b$interval[["upper"]]),
           final_bound = c(sz_nb$bounds$upper[2], sz_b$bounds$upper[2]),
           futility = c(sz_nb$futility$lower[1], sz_b$futility$lower[1]),
           events_dcs = vapply(dcs_beta, function(d) d$solution, numeric(1)),
           futility_dcs = vapply(dcs_beta, function(d) d$looks$z_lower[1], numeric(1)))
#>   binding events lower upper final_bound  futility events_dcs futility_dcs
#> 1   FALSE    339   324   358    1.968731 0.3009574   339.3181    0.2637757
#> 2    TRUE    334   321   356    1.954642 0.2769975   336.7047    0.2534833
```

The binding futility bounds lower the efficacy bound at the final look
and the number of events needed a little; here the change is smaller
than the Monte Carlo error of the solution.
`inst/validation/validate_size.R` compares
[`size_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/size_fast.md)
with `ms_size()` for three designs with futility bounds by beta
spending, binding and non-binding.

## Parameters of the simulation models

[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
takes hazards, but a design is often described by survival
probabilities, medians, or proportions of dropout. Helper functions
convert them into arguments of
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md),
which are passed with
[`do.call()`](https://rdrr.io/r/base/do.call.html).
[`pwexp_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pwexp_fast.md)
gives piecewise exponential hazards through survival probabilities at
given times, here a control group with survival probabilities of 0.8 and
0.5 at 6 and 12 months and a treatment group with 0.85 and 0.6:

``` r

pw <- pwexp_fast(time = c(6, 12), surv = list(c(0.8, 0.5), c(0.85, 0.6)))
pw
#> Arguments of simdata_fast() from pwexp_fast(prefix = "e")
#>   e.hazard = list(c(0.03719, 0.07833), c(0.02709, 0.05805))
#>   e.time = list(c(0, 6, Inf), c(0, 6, Inf))
#> 
#>  group start end surv  hazard
#>      1     0   6 0.80 0.03719
#>      1     6  12 0.50 0.07833
#>      2     0   6 0.85 0.02709
#>      2     6  12 0.60 0.05805
```

[`dropout_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/dropout_fast.md)
gives the dropout from the cumulative proportions of dropout at given
times, here a Weibull distribution with 5 percent of dropout by month 12
and 15 percent by month 24 (`dist = "exponential"` and `"piecewise"`
give the other distributions):

``` r

dr <- dropout_fast(time = c(12, 24), prob = c(0.05, 0.15))
dr
#> Arguments of simdata_fast() from dropout_fast(dist = "weibull")
#>   d.dist = "weibull"
#>   d.shape = 1.664
#>   d.scale = 71.53
#> 
#>  time1 prob1 time2 prob2 shape scale median
#>     12  0.05    24  0.15 1.664 71.53  57.39
```

A large simulated trial reproduces the survival probabilities of each
group and the proportions of dropout:

``` r

d_h <- do.call(simdata_fast, c(list(nsim = 1, n = c(20000, 20000), a.time = c(0, 1),
                                    a.rate = 40000, seed = 81), pw, dr))
rbind(surv_6 = tapply(d_h$surv_time > 6, d_h$group, mean),
      surv_12 = tapply(d_h$surv_time > 12, d_h$group, mean),
      dropout_12 = tapply(d_h$dropout_time <= 12, d_h$group, mean),
      dropout_24 = tapply(d_h$dropout_time <= 24, d_h$group, mean))
#>                  1       2
#> surv_6     0.79935 0.85150
#> surv_12    0.50170 0.60030
#> dropout_12 0.04960 0.04830
#> dropout_24 0.14990 0.14645
```

[`mixexp_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/mixexp_fast.md)
gives the median of a population made of subgroups with exponential
survival, or the median of one subgroup for a given median of the
population, for example when 30 percent of the patients have a median of
10 months and the others a median of 6 months:

``` r

mixexp_fast(prop = c(0.3, 0.7), median = c(10, 6))
#> [1] 6.928296
mixexp_fast(prop = c(0.3, 0.7), median = c(10, NA), overall = 8)
#> [1] 10.000000  7.305935
```

[`pfsos_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pfsos_fast.md)
gives the hazards of the illness-death model from the medians of PFS and
OS (vignette *Correlated PFS and OS in a group sequential design*).

## References

Haybittle, J. L. (1971). Repeated assessment of results in clinical
trials of cancer treatment. *British Journal of Radiology*, 44(526),
793-797.

Hwang, I. K., Shih, W. J., & DeCani, J. S. (1990). Group sequential
designs using a family of type I error probability spending functions.
*Statistics in Medicine*, 9(12), 1439-1445.

Jennison, C., & Turnbull, B. W. (2025). *Group Sequential and Adaptive
Methods for Clinical Trials* (2nd ed.). Chapman and Hall/CRC.

Kim, K., & DeMets, D. L. (1987). Design and analysis of group sequential
tests based on the type I error spending rate function. *Biometrika*,
74(1), 149-154.

Lan, K. K. G., & DeMets, D. L. (1983). Discrete sequential boundaries
for clinical trials. *Biometrika*, 70(3), 659-663.

Lin, R. S., Lin, J., Roychoudhury, S., et al. (2020). Alternative
analysis methods for time to event endpoints under nonproportional
hazards: a comparative analysis. *Statistics in Biopharmaceutical
Research*, 12(2), 187-198.

Ortega-Villa, A. M., Grieco, M. C., Rubenstein, K., Wang, J., &
Proschan, M. A. (2025). Futility monitoring in clinical trials.
*Statistics in Medicine*, 44, e70157.

Wassmer, G., & Brannath, W. (2025). *Group Sequential and Confirmatory
Adaptive Designs in Clinical Trials* (2nd ed.). Springer.
