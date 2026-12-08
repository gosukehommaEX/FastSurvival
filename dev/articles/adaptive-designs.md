# Adaptive designs

``` r

library(FastSurvival)
```

## Overview

An adaptive design changes the trial at an interim analysis: the number
of events or the sample size, the experimental groups that continue, or
the population that is enrolled. FastSurvival simulates such trials in
three steps. `simdata_fast(adaptable = TRUE)` generates the trials so
that they can be changed,
[`adapt_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md)
generates them again after the interim analysis with the changes decided
in each trial (the patients enrolled by the interim analysis keep their
data, and the later patients keep their random numbers), and
[`combtest_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md)
tests the hypotheses with the inverse normal or the Fisher combination
test, with closed testing when there are several hypotheses. The
decisions are given as vectors and matrices over the simulated trials,
so that each step is one call for all of them.

A change that depends on the interim data can inflate the type I error
of the conventional log-rank test. The combination test with weights
fixed in advance (Lehmacher and Wassmer, 1999; Wassmer, 2006) keeps it
when the changes depend only on the log-rank statistics and the events
observed at the interim analysis (Bauer and Posch, 2004). The sections
below check this by simulation under the null hypothesis and show the
power under alternatives.

All the designs test at a one-sided level of 0.025 at one interim and
one final analysis, with O’Brien-Fleming type bounds for the information
fractions 0.5 and 1. The combination tests give the two stages the
weights `sqrt(0.5)` and `sqrt(0.5)`, fixed in advance, whatever the
numbers of events of the stages turn out to be.

``` r

alpha <- 0.025
b <- gsbound_fast(c(0.5, 1), alpha = alpha)
b
#> Group sequential bounds with 2 looks, by the normal approximation
#>  look info.frac alpha.spent beta.spent upper lower nominal.p
#>     1       0.5    0.001525         NA 2.963  -Inf  0.001525
#>     2       1.0    0.025000         NA 1.969 1.969  0.024500
```

## Re-estimating the number of events

Two groups of 150 patients are enrolled at 15 per month. The control
group has a median survival of 12 months, the interim analysis is at 100
events, and the final analysis is planned at 200 events.
[`condpower_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/condpower_fast.md)
gives the conditional power of each simulated trial at the interim
analysis under the current trend, for the planned 200 events. Following
the promising zone design of Mehta and Pocock (2011), a trial whose
conditional power is between 0.36 and 0.8 enrolls 150 more patients
([`adapt_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md)
with a total `n` of 450) and moves its final analysis to 300 events; the
other trials go on as planned. A second rule shows a change that
inflates the type I error of the conventional test: a trial whose
interim statistic is between 1.5 and the efficacy bound, on the scale on
which a large value favors the treatment, has its final analysis early,
at 110 events. Changing only the numbers of events needs no new data:
[`cutoff_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md)
takes one target per trial.

``` r

interim_events <- 100
planned_events <- 200

gen2 <- function(nsim, hr, seed) {
  simdata_fast(nsim = nsim, n = c(150, 150), a.time = c(0, 20), a.rate = 15,
               e.median = list(12, 12 / hr), seed = seed, adaptable = TRUE)
}

run_rules <- function(d) {
  cut1 <- d |> cutoff_fast(event.looks = interim_events)
  cp <- d |>
    analysis_fast(control = 1, cutoff.looks = cut1) |>
    condpower_fast(look = 1, bounds = b, events = planned_events)
  open <- cp$crossed != "efficacy" & !is.na(cp$z)
  promising <- open & cp$cond.power >= 0.36 & cp$cond.power < 0.8
  promising[is.na(promising)] <- FALSE
  early <- open & cp$z >= 1.5
  d_p <- d |> adapt_fast(cutoff = ifelse(promising, cut1[, 1], NA), n = 450)
  looks_p <- cbind(interim_events, ifelse(promising, 300, planned_events))
  looks_e <- cbind(interim_events, ifelse(early, 110, planned_events))
  list(promising = promising, early = early,
       planned = d |> analysis_fast(control = 1,
                                    event.looks = c(interim_events, planned_events)),
       zone = d_p |> analysis_fast(control = 1,
                                   cutoff.looks = cutoff_fast(d_p, event.looks = looks_p)),
       early_final = d |> analysis_fast(control = 1,
                                        cutoff.looks = cutoff_fast(d, event.looks = looks_e)))
}

reject_conventional <- function(r) {
  s <- r |> simsummary_fast(eff.col = "logrank.z", efficacy = -b$upper,
                            direction = "lower")
  s[s$look == "overall", "cum.reject"]
}
reject_combination <- function(r) {
  combtest_fast(r, bounds = b)$summary$probability[1]
}
rule_table <- function(x) {
  data.frame(
    design = c("As planned", "Promising zone", "Early final analysis"),
    changed = c(0, mean(x$promising), mean(x$early)),
    conventional = c(reject_conventional(x$planned), reject_conventional(x$zone),
                     reject_conventional(x$early_final)),
    combination = c(reject_combination(x$planned), reject_combination(x$zone),
                    reject_combination(x$early_final))
  )
}
```

Under the null hypothesis, with the same survival in both groups:

``` r

nsim0 <- 5000
ssr0 <- rule_table(run_rules(gen2(nsim0, hr = 1, seed = 11)))
ssr0
#>                 design changed conventional combination
#> 1           As planned  0.0000       0.0214      0.0214
#> 2       Promising zone  0.0766       0.0220      0.0224
#> 3 Early final analysis  0.0646       0.0316      0.0234
```

The column `changed` is the share of the trials that the rule changes,
and the other two columns are the probabilities of rejecting the null
hypothesis. With the planned numbers of events the combined statistic
equals the cumulative log-rank statistic, so the two tests agree in the
first row. With 5,000 trials the Monte Carlo standard error of a rate of
0.025 is about 0.0022. The early final analysis raises the type I error
of the conventional test to 0.0316, while the combination test gives
0.0234. Raising the number of events only when the conditional power is
promising gives 0.0220 for the conventional test, close to the level;
Mehta and Pocock (2011) describe the promising zones in which the
conventional test can be used. The combination test does not depend on
the rule (Cui, Hung, and Wang, 1999).

When the treatment effect is smaller than planned (hazard ratio 0.75),
the promising zone raises the power, at the cost of more patients in the
trials that it changes:

``` r

nsim1 <- 2000
ssr1 <- run_rules(gen2(nsim1, hr = 0.75, seed = 12))
power1 <- rule_table(ssr1)[1:2, ]
power1$mean_n <- c(300, 300 + 150 * mean(ssr1$promising))
power1
#>           design changed conventional combination mean_n
#> 1     As planned    0.00       0.5235      0.5235    300
#> 2 Promising zone    0.24       0.5705      0.5725    336
```

## Selecting the best of three experimental groups

Three experimental groups and a control (group 1) have 120 patients
each, enrolled at 20 per month; the control group has a median survival
of 12 months and the experimental groups have hazard ratios of 0.85,
0.75, and 0.65. At the 100th event of the trial, the experimental group
with the largest log-rank statistic in favor of the treatment is
selected. The other two experimental groups stop enrolling, and the
patients not yet enrolled, up to the total of 480, are allocated to the
selected group and the control. The final analysis takes place at the
200th event of the selected group and the control.

The decision is a function of the data and of the interim cutoff, so
that it can be given to
[`adapt_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md)
in a chain with the native pipe. The patients enrolled by the interim
analysis keep their data, so the decision computed on the original data
is the same.

``` r

gen4 <- function(nsim, hr, seed) {
  simdata_fast(nsim = nsim, n = rep(120, 4), a.time = c(0, 24), a.rate = 20,
               e.median = as.list(12 / c(1, hr)), seed = seed, adaptable = TRUE)
}
interim_cut <- function(x) cutoff_fast(x, event.looks = 100)
select_best <- function(x, cut) {
  r1 <- pairwise_fast(x, control = 1, cutoff.looks = cut)
  z <- matrix(NA_real_, nrow(cut), 3)
  z[cbind(r1$sim, r1$arm - 1)] <- -r1$logrank.z
  best <- max.col(z, ties.method = "first")
  cbind(TRUE, outer(best, 1:3, "=="))
}
final_looks_for <- function(keep) {
  function(x) {
    cbind(interim_cut(x),
          cutoff_fast(x, event.looks = 200, event.subset = keep[cbind(x$sim, x$group)]))
  }
}
```

``` r

nsim_sel <- 2000
d_sel <- gen4(nsim_sel, hr = c(0.85, 0.75, 0.65), seed = 21)
keep <- select_best(d_sel, interim_cut(d_sel))
res_sel <- d_sel |>
  adapt_fast(cutoff = interim_cut, arms = select_best, n = 480) |>
  pairwise_fast(control = 1, cutoff.looks = final_looks_for(keep))
colMeans(keep[, -1])
#> [1] 0.1235 0.2660 0.6105
```

The groups 2, 3, and 4 are selected with the probabilities above. The
hypotheses of the three comparisons are tested by the closed testing
principle with combination tests (Bauer and Kieser, 1999): every
intersection of the hypotheses is tested with the hypotheses still
selected at each stage, and a hypothesis is rejected when all the
intersections that contain it are. The intersections can be tested with
the Bonferroni, Simes (1986), or Dunnett (1955) test; the Dunnett test
uses the correlation 0.5 of the comparisons of equal groups with a
shared control.

``` r

closed <- function(r, keep, test) {
  combtest_fast(r, bounds = b, selected = unname(keep[, -1]), intersection = test)$summary
}
tests <- c("bonferroni", "simes", "dunnett")
power_sel <- sapply(tests, function(tt) {
  s <- closed(res_sel, keep, tt)
  stats::setNames(s$probability, s$quantity)
})
round(power_sel, 4)
#>     bonferroni  simes dunnett
#> 2       0.0360 0.0435  0.0425
#> 3       0.1340 0.1445  0.1480
#> 4       0.4630 0.4890  0.5085
#> any     0.6240 0.6660  0.6900
#> all     0.0015 0.0025  0.0015
```

The rows `2`, `3`, and `4` are the probabilities of rejecting the
hypothesis of each group, and `any` that of rejecting at least one. A
group that is not selected can be rejected only through the
intersections rejected at the interim analysis. Without bounds,
[`combtest_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md)
returns the combined statistics of the hypotheses, and
[`graphtest_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md)
applies a graphical procedure to them; with the Holm procedure the whole
study is one chain:

``` r

holm3 <- graph_fast(c("2" = 1 / 3, "3" = 1 / 3, "4" = 1 / 3),
                    matrix(0.5, 3, 3) - diag(0.5, 3))
d_sel |>
  adapt_fast(cutoff = interim_cut, arms = select_best, n = 480) |>
  pairwise_fast(control = 1, cutoff.looks = final_looks_for(keep)) |>
  combtest_fast(weights = c(1, 1)) |>
  graphtest_fast(holm3)
#> Graphical procedure applied to 2000 simulated trials (alpha 0.025, current looks only)
#>  quantity probability       se
#>         2      0.1270 0.007446
#>         3      0.3070 0.010310
#>         4      0.6425 0.010720
#>       any      0.7120 0.010130
#>       all      0.0850 0.006236
#>  futility      0.0000 0.000000
#> Bounds computed at 9 levels
```

Here every hypothesis is tested at the final analysis with its combined
statistic, including those of the groups that were not selected: their
patients enrolled before the interim analysis stay in follow-up
(`stop.followup = FALSE`, the default of
[`adapt_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md)),
and the second stage adds their events. The probabilities of rejecting
these groups, and of rejecting at least one hypothesis, are therefore
higher than with the closed test above, which uses only the selected
group after the interim analysis.

Under the global null hypothesis, the familywise error rate of the
closed Dunnett test is compared with that of testing the selected group
alone with its cumulative log-rank statistic, as if it had been the only
experimental group:

``` r

nsim_sel0 <- 3000
d_sel0 <- gen4(nsim_sel0, hr = c(1, 1, 1), seed = 22)
keep0 <- select_best(d_sel0, interim_cut(d_sel0))
res_sel0 <- d_sel0 |>
  adapt_fast(cutoff = interim_cut(d_sel0), arms = keep0, n = 480) |>
  pairwise_fast(control = 1, cutoff.looks = final_looks_for(keep0))

sel_arm <- max.col(keep0[, -1]) + 1
s <- res_sel0[res_sel0$arm == sel_arm[res_sel0$sim], ]
crossed <- -s$logrank.z >= b$upper[s$look]
fwer_sel <- c(
  dunnett = with(closed(res_sel0, keep0, "dunnett"), probability[quantity == "any"]),
  selected_alone = mean(tapply(crossed, s$sim, any, na.rm = TRUE))
)
fwer_sel
#>        dunnett selected_alone 
#>     0.02466667     0.04466667
```

Testing the selected group alone gives a familywise error rate of
0.0447, well above 0.025, because the best of three groups is selected;
the closed Dunnett test gives 0.0247, with a Monte Carlo standard error
of about 0.0029.

With `combination = "fisher"`, the stage-wise p-values are combined by
their product, the Fisher combination test (Bauer and Köhne, 1994;
Wassmer, 1999), instead of the inverse normal combination. Its critical
values are computed from the alpha spent at the looks.
[`combtest_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md),
like rpact, computes them only when they do not increase over the looks;
the O’Brien-Fleming type spending of `b` spends too little at the
interim analysis for this, so a spending function of Pocock type is
used:

``` r

bf <- gsbound_fast(c(0.5, 1), alpha = alpha, sf.eff = "Pocock")
fisher_sel <- combtest_fast(res_sel, bounds = bf, selected = unname(keep[, -1]),
                            intersection = "dunnett", combination = "fisher")
fisher_sel
#> Closed Fisher combination test (dunnett intersection tests) applied to 2000 simulated trials with 2 looks
#> Weights: 0.7071, 0.7071
#> Information fractions: 0.5, 1.0
#> Critical values: 0.015500, 0.002279
#>  quantity probability       se
#>         2      0.0510 0.004919
#>         3      0.1575 0.008145
#>         4      0.4900 0.011180
#>       any      0.6290 0.010800
#>       all      0.0150 0.002718
fisher0 <- combtest_fast(res_sel0, bounds = bf, selected = unname(keep0[, -1]),
                         intersection = "dunnett", combination = "fisher")
fisher0$summary
#>   quantity  probability           se
#> 1        2 0.0076666667 0.0015924707
#> 2        3 0.0090000000 0.0017242390
#> 3        4 0.0086666667 0.0016922919
#> 4      any 0.0236666667 0.0027752811
#> 5      all 0.0003333333 0.0003332778
```

The printed critical values are those of the products of the p-values.
Under the global null hypothesis the closed Fisher combination test
gives a familywise error rate of 0.0237.

## Enrichment

Two groups of 200 patients are enrolled at 10 per month, half of them
positive for a biomarker. The treatment works only in the positive
patients (median 18 against 12 months). At the 100th event, a trial in
which the negative patients show no benefit (log-rank statistic of the
negative subgroup not in favor of the treatment) enrolls only positive
patients from then on (`cells`), at half the accrual rate (`a.rate`);
the group sizes stay at 200.

``` r

nsim_e <- 2000
d_e <- simdata_fast(nsim = nsim_e, n = c(200, 200), a.time = c(0, 40), a.rate = 10,
                    e.median = list(12, list(12, 18)), prevalence = c(0.5, 0.5),
                    seed = 31, adaptable = TRUE)
cut_e <- d_e |> cutoff_fast(event.looks = 100)
r_e1 <- d_e |> analysis_fast(control = 1, cutoff.looks = cut_e, by.subgroup = TRUE)
neg <- r_e1[r_e1$population == "subgroup_1", ]
enrich <- (-neg$logrank.z[order(neg$sim)]) < 0
enrich[is.na(enrich)] <- FALSE
a_e <- d_e |>
  adapt_fast(cutoff = cut_e[, 1], cells = cbind(!enrich, TRUE),
             a.rate = ifelse(enrich, 5, NA))
counts <- table(enriched = factor(enrich[a_e$sim], c(FALSE, TRUE)),
                subgroup = a_e$subgroup, stage = a_e$stage)
n_trials <- as.vector(table(factor(enrich, c(FALSE, TRUE))))
ftable(round(sweep(counts, 1, n_trials, "/"), 1), row.vars = c("enriched", "subgroup"))
#>                   stage     0     1
#> enriched subgroup                  
#> FALSE    1              117.5  82.6
#>          2              117.2  82.6
#> TRUE     1              117.7   0.0
#>          2              117.4 164.9
```

The table gives the mean numbers of patients per trial by subgroup and
by stage (0 before and 1 after the interim analysis), for the 1016
trials that were not enriched and the 984 that were. The hypotheses of
the full population (F) and of the positive subgroup (S) are tested at
the interim analysis and at the 200th event with the closed combination
test; the enriched trials drop F after the interim analysis. With two
hypotheses the Simes test of the intersection is the test of Jenkins,
Stone, and Jennison (2011).

``` r

r_e <- a_e |>
  analysis_fast(control = 1, cutoff.looks = cbind(cut_e, cutoff_fast(a_e, event.looks = 200)),
                by.subgroup = TRUE)
combtest_fast(list(F = r_e[r_e$population == "overall", ],
                   S = r_e[r_e$population == "subgroup_2", ]),
              bounds = b, selected = cbind(F = !enrich, S = TRUE),
              intersection = "simes")
#> Closed inverse normal combination test (simes intersection tests) applied to 2000 simulated trials with 2 looks
#> Weights: 0.7071, 0.7071
#> Information fractions: 0.5, 1.0
#> Bounds: 2.963, 1.969
#>  quantity probability       se
#>         F      0.1880 0.008737
#>         S      0.4365 0.011090
#>       any      0.4535 0.011130
#>       all      0.1710 0.008419
```

## Changing the assumptions for later patients

[`adapt_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md)
also takes the specifications of the patients enrolled after the interim
analysis, in the form of
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md).
Suppose that, from month 6 of a trial with PFS and OS, the control
patients enrolled from then on may switch to the experimental treatment
at progression, with probability 0.5 and a median survival of 16 months
after the switch.
[`statediagram_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/statediagram_fast.md)
draws the states and transitions of the control group in each stage
(`stage = 0` before and `stage = 1` after the change).

``` r

l2 <- log(2)
d_x <- simdata_fast(nsim = 200, n = c(150, 150), a.time = c(0, 12), a.rate = 25,
                    h01.hazard = list(l2 / 4 - l2 / 12, l2 / 6 - l2 / 16),
                    h02.hazard = list(l2 / 12, l2 / 16), seed = 41, adaptable = TRUE)
a_x <- d_x |> adapt_fast(cutoff = 6, switch.prop = list(0.5, 0), h12.switch.median = 16)
states <- c("0" = "Progression-free", "1" = "Progressed",
            "1s" = "Progressed, switched", "2" = "Death")
op <- par(mfrow = c(1, 2))
statediagram_fast(a_x, stage = 0) |>
  plot(group = 1, labels = states[c("0", "1", "2")], main = "Enrolled by month 6")
statediagram_fast(a_x, stage = 1) |>
  plot(group = 1, labels = states, main = "Enrolled after month 6")
```

![](adaptive-designs_files/figure-html/later-patients-1.png)

``` r

par(op)
```

Switching of patients already enrolled, for example after an interim
analysis, is applied to the data by
[`switch_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/switch_fast.md)
(see the vignette on treatment switching).

## References

Bauer, P., & Köhne, K. (1994). Evaluation of experiments with adaptive
interim analyses. *Biometrics*, 50(4), 1029-1041.

Bauer, P., & Kieser, M. (1999). Combining different phases in the
development of medical treatments within a single trial. *Statistics in
Medicine*, 18(14), 1833-1848.

Bauer, P., & Posch, M. (2004). Letter to the editor: Modification of the
sample size and the schedule of interim analyses in survival trials
based on data inspections. *Statistics in Medicine*, 23(8), 1333-1335.

Cui, L., Hung, H. M. J., & Wang, S.-J. (1999). Modification of sample
size in group sequential clinical trials. *Biometrics*, 55(3), 853-857.

Dunnett, C. W. (1955). A multiple comparison procedure for comparing
several treatments with a control. *Journal of the American Statistical
Association*, 50(272), 1096-1121.

Jenkins, M., Stone, A., & Jennison, C. (2011). An adaptive seamless
phase II/III design for oncology trials with subpopulation selection
using correlated survival endpoints. *Pharmaceutical Statistics*, 10(4),
347-356.

Lehmacher, W., & Wassmer, G. (1999). Adaptive sample size calculations
in group sequential trials. *Biometrics*, 55(4), 1286-1290.

Mehta, C. R., & Pocock, S. J. (2011). Adaptive increase in sample size
when interim results are promising: A practical guide with examples.
*Statistics in Medicine*, 30(28), 3267-3284.

Simes, R. J. (1986). An improved Bonferroni procedure for multiple tests
of significance. *Biometrika*, 73(3), 751-754.

Wassmer, G. (1999). Multistage adaptive test procedures based on
Fisher’s product criterion. *Biometrical Journal*, 41(3), 279-293.

Wassmer, G. (2006). Planning and analyzing adaptive group sequential
survival trials. *Biometrical Journal*, 48(4), 714-729.
