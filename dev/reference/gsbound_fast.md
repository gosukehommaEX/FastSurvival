# Bounds of a Group Sequential Design

Computes one-sided efficacy bounds by alpha spending and, optionally,
futility bounds that are fixed or obtained by beta spending, for a
vector of standardized statistics with a multivariate normal
distribution. The bounds can be applied to simulated trials with
[`simsummary_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simsummary_fast.md)
and with the graphical multiple testing procedure of
[`graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md),
and their stopping probabilities are computed analytically by
[`gsprob_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsprob_fast.md).

## Usage

``` r
gsbound_fast(
  info.frac = NULL,
  alpha = 0.025,
  sf.eff = "OF",
  param.eff = NULL,
  futility = c("none", "fixed", "beta"),
  fut.bound = NULL,
  sf.fut = "OF",
  param.fut = NULL,
  beta = 0.1,
  binding = FALSE,
  mean = NULL,
  corr = NULL,
  sigma.alt = NULL,
  fut.scale = c("z", "hr"),
  events = NULL,
  alloc = c(1, 1),
  info = NULL,
  info.max = NULL,
  final = TRUE
)
```

## Arguments

- info.frac:

  Information fractions used for spending (strictly increasing and
  ending at 1). Not given with `info`.

- alpha:

  One-sided type I error.

- sf.eff, param.eff:

  Alpha spending function and its parameter (see
  [`gsspend_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsspend_fast.md)),
  or `sf.eff = "HP"` with the nominal one-sided p-value of the interim
  bounds in `param.eff`.

- futility:

  `"none"`, `"fixed"` or `"beta"`.

- fut.bound:

  Fixed futility bounds at looks 1 to K - 1 (for `futility = "fixed"`),
  on the Z scale or, with `fut.scale = "hr"`, as hazard ratios.

- sf.fut, param.fut:

  Beta spending function and its parameter.

- beta:

  Total type II error for beta spending.

- binding:

  Whether the futility bounds are binding.

- mean:

  Mean vector of the statistics under the alternative (required for
  `futility = "beta"`).

- corr:

  Correlation matrix of the statistics under the null hypothesis.
  Defaults to `sqrt(t_j / t_k)` for j \<= k with `t = info.frac`.

- sigma.alt:

  Covariance matrix of the statistics under the alternative. Defaults to
  `corr`.

- fut.scale:

  Scale of `fut.bound`: `"z"` (default) or `"hr"` (hazard ratios, for
  `futility = "fixed"`; requires `events`).

- events:

  Optional numbers of events at the looks, used to convert hazard ratios
  and to add the bounds as hazard ratios to the result.

- alloc:

  Allocation ratio (control, treatment) for the hazard ratio scale.

- info:

  Observed information at the looks that were done (positive and
  strictly increasing; for example the numbers of events), in place of
  `info.frac` (see Details).

- info.max:

  Maximum information of the plan, with `info` (not used with
  `sf.eff = "user"` and `"HP"`).

- final:

  With `info`: whether its last element is the final look, at which the
  rest of `alpha` is spent. With `final = FALSE` all the given looks are
  interim looks (`fut.bound` then has one value per look).

## Value

An object of class `c("gsbound_fast", "data.frame")` with one row per
look: `look`, `info.frac`, cumulative `alpha.spent` and `beta.spent`,
the efficacy bound `upper`, the futility bound `lower` (`-Inf` when
there is none) and the one-sided nominal p-value of the efficacy bound
`nominal.p`. With `events`, the columns `events`, `hr.upper` and
`hr.lower` (the bounds as hazard ratios; `NA` where there is no futility
bound) follow. With `info`, the column `info` follows `look`,
`info.frac` is `info / info.max` (`info / info[K]` without `info.max`),
and the attributes `info.max` and `final` are set. The attribute
`method` is `"normal"`.

## Details

The efficacy bound at look k solves, under the null hypothesis (mean 0,
correlation `corr`), the equation that the probability of continuing to
look k and then crossing the bound equals the alpha spent at look k.
With `binding = TRUE` the continuation region at the earlier looks
includes the futility bounds; with `binding = FALSE` the futility bounds
are ignored for the efficacy bounds.

With `futility = "beta"`, the futility bound at look k solves, under the
alternative (mean `mean`, covariance `sigma.alt`), the equation that the
probability of continuing to look k and then falling below the bound
equals the beta spent at look k. The mean may take any value at each
look, so that non-proportional hazards are allowed. A futility bound
above the efficacy bound is set to the efficacy bound. At the last look
the futility bound equals the efficacy bound. With `binding = TRUE`, a
futility bound set to the efficacy bound at an interim look stops every
trial at that look, so that no alpha can be spent at the later looks;
the function then stops with an error that names that look.

The spending functions are those of
[`gsspend_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsspend_fast.md).
In addition, `sf.eff = "HP"` gives bounds of Haybittle-Peto type: the
efficacy bounds at the interim looks are the fixed nominal one-sided
p-value `param.eff`, and the bound at the last look spends the rest of
`alpha`. The cumulative proportions of `alpha` spent by the interim
bounds (without futility bounds) are computed first, and the bounds are
then obtained as with `sf.eff = "user"` and these proportions. In a
graphical multiple testing procedure the same proportions are used at
every level, as in the graphMTP application of Le, Yi and He (2026).

Fixed futility bounds can be given as hazard ratios
(`fut.scale = "hr"`). A hazard ratio `hr` at a look with `d` events
(`events`) is converted to `z = -log(hr) sqrt(p0 p1 d)`, where `p0` and
`p1` are the allocation proportions of the control and the treatment
group (`alloc`; the Schoenfeld approximation, as
`ms_test(fut_scale = "hr")` of DesignComplexSurvival with the expected
numbers of events). With `events`, the result also gives the bounds as
hazard ratios, `exp(-z / sqrt(p0 p1 d))`, so that the efficacy bound is
the largest hazard ratio that crosses it.

Bounds at the observed information are obtained with `info` (the
information observed at the looks that were done, for example the
numbers of events) and `info.max` (the maximum information of the plan)
in place of `info.frac`. The correlations of the statistics are
`sqrt(info[j] / info[k])`. At an interim look the spending function is
evaluated at `min(info / info.max, 1)`: an interim look at which the
information reaches `info.max` spends all of `alpha`, and the later
looks spend nothing and have the bound `Inf`. At the final look
(`final = TRUE`, the default, for the last element of `info`) the rest
of `alpha` is spent, whether the final information is below or above
`info.max`, as in the maximum information trials of Jennison and
Turnbull (2025, Section 8.2.2, with their under-running and
over-running) and the random over- and underrunning of Wassmer and
Brannath (2025, Section 3.3), whose example (two-sided level 0.05, 100
observations planned, looks at 30 and 60) the one-sided bounds of
`alpha = 0.025` reproduce to the three decimals given there. This is
also the computation of the boundary update of rpact
(`getDesignGroupSequential()` with `typeOfDesign = "asUser"` and the
alpha spent at the looks) and of `GroupSequentialTest` of
TrialSimulator. With `sf.eff = "user"`, `param.eff` gives the cumulative
proportions of `alpha` at the looks (ending at 1 at the final look), and
with `sf.eff = "HP"` the interim bounds are fixed; `info.max` is not
used for these two. Futility bounds can be fixed (`futility = "fixed"`)
but not obtained by beta spending. With `info`, unless binding futility
bounds enter the computation, the efficacy bounds are computed by the
recursive numerical integration of
[`graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md)
with `info.type = "observed"` (with the grid parameter `r = 48`), which
stays accurate when two looks are close or a look spends very little.

The statistics are on the scale on which a large value favors the
treatment, as in gsDesign and rpact. The log-rank statistic `logrank.z`
of
[`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
is negative when the treatment is better, so the bounds are applied to
it with the opposite sign, for example
`simsummary_fast(res, eff.col = "logrank.z", efficacy = -b$upper, direction = "lower")`,
or to the one-sided p-values (`side = 1`) with `p.col` and
`alpha = b$nominal.p`.

The probabilities are computed as in
[`gsprob_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsprob_fast.md):
with the Miwa algorithm for rectangles of at most three coordinates and
for covariance matrices of Markov sequences, such as the default `corr`,
except for rectangles of nine or more coordinates with two finite limits
for some coordinate (nine or more looks with futility bounds at the
earlier looks), and with the Genz-Bretz algorithm otherwise. The Miwa
algorithm uses 128 grid points; when the information of two looks
differs by less than about 2 per cent, or when a look spends less than
about 1e-6 of `alpha`, its error (of the order of 1e-7 in the
probability) can change a bound in the second or third decimal.
`options(FastSurvival.miwa_steps = 4096)` gives more grid points and
more accurate bounds (with `info`, see above).

The computation is that of `gs_bounds()` of the DesignComplexSurvival
package (version 0.4.0), which has the same author; `"HP"` and the class
of the result are added here. The names of the arguments and of the
columns of the result are those of `gs_bounds()` with a dot in place of
the underscore (for example `info.frac`, `sf.eff` and `fut.bound` for
`info_frac`, `sf_eff` and `fut_bound`, and the column `alpha.spent` for
`alpha_spent`).

## References

Haybittle JL (1971). Repeated assessment of results in clinical trials
of cancer treatment. British Journal of Radiology 44:793-797.

Jennison C, Turnbull BW (2025). Group Sequential and Adaptive Methods
for Clinical Trials, second edition. Chapman and Hall/CRC, Boca Raton.

Lan KKG, DeMets DL (1983). Discrete sequential boundaries for clinical
trials. Biometrika 70:659-663.

Le V, Yi M, He P (2026). graphMTP: an R Shiny interface for graphical
multiple testing and interim monitoring. arXiv:2611.27052.

Wassmer G, Brannath W (2025). Group Sequential and Confirmatory Adaptive
Designs in Clinical Trials, second edition. Springer, Cham.

## See also

[`gsspend_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsspend_fast.md),
[`gsprob_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsprob_fast.md),
[`simbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simbound_fast.md),
[`simsummary_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simsummary_fast.md)

## Examples

``` r
# O'Brien-Fleming type efficacy bounds at 50, 75 and 100 percent
gsbound_fast(c(0.5, 0.75, 1))
#> Group sequential bounds with 3 looks, by the normal approximation
#>  look info.frac alpha.spent beta.spent upper lower nominal.p
#>     1      0.50    0.001525         NA 2.963  -Inf  0.001525
#>     2      0.75    0.009649         NA 2.359  -Inf  0.009162
#>     3      1.00    0.025000         NA 2.014 2.014  0.022000

# Non-binding futility by beta spending with a delayed effect
gsbound_fast(c(0.5, 0.75, 1), futility = "beta", sf.fut = "HSD",
             param.fut = -2, mean = c(0.8, 1.9, 2.8))
#> Group sequential bounds with 3 looks, by the normal approximation
#>  look info.frac alpha.spent beta.spent upper   lower nominal.p
#>     1      0.50    0.001525    0.02689 2.963 -1.1285  0.001525
#>     2      0.75    0.009649    0.05449 2.359  0.1921  0.009162
#>     3      1.00    0.025000    0.10000 2.014  2.0141  0.022000

# Haybittle-Peto type: nominal p-value 0.001 at the interim looks
gsbound_fast(c(0.5, 0.75, 1), sf.eff = "HP", param.eff = 0.001)
#> Group sequential bounds with 3 looks, by the normal approximation
#>  look info.frac alpha.spent beta.spent upper lower nominal.p
#>     1      0.50    0.001000         NA 3.090  -Inf   0.00100
#>     2      0.75    0.001714         NA 3.090  -Inf   0.00100
#>     3      1.00    0.025000         NA 1.965 1.965   0.02468

# Futility bounds as hazard ratios (1 and 0.9) at 100 and 150 of 200
# events, allocation 1:1
gsbound_fast(c(0.5, 0.75, 1), futility = "fixed", fut.bound = c(1, 0.9),
             fut.scale = "hr", events = c(100, 150, 200))
#> Group sequential bounds with 3 looks, by the normal approximation
#>  look info.frac alpha.spent beta.spent upper  lower nominal.p events hr.upper
#>     1      0.50    0.001525         NA 2.963 0.0000  0.001525    100   0.5529
#>     2      0.75    0.009649         NA 2.359 0.6452  0.009162    150   0.6803
#>     3      1.00    0.025000         NA 2.014 2.0141  0.022000    200   0.7521
#>  hr.lower
#>    1.0000
#>    0.9000
#>    0.7521

# At the observed numbers of events 205, 285 and 393 of a plan with 387
# events (the boundary update example of rpact)
gsbound_fast(info = c(205, 285, 393), info.max = 387)
#> Group sequential bounds with 3 looks, by the normal approximation
#>  look info info.frac alpha.spent beta.spent upper lower nominal.p
#>     1  205    0.5297    0.002073         NA 2.867  -Inf  0.002073
#>     2  285    0.7364    0.009005         NA 2.393  -Inf  0.008356
#>     3  393    1.0155    0.025000         NA 2.014 2.014  0.022021
```
