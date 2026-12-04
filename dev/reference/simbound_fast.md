# Group Sequential Bounds from Simulated Trials under the Null Hypothesis

Determines efficacy bounds by alpha spending from the statistics of
trials simulated under the null hypothesis, without the normal
approximation of
[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md).
At each look the bound is set so that the proportion of the simulated
trials that cross it for the first time, among those that have not
crossed the bounds of the earlier looks, matches the alpha spent at that
look. This is useful for statistics whose values at the looks are not
jointly normal with the correlation `sqrt(t_j / t_k)`, such as the
max-combo test, the Gehan and Tarone-Ware tests, the weighted
Kaplan-Meier test, or the restricted mean survival time with a horizon
that changes with the look.

## Usage

``` r
simbound_fast(
  stat,
  alpha = 0.025,
  sf.eff = "OF",
  param.eff = NULL,
  info.frac = NULL,
  col = "logrank.z",
  direction = c("lower", "upper"),
  scale = c("z", "p")
)
```

## Arguments

- stat:

  Statistics of the trials simulated under the null hypothesis: a data
  frame from
  [`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
  (one population and one comparison, with the columns `sim`, `look` and
  `col`), or a numeric matrix with one row per simulated trial and one
  column per look.

- alpha:

  One-sided type I error.

- sf.eff, param.eff:

  Alpha spending function and its parameter (see
  [`gsspend_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsspend_fast.md)).

- info.frac:

  Information fractions used for spending (strictly increasing and
  ending at 1). For a data frame with a `look.value` column
  (event-driven looks), the default is `look.value` divided by its value
  at the last look; for a matrix, and for looks at calendar times
  (`time.looks`, whose `look.value` is the calendar time), it must be
  given.

- col:

  For a data frame, the name of the column of the statistic. Defaults to
  `"logrank.z"`.

- direction:

  For `scale = "z"`, `"lower"` (default, the treatment is better when
  the statistic is small, as for `logrank.z`) or `"upper"`.

- scale:

  `"z"` for a statistic or `"p"` for a one-sided p-value in the
  direction of benefit (`side = 1` in
  [`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)).

## Value

An object of class `c("gsbound_fast", "data.frame")` with the columns of
[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
(the bounds `upper` on the benefit-positive scale, `lower` equal to
`-Inf` at the interim looks and to `upper` at the last look, and
`nominal.p`, which is the cutoff of the one-sided p-value when
`scale = "p"`) and the columns `alpha.empirical` and
`alpha.empirical.se`. The attributes `method` (`"simulation"`) and
`nsim` record how the bounds were obtained.

## Details

The statistics are first put on the scale on which a large value favors
the treatment: Z statistics with `direction = "lower"` (the sign of
`logrank.z` of
[`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md))
are negated, and one-sided p-values (`scale = "p"`) are converted to
`qnorm(1 - p)`. With N simulated trials and cumulative alpha `a_k` spent
by look k (from
[`gsspend_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsspend_fast.md)),
the number of trials that cross by look k is the largest integer not
above `N a_k`. The bound at look k is the midpoint between the values of
the statistic at look k of the trials still in the study that are ranked
at those numbers, so that the target number of these trials cross it
(more when values are tied). A missing statistic never crosses a bound,
as in
[`simsummary_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simsummary_fast.md).
When `N a_k` leaves no trial to cross at look k, the bound is `Inf` with
a warning; more simulated trials are then needed.

The bounds depend on the null scenario of the simulation (the hazard of
the control group, the accrual and the censoring) and carry Monte Carlo
error: the column `alpha.empirical` gives the proportion of the
simulated trials that cross by each look and `alpha.empirical.se` its
binomial standard error. With about `1e5` trials the standard error for
a total alpha of 0.025 is about 0.0005. Bounds by the normal
approximation
([`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md))
are deterministic and are the usual choice for the log-rank test.

## See also

[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md),
[`simsummary_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simsummary_fast.md)

## Examples

``` r
# Null scenario: the same survival in both groups
d0 <- simdata_fast(nsim = 1000, n = c(150, 150), a.time = c(0, 12),
                   a.rate = 300 / 12, e.median = list(12, 12), seed = 1)
r0 <- analysis_fast(d0, control = 1, event.looks = c(100, 200), side = 1)
# Bounds for the log-rank statistic, close to those of gsbound_fast()
simbound_fast(r0, col = "logrank.z")
#> Group sequential bounds with 2 looks, from 1000 trials simulated under the null hypothesis
#>  look info.frac alpha.spent beta.spent upper lower nominal.p alpha.empirical
#>     1       0.5    0.001525         NA 3.324  -Inf 0.0004429           0.001
#>     2       1.0    0.025000         NA 1.960  1.96 0.0249946           0.025
#>  alpha.empirical.se
#>           0.0009995
#>           0.0049371
gsbound_fast(c(0.5, 1))
#> Group sequential bounds with 2 looks, by the normal approximation
#>  look info.frac alpha.spent beta.spent upper lower nominal.p
#>     1       0.5    0.001525         NA 2.963  -Inf  0.001525
#>     2       1.0    0.025000         NA 1.969 1.969  0.024500

# \donttest{
# Bounds for the one-sided p-value of a max-combo test of two weights
# (proportional and late difference), which is computed by the
# deterministic TVPACK algorithm
r0mc <- analysis_fast(d0, control = 1, event.looks = c(100, 200),
                      stat = "maxcombo", mc.rho = c(0, 0), mc.gamma = c(0, 1),
                      side = 1)
simbound_fast(r0mc, col = "maxcombo.p", scale = "p")
#> Group sequential bounds with 2 looks, from 1000 trials simulated under the null hypothesis
#>  look info.frac alpha.spent beta.spent upper lower nominal.p alpha.empirical
#>     1       0.5    0.001525         NA 3.307  -Inf 0.0004719           0.001
#>     2       1.0    0.025000         NA 1.953 1.953 0.0254226           0.025
#>  alpha.empirical.se
#>           0.0009995
#>           0.0049371
# }
```
