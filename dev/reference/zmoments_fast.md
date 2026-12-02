# Moments of the Z Statistics of Simulated Trials

Estimates, from simulated trials, the mean, the standard deviation and
the correlations of the Z statistics of one or more hypotheses at their
looks, with their Monte Carlo standard errors. This is the simulation
counterpart of the approximate moments of the log-rank statistics of
DesignComplexSurvival (`lr_moments()` and `lr_cov()`); the mean and the
covariance can be passed to
[`condpower_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/condpower_fast.md)
with `under = "mean"`.

## Usage

``` r
zmoments_fast(data, col = "logrank.z", direction = "lower")
```

## Arguments

- data:

  A data frame from
  [`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
  with one population and one comparison (one hypothesis), or a named
  list of such data frames (one per hypothesis) that hold the same
  simulated trials.

- col:

  Name of the column with the Z statistic, one value or one per
  hypothesis. Defaults to `"logrank.z"`.

- direction:

  `"lower"` (default; the treatment is better when the statistic is
  small, as for `logrank.z`) or `"upper"`, one value or one per
  hypothesis.

## Value

A list with the mean vector `mean`, the covariance matrix `sigma`, the
standard deviations `sd` and the correlation matrix `cor` of the
statistics, named `"1"`, `"2"`, ... by look for one hypothesis and
`"<hypothesis>.<look>"` for several; their standard errors `se.mean`,
`se.sd` and `se.cor` (zero on the diagonal); the number of complete
trials `n` and of simulated trials `nsim`; and a data frame `looks` with
one row per statistic (`hypothesis`, `look`, `mean`, `sd`, `se.mean`,
`se.sd` and the number of trials in which the statistic is available,
`n.available`).

## Details

The statistics are put on the scale on which a large value favors the
treatment: with `direction = "lower"` (the sign of `logrank.z` of
[`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md))
they are negated. The moments are computed from the trials in which
every statistic is available (complete cases); their number is `n`. The
standard errors are those of large samples: `sd / sqrt(n)` for the mean,
`sd / sqrt(2 (n - 1))` for the standard deviation and
`(1 - r^2) / sqrt(n)` for a correlation `r` (for normally distributed
statistics).

## See also

[`condpower_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/condpower_fast.md),
[`graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md)

## Examples

``` r
d <- simdata_fast(nsim = 500, n = c(200, 200), a.time = c(0, 12),
                  a.rate = 400 / 12, e.median = list(12, 16), seed = 1)
r <- analysis_fast(d, control = 1, event.looks = c(100, 200, 300), side = 1)
zm <- zmoments_fast(r)
zm$looks
#>   hypothesis look     mean        sd    se.mean      se.sd n.available
#> 1               1 1.381215 0.9577655 0.04283257 0.03031754         500
#> 2               2 1.948374 0.9947544 0.04448677 0.03148840         500
#> 3               3 2.388342 1.0683052 0.04777606 0.03381661         500
round(zm$cor, 3)
#>       1     2     3
#> 1 1.000 0.702 0.562
#> 2 0.702 1.000 0.825
#> 3 0.562 0.825 1.000
# Conditional power under these moments
b <- gsbound_fast(c(1, 2, 3) / 3)
head(condpower_fast(r, look = 1, bounds = b, under = "mean",
                    mean = zm$mean, sigma = zm$sigma))
#>   sim          z events hr crossed cond.power cond.power.nonbinding
#> 1   1 -0.1803118    100 NA    none  0.2545320             0.2545320
#> 2   2 -0.3035140    100 NA    none  0.2272443             0.2272443
#> 3   3  2.8366364    100 NA    none  0.9424802             0.9424802
#> 4   4  1.3563654    100 NA    none  0.6718413             0.6718413
#> 5   5  0.9240266    100 NA    none  0.5518386             0.5518386
#> 6   6  2.1940561    100 NA    none  0.8582159             0.8582159
```
