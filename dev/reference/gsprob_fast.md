# Stopping Probabilities of a Group Sequential Design

For statistics with a multivariate normal distribution, computes at each
look the probability of continuing to the look and then crossing the
efficacy bound (`prob.upper`) or falling below the futility bound
(`prob.lower`). With the bounds of
[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
and the mean and covariance of the statistics under a scenario, this
gives the analytic counterpart of the stopping probabilities that
[`simsummary_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simsummary_fast.md)
estimates from simulated trials.

## Usage

``` r
gsprob_fast(lower, upper, mean = 0, sigma)
```

## Arguments

- lower:

  Futility bounds (`-Inf` for none). At the last look the bound is
  usually equal to the efficacy bound.

- upper:

  Efficacy bounds (`Inf` for none).

- mean:

  Mean vector (recycled if of length 1).

- sigma:

  Covariance matrix.

## Value

A data frame with `look`, `prob.upper`, `prob.lower` and their
cumulative sums `cum.upper` and `cum.lower`.

## Details

The statistics are on the scale on which a large value favors the
treatment, as the bounds of
[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md);
the log-rank statistic `logrank.z` of
[`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
has the opposite sign.

Rectangle probabilities are computed with
[`mvtnorm::pmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/pmvnorm.html).
The Miwa algorithm, which is deterministic, is used for rectangles of at
most three coordinates and when the covariance matrix is that of a
Markov sequence (its inverse is tridiagonal), as for statistics with
independent increments. For four or more coordinates with other
covariance matrices, the Miwa algorithm was found to be inaccurate, and
for nine or more coordinates with two finite limits for some coordinate
(futility bounds at eight or more earlier looks), for which mvtnorm
leaves out terms of the inclusion-exclusion of the Miwa algorithm, the
Genz-Bretz algorithm is used, with a fixed seed, so that the results are
reproducible and the random number generator of the session is not
changed, and with an absolute error tolerance of 1e-5 for each
rectangle, which can be changed with
`options(FastSurvival.genz_abseps = ...)`. The number of grid points of
the Miwa algorithm (default 128) can be changed with
`options(FastSurvival.miwa_steps = ...)`.

The function is the same as `gs_prob()` of the DesignComplexSurvival
package (version 0.4.0), which has the same author, except that the
names of the columns of the result have a dot in place of the underscore
(`prob.upper`, `prob.lower`, `cum.upper` and `cum.lower` for
`prob_upper`, `prob_lower`, `cum_upper` and `cum_lower`).

## See also

[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md),
[`simsummary_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simsummary_fast.md)

## Examples

``` r
b <- gsbound_fast(c(0.5, 1))
corr <- matrix(c(1, sqrt(0.5), sqrt(0.5), 1), 2)
gsprob_fast(b$lower, b$upper, mean = 0, sigma = corr)
#>   look  prob.upper prob.lower   cum.upper cum.lower
#> 1    1 0.001525323      0.000 0.001525323     0.000
#> 2    2 0.023474677      0.975 0.025000000     0.975
gsprob_fast(b$lower, b$upper, mean = c(2, 2.9), sigma = corr)
#>   look prob.upper prob.lower cum.upper cum.lower
#> 1    1  0.1678772  0.0000000 0.1678772 0.0000000
#> 2    2  0.6570068  0.1751161 0.8248839 0.1751161
```
