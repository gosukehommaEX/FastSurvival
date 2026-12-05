# Dropout Distribution from Proportions of Dropout

Gives the dropout arguments of
[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
whose cumulative proportion of dropout takes the given values at the
given times: a Weibull distribution through two times (`d.dist`,
`d.shape` and `d.scale`), an exponential distribution through one time
(`d.hazard`), or a piecewise exponential distribution through any number
of times (`d.hazard` and `d.time`), for one or more groups and subgroup
cells.

## Usage

``` r
dropout_fast(time, prob, dist = c("weibull", "exponential", "piecewise"))
```

## Arguments

- time:

  Positive increasing times: two for `"weibull"`, one for
  `"exponential"`, and one or more for `"piecewise"`.

- prob:

  Cumulative proportions of dropout at `time`: in (0, 1) and increasing
  for `"weibull"`, in (0, 1) for `"exponential"`, and in \[0, 1) and not
  decreasing for `"piecewise"`.

- dist:

  The distribution of the dropout: `"weibull"` (default),
  `"exponential"`, or `"piecewise"`.

## Value

An object of class `"simargs_fast"`: a named list with
`d.dist = "weibull"`, `d.shape` and `d.scale` (`"weibull"`), `d.hazard`
(`"exponential"`), or `d.hazard` and, when some group has two or more
intervals, `d.time` (`"piecewise"`), with the attribute `"details"`, a
data frame with one row per group (and cell), or per interval for
`"piecewise"`: `group` and `cell` (when there are groups or cells), the
input, and the parameters (with the median of the dropout time for
`"weibull"` and `"exponential"`).

## Details

With the cumulative proportions `p_1 < p_2` at the times `t_1 < t_2`,
the Weibull distribution with survival function `exp(-(t / b)^a)` has
`a = (log H_2 - log H_1) / (log t_2 - log t_1)` and
`b = t_1 / H_1^(1 / a)`, where `H_j = -log(1 - p_j)`, as
`weibullDropout()` of the TrialSimulator package. A shape above 1 gives
a dropout hazard that increases with time. The exponential distribution
has the hazard `H_1 / t_1`. The piecewise exponential distribution is
that of
[`pwexp_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pwexp_fast.md)
with the survival probabilities `1 - p_j` (`prefix = "d"`): its hazard
after the last time is that of the last interval.

`time` and `prob` are numeric vectors, or lists with one element per
group, in which an element can be a list with one vector per subgroup
cell, as the hazards of
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md).
A vector is used for all groups and cells. The proportions are those of
dropout alone (without the events), at times since randomization.

## See also

[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md),
[`pwexp_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pwexp_fast.md)

## Examples

``` r
# 5 percent of dropout by month 12 and 15 percent by month 24
x <- dropout_fast(time = c(12, 24), prob = c(0.05, 0.15))
x
#> Arguments of simdata_fast() from dropout_fast(dist = "weibull")
#>   d.dist = "weibull"
#>   d.shape = 1.664
#>   d.scale = 71.53
#> 
#>  time1 prob1 time2 prob2 shape scale median
#>     12  0.05    24  0.15 1.664 71.53  57.39
d <- do.call(simdata_fast, c(list(nsim = 10, n = c(100, 100), a.time = c(0, 12),
                                  a.rate = 200 / 12, e.median = list(12, 16),
                                  seed = 1), x))
# 10 percent by month 12 in the control group and 5 percent in the
# treatment group (exponential)
dropout_fast(time = 12, prob = list(0.10, 0.05), dist = "exponential")
#> Arguments of simdata_fast() from dropout_fast(dist = "exponential")
#>   d.hazard = list(0.00878, 0.004274)
#> 
#>  group time prob   hazard median
#>      1   12 0.10 0.008780  78.95
#>      2   12 0.05 0.004274 162.16
# Piecewise exponential through three times
dropout_fast(time = c(6, 12, 24), prob = c(0.02, 0.05, 0.15),
             dist = "piecewise")
#> Arguments of simdata_fast() from dropout_fast(dist = "piecewise")
#>   d.hazard = c(0.003367, 0.005182, 0.009269)
#>   d.time = c(0, 6, 12, Inf)
#> 
#>  start end prob   hazard
#>      0   6 0.02 0.003367
#>      6  12 0.05 0.005182
#>     12  24 0.15 0.009269
```
