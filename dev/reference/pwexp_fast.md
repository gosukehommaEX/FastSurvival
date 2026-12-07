# Piecewise Exponential Hazards from Survival Probabilities

Gives the hazards of a piecewise exponential distribution whose survival
function takes the given values at the given times, as arguments of
[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
(`e.hazard` and `e.time`, or those of another piecewise exponential
specification chosen by `prefix`), for one or more groups and subgroup
cells.

## Usage

``` r
pwexp_fast(time, surv, prefix = "e")
```

## Arguments

- time:

  Positive increasing times.

- surv:

  Survival probabilities at `time`, in (0, 1\] and not increasing.

- prefix:

  The specification of
  [`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md):
  `"e"` (default; `e.hazard` and `e.time`), `"d"`, `"d1"`, `"h01"`,
  `"h02"`, `"h12"`, `"h12.switch"`, `"h1s"`, `"h0s"`, `"h01.switch"` or
  `"h02.switch"`.

## Value

An object of class `"simargs_fast"`: a named list with `<prefix>.hazard`
and, when some group has two or more intervals, `<prefix>.time`, with
the attribute `"details"`, a data frame with one row per interval of
each group (and cell): `group` and `cell` (when there are groups or
cells), `start`, `end`, `surv` (the survival probability at `end`) and
`hazard`.

## Details

With times `t_1 < ... < t_J` and survival probabilities
`S_1 >= ... >= S_J`, the hazard in `(t_(j-1), t_j]` is
`-(log S_j - log S_(j-1)) / (t_j - t_(j-1))`, with `t_0 = 0` and
`S_0 = 1`. The hazard of the last interval continues after `t_J`, since
the breakpoints of
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
end at `Inf`: the breakpoints are `c(0, t_1, ..., t_(J-1), Inf)`. (The
function `solvePiecewiseConstantExponentialDistribution()` of the
TrialSimulator package gives the same hazards; its generator censors the
times at `t_J`.) Equal survival probabilities give a hazard of 0.

`time` and `surv` are numeric vectors, or lists with one element per
group, in which an element can be a list with one vector per subgroup
cell, as the hazards of
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md).
A vector is used for all groups and cells. For the survival times of a
single endpoint (`prefix = "e"`) in a trial with two or more groups,
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
needs one element per group, so give `surv` (or `time`) as a list with
one element per group, also when the groups have the same values. The
breakpoints are returned only when some group or cell has two or more
intervals (with one interval, the hazard is constant).

## See also

[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md),
[`pfsos_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pfsos_fast.md)

## Examples

``` r
x <- pwexp_fast(time = c(0.4, 1.2, 4, 5.5, 9),
                surv = c(0.9, 0.75, 0.64, 0.42, 0.28))
x
#> Arguments of simdata_fast() from pwexp_fast(prefix = "e")
#>   e.hazard = c(0.2634, 0.2279, 0.05664, 0.2808, 0.1158)
#>   e.time = c(0, 0.4, 1.2, 4, 5.5, Inf)
#> 
#>  start end surv  hazard
#>    0.0 0.4 0.90 0.26340
#>    0.4 1.2 0.75 0.22790
#>    1.2 4.0 0.64 0.05664
#>    4.0 5.5 0.42 0.28081
#>    5.5 9.0 0.28 0.11585
# Survival of 0.8 and 0.5 at 6 and 12 months (control) and 0.85 and 0.6
x <- pwexp_fast(time = c(6, 12), surv = list(c(0.8, 0.5), c(0.85, 0.6)))
d <- do.call(simdata_fast, c(list(nsim = 10, n = c(100, 100), a.time = c(0, 10),
                                  a.rate = 20, seed = 1), x))
```
