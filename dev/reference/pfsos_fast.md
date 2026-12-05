# Illness-Death Model from the Medians of PFS and OS

Gives the transition hazards of the illness-death model of
[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
(`h01.hazard`, `h02.hazard` and `h12.hazard`) that are constant and give
PFS (the first endpoint) and OS (the terminal endpoint) the given
medians, for one or more groups and subgroup cells. The value is a list
of arguments of
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
that can be combined with its other arguments.

## Usage

``` r
pfsos_fast(
  median.pfs,
  median.os,
  model = c("fleischer", "markov"),
  corr = NULL,
  h12 = NULL
)
```

## Arguments

- median.pfs, median.os:

  Medians of PFS and OS (`median.os` not smaller than `median.pfs`).

- model:

  `"fleischer"` (default) or `"markov"`.

- corr:

  Pearson correlation of PFS and OS, for `model = "markov"` (give `corr`
  or `h12`).

- h12:

  Hazard of death after progression, for `model = "markov"` (give `corr`
  or `h12`).

## Value

An object of class `"simargs_fast"`: a named list of arguments of
[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
(`h01.hazard`, `h02.hazard`, and `h12.hazard` for `"markov"`), with the
attribute `"details"`, a data frame with one row per group (and subgroup
cell): `group` and `cell` (when there are groups or cells), the medians,
`h01`, `h02`, `h12`, the Pearson correlation `corr` of PFS and OS, and
the probability `prob.progression` that progression comes before death.
Combine it with the other arguments by
[`c()`](https://rdrr.io/r/base/c.html) (which drops the class), as in
the examples.

## Details

With constant transition hazards `h01` (progression), `h02` (death
without progression) and `h12` (death after progression), PFS is
exponential with hazard `lambda = h01 + h02 = log(2) / median.pfs`, and
the survival function of OS is
`S(t) = exp(-lambda t) + h01 (exp(-h12 t) - exp(-lambda t)) / (lambda - h12)`
(Meller, Beyersmann and Rufibach 2019, Appendix A.1), and
`exp(-lambda t) (1 + h01 t)` when `h12 = lambda`.

With `model = "fleischer"` the hazard of death does not change at
progression (`h12 = h02`), as in the model of Fleischer,
Gaschler-Markefski and Bluhmki (2009). Then OS is exponential with
hazard `h02 = log(2) / median.os`, and
`h01 = log(2) / median.pfs - h02`. `h12.hazard` is not returned, since
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
uses `h02.hazard` after progression when it is not given. The hazards
are those of `ms_fleischer()` of the DesignComplexSurvival package.

With `model = "markov"` either `h12` is given, or it is found from the
Pearson correlation `corr` of PFS and OS; `h01` is the value for which
`S(median.os) = 1/2`, and `h02 = lambda - h01`. With constant hazards
the time of the first event, the kind of the first event (progression
with probability `p = h01 / lambda`) and the time from progression to
death (exponential with hazard `h12`) are independent, so that OS is PFS
plus that time after a progression, and
`corr = (1 / lambda) / sqrt(1 / lambda^2 + (2 p - p^2) / h12^2)`. The
correlation increases with `h12` up to its value when no death occurs
before progression (`h02 = 0`), and `h12` is found by
[`uniroot()`](https://rdrr.io/r/stats/uniroot.html). The model with
`h12 = h02` is the model of `"fleischer"`, whose correlation is
`median.pfs / median.os`. The function `solveThreeStateModel()` of the
TrialSimulator package finds the hazards for a correlation by a grid of
`h12` and Monte Carlo correlations; here the correlation is computed by
the formula, so that the same input gives the same hazards.

The medians and `corr` or `h12` are given as numbers (one per group), or
as a list with one element per group, in which an element can be a list
with one number per subgroup cell, as the hazards of
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md).
A single number is used for all groups and cells. The hazards are
returned with the same structure: a single number when all arguments are
single numbers, and otherwise a list with one element per group (and
cell).

## References

Fleischer F, Gaschler-Markefski B, Bluhmki E (2009). A statistical model
for the dependence between progression-free survival and overall
survival. Statistics in Medicine 28:2669-2686.

Meller M, Beyersmann J, Rufibach K (2019). Joint modeling of
progression-free and overall survival and computation of correlation
measures. Statistics in Medicine 38:4270-4289.

## See also

[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md),
[`pwexp_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pwexp_fast.md),
[`mixexp_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/mixexp_fast.md)

## Examples

``` r
# Medians of PFS and OS of 4 and 12 months (control) and 6 and 16 months
x <- pfsos_fast(median.pfs = c(4, 6), median.os = c(12, 16))
x
#> Arguments of simdata_fast() from pfsos_fast(model = "fleischer")
#>   h01.hazard = list(0.1155, 0.0722)
#>   h02.hazard = list(0.05776, 0.04332)
#> 
#>  group median.pfs median.os    h01     h02     h12   corr prob.progression
#>      1          4        12 0.1155 0.05776 0.05776 0.3333           0.6667
#>      2          6        16 0.0722 0.04332 0.04332 0.3750           0.6250
d <- do.call(simdata_fast, c(list(nsim = 10, n = c(100, 100), a.time = c(0, 10),
                                  a.rate = 20, seed = 1), x))
# The same medians with a correlation of 0.5 between PFS and OS
pfsos_fast(c(4, 6), c(12, 16), model = "markov", corr = 0.5)
#> Arguments of simdata_fast() from pfsos_fast(model = "markov")
#>   h01.hazard = list(0.1555, 0.08815)
#>   h02.hazard = list(0.01783, 0.02738)
#>   h12.hazard = list(0.09952, 0.0648)
#> 
#>  group median.pfs median.os     h01     h02     h12 corr prob.progression
#>      1          4        12 0.15546 0.01783 0.09952  0.5           0.8971
#>      2          6        16 0.08815 0.02738 0.06480  0.5           0.7630
```
