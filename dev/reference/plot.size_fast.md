# Plot the Power of the Candidate Designs of a Design Solved by Simulation

Plots the simulated power of the candidate designs that
[`size_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/size_fast.md)
evaluated against the unknown of the design, with intervals from the
Monte Carlo error, the target power, the solution and its interval.

## Usage

``` r
# S3 method for class 'size_fast'
plot(x, ...)
```

## Arguments

- x:

  An object of class `"size_fast"`.

- ...:

  Further arguments of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), such as
  `main`, `xlim` or `ylim`.

## Value

A data frame of the plotted candidates (`value`, `power`, `se` and the
ends `lower` and `upper` of their intervals), invisibly.

## Details

Each candidate of `x$curve` is drawn with the interval of its power plus
or minus `qnorm((1 + x$conf.level) / 2)` standard errors. The search of
[`size_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/size_fast.md)
also evaluates candidates far from the solution, so that by default only
the candidates between half and one and a half times the solution are
shown (all of them when fewer than three are there); `xlim` sets another
range. With `solve.for = "followup"` the horizontal axis is the
follow-up after the end of accrual of the candidates (column `followup`
of `x$curve`).

## Examples

``` r
gen <- list(nsim = 200, n = c(150, 150), a.time = c(0, 15), a.rate = 20,
            e.median = list(12, 12 / 0.65), seed = 1)
res <- size_fast(gen, looks = list(fraction = c(0.5, 1)), power = 0.8)
plot(res)

```
