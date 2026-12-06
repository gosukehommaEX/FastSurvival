# Plot Group Sequential Bounds

Plots the efficacy bounds and, when there are any, the futility bounds
of
[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
or
[`simbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simbound_fast.md)
on the scale of the standardized statistic, of the nominal one-sided
p-value or of the hazard ratio.

## Usage

``` r
# S3 method for class 'gsbound_fast'
plot(x, scale = c("z", "p", "hr"), events = NULL, alloc = c(1, 1), ...)
```

## Arguments

- x:

  An object of class `"gsbound_fast"`.

- scale:

  `"z"` (default), `"p"` or `"hr"`.

- events:

  Optional numbers of events at the looks, used for the horizontal axis
  instead of the information fractions, and required for `scale = "hr"`
  unless `x` has the column `events`.

- alloc:

  Allocation ratio (control, treatment) for `scale = "hr"`.

- ...:

  Further arguments of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), such as
  `main` or `ylim`.

## Value

A data frame of the plotted values (`look`, `x`, `upper`, `lower`),
invisibly.

## Details

The bounds are on the scale on which a large statistic favors the
treatment. On the hazard ratio scale a bound `z` at a look with `d`
events is shown as `exp(-z / sqrt(p0 p1 d))`, where `p0` and `p1` are
the allocation proportions of the control and the treatment group (the
Schoenfeld approximation, as in `ms_test(fut_scale = "hr")` of
DesignComplexSurvival), so that the efficacy bound is the largest hazard
ratio that crosses it. When `x` has the columns `events`, `hr.upper` and
`hr.lower`
([`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
with `events`) and `events` is not given, its numbers of events are used
for the horizontal axis and its hazard ratios, with the allocation given
to
[`gsbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md),
for `scale = "hr"`. The futility bounds of the interim looks are marked
with triangles; in the output of `gsbound_fast(info = , final = FALSE)`
all the looks are interim looks.

## Examples

``` r
b <- gsbound_fast(c(0.5, 0.75, 1), futility = "beta", sf.fut = "HSD",
                  param.fut = -2, mean = c(0.8, 1.9, 2.8))
plot(b)

plot(b, scale = "hr", events = c(100, 150, 200))


# Hazard ratios computed by gsbound_fast() with the events
h <- gsbound_fast(c(0.5, 0.75, 1), futility = "fixed", fut.bound = c(1, 0.9),
                  fut.scale = "hr", events = c(100, 150, 200), alloc = c(1, 2))
plot(h, scale = "hr")

```
