# Plot the Graph of a Graphical Multiple Testing Procedure

Draws the graph of a
[`graph_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graph_fast.md)
object: each hypothesis as a circle with its name and its initial weight
(or, with `alpha`, its initial local level `alpha * w_i`), and each
transition with a positive weight `g_ij` as an arrow from `H_i` to `H_j`
with its weight, as in the figures of Bretz et al. (2009).

## Usage

``` r
# S3 method for class 'graph_fast'
plot(x, alpha = NULL, layout = NULL, radius = NULL, digits = 3, cex = 1, ...)
```

## Arguments

- x:

  An object of class `"graph_fast"`.

- alpha:

  `NULL` (default) to show the initial weights, or the one-sided
  familywise error rate to show the initial local levels.

- layout:

  `NULL` (default) for positions on a circle, or a numeric matrix (or
  data frame) with one row per hypothesis and two columns, the x and y
  coordinates; rows named by the hypotheses are taken by name, other
  rows in the order of the hypotheses.

- radius:

  Radius of the circles in the units of `layout`. Defaults to 0.22 times
  the smallest distance between two hypotheses (0.4 for one hypothesis).

- digits:

  Number of significant digits of the weights.

- cex:

  Size of the text.

- ...:

  Further arguments of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), such as
  `main` or `xlab`.

## Value

A list, invisibly, with the data frames `nodes` (one row per hypothesis:
`hypothesis`, the center `x` and `y`, `radius`, `weight` and `level`,
the initial local level or `NA`) and `edges` (one row per arrow: `from`,
`to`, `weight`, `curved`, the start `x0`, `y0` and the end `x1`, `y1` on
the circles, and the position `label.x`, `label.y` of the weight).

## Details

By default the hypotheses are placed on a circle, clockwise from the
upper left (two hypotheses side by side). Any other placement is given
by `layout`. When two hypotheses pass levels to each other, the two
arrows are bent apart; the other arrows are straight. The weight of an
arrow is written on it, moved along the arrow when it would overlap a
circle or another weight. The text in the circles is made smaller when
it does not fit. The plot uses base graphics, so that it can be combined
with [`par()`](https://rdrr.io/r/graphics/par.html),
[`layout()`](https://rdrr.io/r/graphics/layout.html) and the graphics
devices as usual.

## References

Bretz F, Maurer W, Brannath W, Posch M (2009). A graphical approach to
sequentially rejective multiple test procedures. Statistics in Medicine
28:586-604.

## See also

[`graph_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graph_fast.md),
[`plot.graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/plot.graphtest_fast.md)

## Examples

``` r
# PFS and OS with weights 0.8 and 0.2 and full recycling
g <- graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2))
plot(g)

plot(g, alpha = 0.025)


# Two experimental arms on PFS and OS, with PFS above OS
g4 <- graph_fast(c(0.5, 0.5, 0, 0),
                 rbind(c(0, 0, 1, 0), c(0, 0, 0, 1), c(0, 1, 0, 0),
                       c(1, 0, 0, 0)),
                 names = c("PFS_A", "PFS_B", "OS_A", "OS_B"))
xy <- rbind(PFS_A = c(0, 1), PFS_B = c(2, 1), OS_A = c(0, 0), OS_B = c(2, 0))
plot(g4, layout = xy)


# With the native pipe
graph_fast(c(H1 = 0.5, H2 = 0.5, H3 = 0),
           rbind(c(0, 0.5, 0.5), c(0.5, 0, 0.5), c(0, 1, 0))) |>
  plot()

```
