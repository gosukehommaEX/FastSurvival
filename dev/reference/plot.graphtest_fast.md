# Plot the Results of a Graphical Multiple Testing Procedure

Draws the graph of the procedure applied by
[`graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md)
as
[`plot.graph_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/plot.graph_fast.md)
does with `alpha`, and writes under the initial local level of each
hypothesis its estimated probability of rejection (in blue).

## Usage

``` r
# S3 method for class 'graphtest_fast'
plot(x, layout = NULL, radius = NULL, digits = 3, cex = 1, ...)
```

## Arguments

- x:

  An object of class `"graphtest_fast"`.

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

A list, invisibly, with the data frames `nodes` and `edges` of
[`plot.graph_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/plot.graph_fast.md);
`nodes` has the column `probability`.

## Details

The probabilities are those of the element `summary` of `x`. The
probabilities of rejecting at least one and all of the hypotheses, and
the Monte Carlo standard errors, are printed by
[`print.graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.graphtest_fast.md).

## See also

[`graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md),
[`plot.graph_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/plot.graph_fast.md)

## Examples

``` r
z <- data.frame(sim = 1:4, look = 1, cutoff = 1,
                logrank.z = c(-2.5, -1.0, -2.3, 0.5))
g <- graph_fast(c(H1 = 0.5, H2 = 0.5), matrix(c(0, 1, 1, 0), 2))
res <- graphtest_fast(list(H1 = z, H2 = z), g, info.frac = 1)
plot(res)

```
