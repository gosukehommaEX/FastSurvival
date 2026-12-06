# Plot the States and Transitions of the Data Generation

Draws, for each group of a
[`statediagram_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/statediagram_fast.md)
object, the states as boxes and the transitions as arrows labeled with
their values (a median or a hazard, a probability, an acceleration
factor, the parameter of a Gumbel copula, the number of intervals of a
piecewise hazard, or `"by subgroup"`), with the notes (dropout,
censoring of the first endpoint only, start of switching, clocks) under
the diagram.

## Usage

``` r
# S3 method for class 'statediagram_fast'
plot(x, group = NULL, labels = NULL, cex = 1, ...)
```

## Arguments

- x:

  An object of class `"statediagram_fast"`.

- group:

  The groups to draw (default all).

- labels:

  Optional named character vector of names of the states, for example
  `c("0" = "Progression-free", "1" = "Progressed", "2" = "Death")`,
  replacing the default names.

- cex:

  Size of the text.

- ...:

  Further arguments of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), such as
  `main`.

## Value

A list, invisibly, with the data frames `boxes` (one row per group drawn
and state: `group`, `state`, `name`, the center `x` and `y`, `width`,
`height` and `reached`) and `arrows` (one row per group drawn and
transition: `group`, `from`, `to`, `label`, the start `x0`, `y0` and the
end `x1`, `y1` on the boxes, and the position `label.x`, `label.y` of
the label).

## Details

Each group is drawn on its own plot (use `par(mfrow = )` to put them
side by side). The states of a single endpoint are drawn side by side,
and those of the illness-death model as a triangle (0 upper left, 1
upper right, 2 below). With switching, the states without a switch
(0, 1) are at the top, the switched states (0s, 1s) at the bottom and
the terminal state 2 in the middle, so that no arrows cross. The
positions are the same in every group; a state that cannot be reached in
a group (for example the switched states of a group without switching)
is drawn with a dashed gray border and without arrows.

## See also

[`statediagram_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/statediagram_fast.md)

## Examples

``` r
sd <- statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
                             h02.median = 24, switch.prop = list(0.3, 0),
                             h12.switch.median = 30))
op <- par(mfrow = c(1, 2))
plot(sd)

par(op)
```
