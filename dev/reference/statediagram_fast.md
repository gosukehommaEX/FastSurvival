# States and Transitions of the Data Generation

Describes the model by which
[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
generates the event times of each group: the states (before and after
the event of a single endpoint, or the states of the illness-death model
with its switching rules), the transitions between them that can occur,
and the arguments and values that give each transition. The result has a
[`print()`](https://rdrr.io/r/base/print.html) method (the tables) and a
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method (one
diagram per group). Nothing is simulated, and the analyses and the tests
are not included.

## Usage

``` r
statediagram_fast(x, stage = 0, scenario = 1)
```

## Arguments

- x:

  A named list of arguments of
  [`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
  (with `n`), the output of
  [`gen_scenario_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gen_scenario_fast.md),
  or data of
  [`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
  with `adaptable = TRUE` or of
  [`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md).

- stage:

  For data of
  [`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md):
  0 (default) for the specification of the call of
  [`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md),
  or `k` for that of the `k`-th call of
  [`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md).

- scenario:

  For the output of
  [`gen_scenario_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gen_scenario_fast.md):
  the number or the label of the scenario.

## Value

An object of class `"statediagram_fast"`: a list with

- `model`:

  `"single"` or `"illness-death"`.

- `groups`, `cells`, `stage`:

  The numbers of groups and of subgroup cells, and the stage.

- `states`:

  A data frame with the columns `state` and `name`.

- `transitions`:

  A data frame with one row per group, subgroup cell, transition,
  parameter and piece: `group`, `cell`, `from`, `to`, `argument` (the
  argument that gives the value, for example `"h02.median"` for the
  transition from 1 to 2 without `h12.*`), `given` (`"median"`,
  `"hazard"`, `"probability"`, `"factor"`, `"shape"`, `"scale"`,
  `"theta"` or `"function"`), `value`, `start` and `end` (the piece, on
  its clock; `NA` for values that are not hazards), `clock`
  (`"randomization"`, `"intermediate event"` or `"switch"`) and `label`
  (the text of the arrow in the group: the value, `"piecewise"` with the
  number of intervals, or `"by subgroup"` when the subgroup cells
  differ).

- `notes`:

  A data frame with the columns `group` and `note`.

## Details

The states of the illness-death model are 0 (no event, for example alive
without progression), 1 (after the intermediate event, without a switch;
for example progressed), 2 (the terminal event, for example death), and,
when switching is specified, 0s (switched before the intermediate event;
when `h0s.*` is given) and 1s (switched, after the intermediate event;
when `switch.prop`, `h1s.*` or `h0s.*` is given). A single endpoint has
the states 0 (before the event) and 1 (after it). The transitions and
the arguments that give them are, in the order of the generation (the
section on switching rules of
[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)):

|  |  |  |
|----|----|----|
| Transition | Arguments | Clock of the pieces |
| 0 to 1 | `h01.*` | time since randomization |
| 0 to 2 | `h02.*` | time since randomization |
| 1 to 2 | `h12.*` (default `h02.*`) | `switch.clock` |
| 1 to 2 (Gumbel copula) | `gumbel.theta` | none |
| 1 to 1s | `switch.prop` (at the intermediate event) and `h1s.*` (after it) | `switch.clock` |
| 1s to 2 | `h12.switch.*` or `switch.aft.factor` | `h12.switch.clock` (`switch.clock` after state 0s) |
| 0 to 0s | `h0s.*` | time since randomization |
| 0s to 1s | `h01.switch.*` (default `h01.*`) | time since randomization |
| 0s to 2 | `h02.switch.*` (default `h02.*`) | time since randomization |
| 0 to 1 (single endpoint) | `e.*`, `e.dist`, `e.shape`, `e.scale` or `e.fun` | time since randomization |

A transition whose hazard is 0 in every piece is left out, and the
switching rules are included only in the groups and subgroup cells in
which a switch can occur. The values are shown as they were given (a
median or a hazard); a piecewise exponential hazard has one row per
piece. The dropout (`d.*`, which censors all the endpoints; with
`d.dist`, its distribution, shape, and scale), the censoring of the
first endpoint only (`d1.*`), `e1.censor.switch`, `switch.start`, and
the clocks of piecewise hazards after the intermediate event are given
as notes. With the Gumbel copula of the latent times (`gumbel.theta`),
the arrow from state 1 to state 2 shows `gumbel.theta`, and a note tells
that `h01.*` and `h02.*` are the marginal hazards of the latent times.

The input can be the arguments of
[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
(only the arguments of the model are read; the accrual is not needed), a
scenario of
[`gen_scenario_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gen_scenario_fast.md),
or data of
[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
with `adaptable = TRUE` or of
[`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md),
whose attribute `"generator"` holds the arguments of the call and of
each stage of
[`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md)
(with the groups added in that stage). The numbers of groups and of
subgroup cells, and the checks of the arguments, are those of
[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md).

## See also

[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md),
[`plot.statediagram_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/plot.statediagram_fast.md),
[`print.statediagram_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.statediagram_fast.md)

## Examples

``` r
# PFS and OS of an illness-death model in two groups
sd <- statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
                             h02.median = list(20, 24)))
sd
#> States and transitions of the illness-death model (2 groups)
#> States:
#>  state               name
#>      0         Event-free
#>      1 Intermediate event
#>      2     Terminal event
#> Group 1:
#>  from to   argument value start end              clock
#>     0  1 h01.median     6     0 Inf      randomization
#>     0  2 h02.median    20     0 Inf      randomization
#>     1  2 h02.median    20     0 Inf intermediate event
#> Group 2:
#>  from to   argument value start end              clock
#>     0  1 h01.median     9     0 Inf      randomization
#>     0  2 h02.median    24     0 Inf      randomization
#>     1  2 h02.median    24     0 Inf intermediate event
plot(sd, group = 1, labels = c("0" = "Progression-free",
                               "1" = "Progressed", "2" = "Death"))


# Switching of the control group at and after progression, with dropout
sw <- statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
                             h02.median = 24, switch.prop = list(0.3, 0),
                             h1s.hazard = list(0.1, 0),
                             h12.switch.median = 30, d.median = 60))
sw$transitions[sw$transitions$group == 1, ]
#>   group cell from to          argument       given value start end
#> 1     1    1    0  1        h01.median      median   6.0     0 Inf
#> 2     1    1    0  2        h02.median      median  24.0     0 Inf
#> 3     1    1    1  2        h02.median      median  24.0     0 Inf
#> 4     1    1    1 1s       switch.prop probability   0.3    NA  NA
#> 5     1    1    1 1s        h1s.hazard      hazard   0.1     0 Inf
#> 6     1    1   1s  2 h12.switch.median      median  30.0     0 Inf
#>                clock               label
#> 1      randomization            median 6
#> 2      randomization           median 24
#> 3 intermediate event           median 24
#> 4               <NA> p = 0.3\nhazard 0.1
#> 5 intermediate event p = 0.3\nhazard 0.1
#> 6             switch           median 30
plot(sw, group = 1)


# From the data of simdata_fast() with adaptable = TRUE, with the native
# pipe
simdata_fast(nsim = 10, n = c(100, 100), a.time = c(0, 12),
             a.rate = 200 / 12, e.median = list(12, 18), adaptable = TRUE,
             seed = 1) |>
  statediagram_fast()
#> States and transitions of the single endpoint (2 groups)
#> States:
#>  state       name
#>      0 Event-free
#>      1      Event
#> Group 1:
#>  from to argument value start end         clock
#>     0  1 e.median    12     0 Inf randomization
#> Group 2:
#>  from to argument value start end         clock
#>     0  1 e.median    18     0 Inf randomization
```
