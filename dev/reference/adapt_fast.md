# Fast Modification of Simulated Trials After an Interim Analysis

Generates again the simulated trials of
[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
with `adaptable = TRUE`, with changes after an interim analysis at a
calendar time of each simulated trial: the groups that continue
(dropping and adding groups), the sample size, the allocation ratios,
the accrual rate, the subgroup cells that are enrolled (enrichment), the
stop of the follow-up of the patients of some groups, and the
specifications of the patients enrolled after the interim analysis. The
patients enrolled by the cutoff keep their data, and the patients after
it are generated with the random numbers that they had in the original
data (common random numbers). All the simulated trials are changed in
one call, with values per simulated trial for the decisions of the
interim analysis.

## Usage

``` r
adapt_fast(
  data,
  cutoff,
  arms = NULL,
  n = NULL,
  alloc = NULL,
  a.rate = NULL,
  cells = NULL,
  stop.followup = FALSE,
  ...
)
```

## Arguments

- data:

  A data frame from
  [`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
  with `adaptable = TRUE` or from `adapt_fast()`; only its attribute
  `"generator"` is used.

- cutoff:

  Calendar time of the interim analysis of each simulated trial: a
  single value or one value per simulated trial (`NA` for a simulated
  trial that is not changed, such as one whose interim analysis is not
  reached), or a matrix with one column from
  [`cutoff_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md)
  (for a matrix with several looks, choose one, for example `cut[, 1]`).
  Can also be a function of the data that returns such a value (see
  Details).

- arms:

  Logical: the groups whose enrollment continues after the cutoff, a
  vector with one value per group (shared by the simulated trials) or a
  matrix with one row per simulated trial and one column per group.
  Columns after the groups of the data add groups. Defaults to the
  groups that continue in each simulated trial (all the groups at the
  first change). Can also be a function of the data and the cutoff (see
  Details).

- n:

  Sample size after the change: `NULL` (default) for the planned group
  sizes, a total (a single whole number or one per simulated trial), or
  a matrix of the group sizes with one row (shared) or one row per
  simulated trial and one column per group (the values of the groups
  that do not continue are not used). Required when groups are added.
  With `alloc.method = "simple"`, only a total. Can also be a function
  of the data and the cutoff (see Details).

- alloc:

  Allocation ratios of the groups, a vector with one value per group or
  a matrix with one row (or one row per simulated trial) and one column
  per group, used with a total `n` and with `alloc.method = "simple"`.
  Defaults to the ratios of the stage before in each simulated trial
  (the group sizes of the call of
  [`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
  at the first change); required when groups are added and the ratios
  are used. Can also be a function of the data and the cutoff (see
  Details).

- a.rate:

  Accrual rate after the cutoff (patients per unit time), a single value
  or one value per simulated trial; `NULL` (default) or `NA` for the
  accrual of the stage before. Can also be a function of the data and
  the cutoff (see Details).

- cells:

  Logical: the subgroup cells enrolled after the cutoff, a vector with
  one value per cell (in the order of the cells of `prevalence`, as in
  the per-cell lists of
  [`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md))
  or a matrix with one row per simulated trial and one column per cell.
  Defaults to the cells of the stage before in each simulated trial (all
  the cells at the first change). Requires subgroups. Can also be a
  function of the data and the cutoff (see Details).

- stop.followup:

  Logical: the groups whose patients enrolled by the cutoff are censored
  at it, `TRUE` or `FALSE` for all the groups (default `FALSE`), a
  vector with one value per group, or a matrix with one row per
  simulated trial and one column per group. For example,
  `stop.followup = !arms` stops the follow-up of the dropped groups. Can
  also be a function of the data and the cutoff (see Details).

- ...:

  Specifications of the patients enrolled after the cutoff, named as the
  arguments of
  [`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md):
  `e.hazard`, `e.median`, `e.time`, `e.dist`, `e.shape`, `e.scale`, and
  `d.*` for a single endpoint, and `h01.*`, `h02.*`, `h12.*`,
  `switch.prop`, `h12.switch.*`, `switch.clock`, `h1s.*`,
  `h12.switch.clock`, `switch.aft.factor`, `h0s.*`, `h01.switch.*`,
  `h02.switch.*`, `e1.censor.switch`, `gumbel.theta`, `d.*`, and `d1.*`
  for the illness-death model.

## Value

A data frame with the columns of
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
and the integer column `stage`, the stage in which each patient was
enrolled. The rows of a simulated trial are in the order of the groups
and, within a group, of enrollment, and their number is the sample size
of the simulated trial after the changes. The attribute `"generator"` is
that of `data` with the stage added to its element `stages`, a list with
one element per stage that holds the arguments of the stage as vectors
and matrices over the simulated trials and the specifications `args` of
the stage.

## Details

Each call adds a stage (1, 2, ...) to the data: the column `stage` gives
the stage in which each patient was enrolled (0 for the call of
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)),
and the attribute `"generator"` keeps the specifications of all the
stages, so that the output can be changed again by another call of
`adapt_fast()` with a later cutoff. The data are generated again in C++
from the seed and all the stages (the rows of `data` are not read), so
that a stage that changes nothing gives the data of `data` (with the
column `stage`).

In a simulated trial whose `cutoff` \\c\\ is not `NA`, the patients
enrolled at or before \\c\\ keep their data, except that with
`stop.followup` the patients of the groups given are censored at \\c\\
(the observed times, the event indicators, and the calendar times; the
latent times are kept). The patients after them are generated again with
the random numbers of their places in the order of enrollment:

- Accrual: with `a.rate`, the expected cumulative number enrolled
  increases at the rate `a.rate` from \\c\\; without it, the accrual
  goes on as before the cutoff, and with more patients than before, at
  the rate of its last interval. When all the patients were enrolled by
  \\c\\, the accrual starts again at \\c\\.

- Groups: with `alloc.method = "permuted"` in the call of
  [`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
  (the default), the group sizes after the change are, without `n`, the
  planned sizes for the groups that continue and the numbers enrolled by
  \\c\\ for the others; with a total `n`, the patients after \\c\\ are
  split over the groups that continue in the ratios `alloc` by the
  largest remainders; with a matrix `n`, the sizes of the groups that
  continue are given. The remaining patients of the groups are given to
  the patients after \\c\\ in the order of their keys, as in
  [`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md).
  With `alloc.method = "simple"`, the patients after \\c\\ are
  randomized in the ratios `alloc` of the groups that continue, and the
  total is `n`, or without `n` the number enrolled by \\c\\ plus the
  patients after \\c\\ times the share of the groups that continue.

- Subgroup cells: drawn from the prevalence within the cells allowed by
  `cells`, or, with `fixed.alloc = TRUE`, given in fixed numbers of the
  final size of each group over the allowed cells. The accrual rate is
  not changed by `cells`; give `a.rate` for a slower accrual of a
  narrower population.

- Event times and dropout: from the specifications of the stage, given
  in `...` in the form of
  [`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
  for all the groups of the stage, the added groups included. A
  specification given replaces its family (for example `e.median`
  replaces `e.hazard`, `e.median`, `e.time`, `e.dist`, `e.shape`, and
  `e.scale`, `d.median` replaces `d.hazard`, `d.median`, `d.time`,
  `d.dist`, `d.shape`, and `d.scale`, and `h01.median` replaces
  `h01.hazard`, `h01.median`, and `h01.time`), and the families not
  given are those of the stage before. A shared specification applies to
  the added groups too, and a list with one element per group of the
  stage before is given again when groups are added.

The cutoff of a simulated trial must be later than its cutoff of the
stage before. The accrual up to the cutoff, the seed, the model (a
single endpoint or the illness-death model), the subgroups and their
prevalence, `fixed.alloc`, `alloc.method`, and `switch.start` are those
of the call of
[`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md).
Whether there is a dropout (`d.*`) and a censoring of the first endpoint
only (`d1.*`) is also that of the call; a hazard of 0 gives no dropout
after the cutoff. Data generated with `e.fun` cannot be changed. When a
target of a group, a total, or a fixed subgroup count is below the
patients enrolled by the cutoff, the error names the simulated trial and
the stage. With `fixed.alloc = TRUE`, the fixed subgroup counts of a
group that continues are those of its final size, so that a smaller
final size of the group (for example from a smaller total) can give such
an error; a group that does not continue keeps the subgroups of its
patients enrolled by the cutoff.

The decisions of the interim analysis (which simulated trials drop which
group, the re-estimated sample sizes) are given as vectors and matrices
over the simulated trials, computed for example from the output of
[`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
at the cutoffs of
[`cutoff_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md).
Changes that depend on the interim data can inflate the type I error of
the conventional tests of the final analysis; such designs need tests
that take the changes into account, such as the closed combination tests
of
[`combtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md).

In a chain with the native pipe, such as
`simdata_fast(...) |> adapt_fast(...)`, the data have no name from which
to compute the cutoff and the decisions. `cutoff` can then be a function
of one argument, which is applied to `data`, and `arms`, `n`, `alloc`,
`a.rate`, `cells`, and `stop.followup` can be functions of two
arguments, which are applied to `data` and to the cutoff (the value
given in `cutoff`, or the value returned by its function) and return the
values described for these arguments. For example, with
`cutoff = function(x) cutoff_fast(x, event.looks = 60)`, the function
given in `arms` can compute the decisions from
`pairwise_fast(x, control = 1, cutoff.looks = cut)`, where `x` and `cut`
are its arguments.

## See also

[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md),
[`cutoff_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md),
[`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md),
[`combtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md)

## Examples

``` r
# Three groups (control first); the interim analysis is at 60 events.
d <- simdata_fast(nsim = 50, n = c(100, 100, 100), a.time = c(0, 12),
                  a.rate = 25, e.median = list(12, 16, 20), seed = 1,
                  adaptable = TRUE)
cut <- cutoff_fast(d, event.looks = 60)

# Drop group 2 and stop the follow-up of its patients; the other groups
# keep their planned sizes.
arms <- c(TRUE, FALSE, TRUE)
a1 <- adapt_fast(d, cutoff = cut, arms = arms, stop.followup = !arms)
table(a1$group[a1$sim == 1], a1$stage[a1$sim == 1])
#>    
#>      0  1
#>   1 91  9
#>   2 91  0
#>   3 91  9

# Keep the total of 300 by splitting the remaining patients over groups 1
# and 3, and enroll faster after the interim analysis
a2 <- adapt_fast(d, cutoff = cut, arms = arms, n = 300, a.rate = 40)
table(a2$group[a2$sim == 1])
#> 
#>   1   2   3 
#> 105  91 104 

# The patients enrolled by the cutoff keep their data.
old <- d[d$sim == 1 & d$accrual_time <= cut[1, 1], ]
new <- a2[a2$sim == 1 & a2$accrual_time <= cut[1, 1], ]
all.equal(old$surv_time, new$surv_time)
#> [1] TRUE

# Enrichment: from month 6 only subgroup 2 is enrolled, and a later change
# of the hazard of the treatment group in that subgroup
ds <- simdata_fast(nsim = 50, n = c(150, 150), a.time = c(0, 12),
                   a.rate = 25, e.median = list(12, list(14, 20)),
                   prevalence = c(0.5, 0.5), seed = 2, adaptable = TRUE)
e1 <- adapt_fast(ds, cutoff = 6, cells = c(FALSE, TRUE))
e2 <- adapt_fast(e1, cutoff = 9, e.median = list(12, list(14, 24)))
table(e2$subgroup, e2$stage)
#>    
#>        0    1    2
#>   1 3711    0    0
#>   2 3789 3750 3750

# In a chain with the native pipe: the cutoff is a function of the data,
# and the decision a function of the data and the cutoff (here the
# experimental group with the larger log-rank statistic is dropped)
drop_worse <- function(x, cut) {
  r1 <- pairwise_fast(x, control = 1, cutoff.looks = cut)
  z2 <- r1$logrank.z[r1$arm == 2]
  z3 <- r1$logrank.z[r1$arm == 3]
  cbind(TRUE, z2 <= z3, z3 < z2)
}
a3 <- d |>
  adapt_fast(cutoff = function(x) cutoff_fast(x, event.looks = 60),
             arms = drop_worse)
table(a3$group[a3$sim == 1], a3$stage[a3$sim == 1])
#>    
#>      0  1
#>   1 91  9
#>   2 91  0
#>   3 91  9
```
