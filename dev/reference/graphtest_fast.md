# Graphical Multiple Testing in Simulated Group Sequential Trials

Applies a Bonferroni-based graphical multiple testing procedure (Bretz
et al. 2009) with group sequential tests of the hypotheses (Maurer and
Bretz 2013) to every simulated trial, and estimates the probabilities of
rejecting each hypothesis, at least one and all of them. The hypotheses
can be the comparisons of several endpoints, of several experimental
arms with a common control
([`pairwise_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md)),
or of several populations, each analyzed with its own statistic and its
own analyses. With the statistics of one observed trial, the same
function gives the decisions of the procedure for that trial.

## Usage

``` r
graphtest_fast(
  data,
  graph,
  alpha = 0.025,
  col = "logrank.z",
  scale = "z",
  direction = "lower",
  sf.eff = "OF",
  param.eff = NULL,
  info.frac = NULL,
  look.back = FALSE,
  futility = NULL,
  info.type = c("planned", "observed"),
  info.max = NULL,
  info.col = "n.event"
)
```

## Arguments

- data:

  A named list with one element per hypothesis of `graph`: the analysis
  output of that hypothesis, from
  [`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
  or one arm of
  [`pairwise_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md)
  (one population), with the columns `sim`, `look`, `cutoff` (calendar
  time of the look; without this column the looks with the same number
  are taken as one analysis) and the statistic. All elements must hold
  the same simulated trials. A statistic that is `NA`, or a look of a
  trial without a row, is not tested (it never crosses a bound); this
  leaves out, for example, the looks after a treatment group was
  dropped. The output of
  [`pairwise_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md)
  with two or more arms gives one hypothesis per arm, named by the arm
  (`"2"`, `"3"`); in a named list, an element with two or more arms
  gives hypotheses named `"<name>.<arm>"`. For the output of
  [`combtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md)
  without bounds, `col`, `direction` and `info.frac` default to
  `"comb.z"`, `"upper"` and its attribute `info.frac`; its combined
  statistic is `NA` at the looks whose stage-wise statistic could not be
  computed, so that these looks are not tested either.

- graph:

  An object of class `"graph_fast"`.

- alpha:

  One-sided familywise error rate.

- col:

  Name of the column of the statistic, one value or one per hypothesis.
  Defaults to `"logrank.z"`, or to `"comb.z"` for the output of
  [`combtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md)
  (see `data`).

- scale:

  `"z"` for a statistic or `"p"` for a one-sided p-value in the
  direction of benefit, one value or one per hypothesis.

- direction:

  For `scale = "z"`: `"lower"` (default; the treatment is better when
  the statistic is small, as for `logrank.z`) or `"upper"`, one value or
  one per hypothesis; `"upper"` by default for the output of
  [`combtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md).

- sf.eff, param.eff:

  Alpha spending function and its parameter for each hypothesis (see
  [`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)):
  `sf.eff` has one value or one per hypothesis, and `param.eff` is
  `NULL`, one number for all hypotheses, or a list with one element per
  hypothesis.

- info.frac:

  Information fractions of the looks of each hypothesis (strictly
  increasing and ending at 1): `NULL`, a numeric vector for all
  hypotheses, or a list with one element per hypothesis. The default for
  a hypothesis is its column `look.value` divided by its value at the
  last look (event-driven looks; for looks at calendar times it must be
  given), or for the output of
  [`combtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md)
  its attribute `info.frac`.

- look.back:

  Whether a hypothesis that receives a level is also tested with its
  statistics at its earlier looks.

- futility:

  `NULL`, or a list with the elements `hypothesis` (a name of `graph`)
  and `bound` (futility bounds at its interim looks; `NA` for none at a
  look), and optionally `scale` (`"z"`, the default, for bounds on the
  scale on which a large value favors the treatment, or `"hr"` for
  hazard ratios; see Details) and `alloc` (allocation ratio of the
  control and the treatment group for `scale = "hr"`; default `c(1, 1)`)
  and `binding` (`FALSE`, the default, or `TRUE` for binding futility
  bounds; see Details).

- info.type:

  `"planned"` (default) for the bounds at the information fractions
  `info.frac`, the same in every trial, or `"observed"` for the bounds
  at the information observed in each trial (see Details; `info.frac` is
  then not given).

- info.max:

  With `info.type = "observed"`: the maximum (planned) information of
  each hypothesis, `NULL`, one number or one number per hypothesis. The
  default for a hypothesis whose looks are at its own numbers of events
  (its column `n.event` equals its column `look.value`) is the number of
  events of its last look; otherwise it must be given.

- info.col:

  With `info.type = "observed"`: the column of the observed information.

## Value

An object of class `"graphtest_fast"`: a list with

- `decisions`:

  A data frame with one row per simulated trial and hypothesis: `sim`,
  `hypothesis`, `rejected`, `look` (the look whose statistic crossed the
  bound), `cutoff` (the calendar time of the analysis at which the
  hypothesis was rejected), `level` (its local level then) and `bound`
  (the bound that was crossed, on the benefit-positive Z scale); `NA`
  for a hypothesis that was not rejected.

- `trials`:

  A data frame with one row per simulated trial: `sim`, `n.rejected`,
  `stop.futility` and `stop.cutoff` (the calendar time of the futility
  stop).

- `summary`:

  A data frame with the probability of rejecting each hypothesis, at
  least one (`"any"`) and all (`"all"`), and of stopping for futility,
  with their Monte Carlo standard errors.

- `bounds`:

  The bounds that were computed: one row per hypothesis, level and look;
  `NULL` with `info.type = "observed"`, for which the bounds depend on
  the trial (the bound that was crossed is in `decisions`), and `levels`
  (the hypotheses, the levels and `info.max`) and `info.type` follow.

- `nsim`, `alpha`, `look.back`, `graph`:

  The number of simulated trials and the settings.

## Details

Each hypothesis `H_i` is tested at its looks with group sequential
efficacy bounds obtained by alpha spending at its current local level
`alpha w_i(J)`, where `J` is the set of hypotheses not yet rejected and
`w(J)` are the weights of the graph after the removal of the rejected
hypotheses
([`graph_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graph_fast.md)).
The bounds at a level are computed over the whole planned schedule of
the hypothesis (`info.frac`) with the spending function of the
hypothesis, as in
[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md);
with `sf.eff = "HP"`, the proportions of the level spent at the looks
are those of the initial level, at every level. The bounds of each level
are computed once and used for all simulated trials.

In each trial the analyses are taken in the order of their calendar
times (the column `cutoff` of the analysis output; looks with the same
calendar time form one analysis, and a look that was not reached comes
last). At each analysis the hypotheses not yet rejected that have a look
at the analysis are compared with their bounds at their current levels.
When a hypothesis is rejected, its level is passed on along the graph,
and the remaining hypotheses are tested again at the same analysis with
their new levels. A hypothesis whose level is 0 is not tested until it
receives a level. With `look.back = FALSE` (the default, as in the
graphMTP application and in DesignComplexSurvival) a hypothesis is
compared only with its statistic at its current look. With
`look.back = TRUE` the statistics of its earlier looks are also compared
with the bounds of the new level at those looks, which can reject more
(Maurer and Bretz 2013, Section 3.3; the `look_back` option of the
graphicalMCP package).

The procedure controls the familywise error rate when, within each
hypothesis, the statistics at the looks are jointly normal with the
correlation `sqrt(t_j / t_k)` of `info.frac`, and the bounds are nested
in the level: a larger level gives bounds that are not larger at every
look (Maurer and Bretz 2013, Section 3.1; Le, Yi and He 2026, equation
5). The function checks the nesting for the levels that were used and
stops with an error otherwise. The spending functions of
[`gsspend_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsspend_fast.md)
other than `"OF"` are proportional to the level and have this property;
`"OF"` has it for levels up to about 0.3173. No assumption is made about
the dependence between the hypotheses. For statistics whose looks are
not jointly normal with this correlation (for example the max-combo
test), the type I error of each hypothesis should be checked by
simulation under the null hypothesis.

The futility rule (`futility`) stops the trial at an interim look of the
given hypothesis at which it has not been rejected and its statistic is
below the futility bound, after the tests of that analysis; the
rejections made before stay. By default the futility bounds are
non-binding for the efficacy bounds, as in DesignComplexSurvival. With
`futility$binding = TRUE` they are binding: the efficacy bounds of the
hypothesis with the futility rule are computed at every level with its
futility bounds as binding bounds, as
[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
with `futility = "fixed"` and `binding = TRUE` does (the rule of
`ms_test(binding = TRUE)` of DesignComplexSurvival, which computes the
bounds of the level after recycling in this way). These bounds are
lower, the trial must then stop at the futility bounds, and the bounds
of the other hypotheses do not change. The futility bounds can leave no
trial at a level to continue past an interim look (a futility bound not
below the efficacy bound of the level there) or leave a probability
under the null hypothesis of continuing to a look that is not larger
than the alpha to spend there, cases in which
[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
stops with an error. The efficacy bounds of the level are then `-Inf`
from the next look, or from that look, on: a trial that reaches such a
look with this level is rejected, which spends at most the alpha of the
level, and it reaches the look with this level only when its statistics
at the earlier looks stayed above the futility bounds while the
hypothesis had smaller levels, so that the group sequential test at this
level has rejected by then. Binding futility bounds are given on the Z
scale and need `info.type = "planned"`. Futility bounds given as hazard
ratios (`scale = "hr"`) are converted in each trial at each look with
the observed number of events `d` of the hypothesis there (its column
`n.event`), `z = -log(hr) sqrt(p0 p1 d)`, where `p0` and `p1` are the
allocation proportions of `alloc`, since the rule is applied to the data
of the trial; at a look driven by the events of the hypothesis this is
the conversion of `ms_test(fut_scale = "hr")` of DesignComplexSurvival
with the planned number of events.

With `info.type = "observed"` the bounds of each trial are computed at
the information observed in that trial (the column `info.col` of each
hypothesis, by default its number of events `n.event`) as in
`gsbound_fast(info = , info.max = )`: at an interim look the spending
function is evaluated at `min(info / info.max, 1)`, and at the last look
of the hypothesis the rest of its level is spent (Jennison and Turnbull
2025, Section 8.2.2). The correlations of the looks are
`sqrt(info_j / info_k)` of the trial. A look whose information equals
that of the previous look has the correlation 1 with it, and its bound
is computed accordingly; a look without information spends nothing. The
bounds are computed by the recursive numerical integration of Armitage,
McPherson and Rowe (1969) with the grid and Simpson's rule of gsDesign
(Jennison and Turnbull 2025, Section 31.2; its parameter `r` = 18, as in
[`condpower_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/condpower_fast.md),
with a finer grid at a look before or after an increase of the
information of less than 10 per cent), in which the densities of the
statistics of the first three looks are computed in closed form (with
bivariate normal probabilities), once for each hypothesis, level and
sequence of information. `look.back` uses the same bounds.
`sf.eff = "HP"` is not available, since the proportions of
Haybittle-Peto type are fixed by the planned information.

The arguments `sf.eff`, `param.eff` and `info.frac` are `sf_eff` and
`param_eff` of `ms_test()` and `info_frac` of `gs_bounds()` of
DesignComplexSurvival.

## References

Bretz F, Maurer W, Brannath W, Posch M (2009). A graphical approach to
sequentially rejective multiple test procedures. Statistics in Medicine
28:586-604.

Maurer W, Bretz F (2013). Multiple testing in group sequential trials
using graphical approaches. Statistics in Biopharmaceutical Research
5:311-320.

Le V, Yi M, He P (2026). graphMTP: an R Shiny interface for graphical
multiple testing and interim monitoring. arXiv:2611.27052.

Armitage P, McPherson CK, Rowe BC (1969). Repeated significance tests on
accumulating data. Journal of the Royal Statistical Society, Series A
132:235-244.

Jennison C, Turnbull BW (2025). Group Sequential and Adaptive Methods
for Clinical Trials, second edition. Chapman and Hall/CRC, Boca Raton.

## See also

[`graph_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graph_fast.md),
[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md),
[`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md),
[`pairwise_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md)

## Examples

``` r
# PFS and OS of an illness-death model, both analyzed at the calendar
# times of the 150th and the 250th PFS event
d <- simdata_fast(nsim = 200, n = c(200, 200), a.time = c(0, 12),
                  a.rate = 400 / 12, h01.median = list(6, 9),
                  h02.median = list(24, 30), seed = 1)
cut <- cutoff_fast(d, event.looks = c(150, 250), tte.col = "e1_tte",
                   event.col = "e1_event")
pfs <- analysis_fast(d, control = 1, cutoff.looks = cut,
                     tte.col = "e1_tte", event.col = "e1_event")
os <- analysis_fast(d, control = 1, cutoff.looks = cut,
                    tte.col = "e2_tte", event.col = "e2_event")
g <- graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2))
# OS is tested at the same calendar times with planned information
# fractions
res <- graphtest_fast(list(PFS = pfs, OS = os), g,
                      info.frac = list(c(0.6, 1), c(0.5, 1)))
res
#> Graphical procedure applied to 200 simulated trials (alpha 0.025, current looks only)
#>  quantity probability      se
#>       PFS       0.830 0.02656
#>        OS       0.145 0.02490
#>       any       0.845 0.02559
#>       all       0.130 0.02378
#>  futility       0.000 0.00000
#> Bounds computed at 4 levels
# The bounds of OS at its observed numbers of events in each trial, with
# 180 OS events planned at the final analysis
graphtest_fast(list(PFS = pfs, OS = os), g, info.type = "observed",
               info.max = c(250, 180))
#> Graphical procedure applied to 200 simulated trials (alpha 0.025, current looks only)
#>  quantity probability      se
#>       PFS       0.830 0.02656
#>        OS       0.145 0.02490
#>       any       0.845 0.02559
#>       all       0.130 0.02378
#>  futility       0.000 0.00000
#> Bounds at the observed information of each trial, at 4 levels
```
