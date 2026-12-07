# Fast Simulation of Two-Group Time-to-Event Trial Data

Simulates time-to-event trial data for one or two groups across many
simulated trials, with piecewise accrual, piecewise-exponential survival
and dropout, and optional subgroups defined by a prevalence
specification. The entire generation pipeline (accrual, survival,
dropout, derived columns, and two-group interleaving) runs in a single
C++ kernel that materializes the output data frame once, avoiding
intermediate R-level vector operations and copies. The random-number
stream is consumed in the same order as a per-group reference
implementation, so results are reproducible from `seed`.

## Usage

``` r
simdata_fast(
  nsim = 1000,
  n,
  alloc = c(1, 1),
  a.time,
  a.rate = NULL,
  a.prop = NULL,
  e.hazard = NULL,
  e.median = NULL,
  e.time = NULL,
  d.hazard = NULL,
  d.median = NULL,
  d.time = NULL,
  seed = NULL,
  prevalence = NULL,
  fixed.alloc = FALSE,
  h01.hazard = NULL,
  h01.median = NULL,
  h01.time = NULL,
  h02.hazard = NULL,
  h02.median = NULL,
  h02.time = NULL,
  h12.hazard = NULL,
  h12.median = NULL,
  h12.time = NULL,
  switch.prop = NULL,
  h12.switch.hazard = NULL,
  h12.switch.median = NULL,
  h12.switch.time = NULL,
  switch.clock = "reset",
  stream = NULL,
  h1s.hazard = NULL,
  h1s.median = NULL,
  h1s.time = NULL,
  h12.switch.clock = "switch",
  switch.aft.factor = NULL,
  h0s.hazard = NULL,
  h0s.median = NULL,
  h0s.time = NULL,
  h01.switch.hazard = NULL,
  h01.switch.median = NULL,
  h01.switch.time = NULL,
  h02.switch.hazard = NULL,
  h02.switch.median = NULL,
  h02.switch.time = NULL,
  e1.censor.switch = FALSE,
  d1.hazard = NULL,
  d1.median = NULL,
  d1.time = NULL,
  switch.start = 0,
  e.dist = "exponential",
  e.shape = NULL,
  e.scale = NULL,
  e.fun = NULL,
  adaptable = FALSE,
  alloc.method = "permuted",
  d.dist = "exponential",
  d.shape = NULL,
  d.scale = NULL,
  gumbel.theta = NULL
)
```

## Arguments

- nsim:

  Number of simulated trials.

- n:

  Either a single total sample size (split by `alloc`), a length-two
  vector of per-group sample sizes, or, for a multi-arm trial, a vector
  of length greater than two giving the per-arm sample sizes (which
  requires a per-arm `e.hazard` or `e.median` list, or, with subgroups
  or the illness-death model, uses the generation in one enrollment
  stream). When `n` is a per-arm vector, `alloc` is ignored.

- alloc:

  A length-two allocation ratio (control, treatment), used when `n` is
  scalar. Supplying it explicitly requests a two-group simulation (see
  Details). The total is split in proportion to `alloc` and any rounding
  remainder goes to the group with the larger fractional share, so the
  two group sizes always add up to `n`.

- a.time:

  A numeric vector of accrual-interval breakpoints.

- a.rate:

  Absolute accrual rates (subjects per unit time), interpreted in one of
  two ways. With length `length(a.time) - 1` the accrual period is fully
  specified and the rates must accrue exactly `sum(n)` subjects (an
  inconsistent total is an error). With length `length(a.time)` the
  final rate applies to an open last interval whose end time is computed
  so the total is `sum(n)`. Supply exactly one of `a.rate` and `a.prop`.

- a.prop:

  Accrual proportions, one per accrual interval (length
  `length(a.time) - 1`), giving the fraction of subjects enrolled in
  each interval. Values are normalized to sum to one and distribute the
  fixed total `sum(n)`. Unlike `a.rate` this carries no rate, so the
  accrual period must be fully specified by `a.time`. Supply exactly one
  of `a.rate` and `a.prop`.

- e.hazard:

  Survival hazard(s). A scalar or vector (piecewise, with `e.time`)
  shared by all groups and cells, a two-element list for two groups, or,
  with subgroups, a per-cell list (for one group, or as an element of
  the two-element list). See Details for how the number of groups is
  determined.

- e.median:

  Survival median(s); an alternative to `e.hazard`.

- e.time:

  Survival breakpoints for piecewise hazards (last element `Inf`).

- d.hazard:

  Dropout hazard(s), same structure as `e.hazard`. See also `d.dist`.

- d.median:

  Dropout median(s); an alternative to `d.hazard`.

- d.time:

  Dropout breakpoints for piecewise hazards.

- seed:

  Optional integer seed for the `dqrng` generator. If `NULL` (default),
  the data are drawn from the current state of that generator, which
  [`set.seed()`](https://rdrr.io/r/base/Random.html) does not control:
  the state is initialized from R's random-number generator when `dqrng`
  is loaded, so repeated calls give different data, and processes forked
  from one R session (for example by
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html))
  start from the same state. Supply `seed` (and `stream` for parallel
  batches) for reproducible data.

- prevalence:

  Optional subgroup prevalence specification (numeric vector, list of
  vectors, array, or a named `control`/`treatment` list for
  group-specific prevalence), for the single-endpoint and the
  illness-death models.

- fixed.alloc:

  Logical; when `TRUE` subgroup sizes are deterministic rather than
  drawn. In a group of `n` subjects, each cell with probability `p`
  receives `floor(n * p)` subjects, and the remaining subjects are added
  one at a time to the cells in order, starting from the first cell.

- h01.hazard:

  Transition hazard(s) for the non-terminal (intermediate) event (state
  0 to state 1) in the illness-death model. A scalar or vector for one
  group, or a two-element list for two groups. Supplying any of `h01.*`
  or `h02.*` activates the illness-death model with two correlated
  endpoints, and is mutually exclusive with `e.hazard` / `e.median`.

- h01.median:

  Median(s) for the intermediate event; an alternative to `h01.hazard`.

- h01.time:

  Breakpoints for a piecewise `h01.hazard` (last element `Inf`).

- h02.hazard:

  Transition hazard(s) for the terminal event without a prior
  intermediate event (state 0 to state 2). Same group and piecewise
  conventions as `h01.hazard`.

- h02.median:

  Median(s) for the direct terminal event; an alternative to
  `h02.hazard`.

- h02.time:

  Breakpoints for a piecewise `h02.hazard`.

- h12.hazard:

  Transition hazard(s) for the terminal event after an intermediate
  event (state 1 to state 2) for subjects who do not switch. Defaults to
  `h02.hazard`, which gives the maximal-independence model of Fleischer,
  Gaschler-Markefski, and Bluhmki (2009): with constant hazards and no
  switching, the time to the intermediate event and the time to the
  terminal event are independent exponential variables, and their
  Theorem 1 gives the correlation of the two endpoints (PFS and OS) as
  the ratio of their medians. A different constant `h12.hazard` gives
  their more general model. With a piecewise `h02.hazard` the
  clock-reset `h12` restarts the piecewise profile at the intermediate
  event.

- h12.median:

  Median(s) for the post-event terminal event; an alternative to
  `h12.hazard`.

- h12.time:

  Breakpoints for a piecewise `h12.hazard`, measured on the clock of
  `switch.clock` (by default from the intermediate event).

- switch.prop:

  Probability that a subject whose intermediate event is observed (on or
  before dropout) switches treatment at that event, a scalar or a
  two-element list (control, treatment). Defaults to zero (no
  switching); the treatment group is typically left at zero.

- h12.switch.hazard:

  Transition hazard(s) to the terminal event for subjects who switch.
  Required when a switch is possible (`switch.prop`, `h1s.*`, or
  `h0s.*`), unless `switch.aft.factor` is given for switches at or after
  the intermediate event.

- h12.switch.median:

  Median(s) for the post-switch terminal event; an alternative to
  `h12.switch.hazard`.

- h12.switch.time:

  Breakpoints for a piecewise `h12.switch.hazard`, measured on the clock
  of `h12.switch.clock` (by default from the switch) after a switch at
  or after the intermediate event, and on the clock of `switch.clock`
  after an intermediate event that follows a switch before it.

- switch.clock:

  Clock of the post-event hazards (`h12.*`, `h1s.*`, `h12.switch.*`
  after an intermediate event that follows a switch before it, and, with
  `h12.switch.clock = "same"`, `h12.switch.*` after the other switches):
  `"reset"` (default, the time since the intermediate event) or
  `"forward"` (the time since randomization, so that their breakpoints
  are also times since randomization). See the section on switching
  rules.

- stream:

  Optional non-negative whole number selecting an independent `dqrng`
  random-number stream for the given `seed`; requires `seed`. A large
  simulation can be split into batches that are generated with the same
  `seed` and `stream = 1, 2, ...`, sequentially or in parallel, and the
  result of each batch does not depend on how the batches are
  distributed. With the default Xoroshiro128++ generator of `dqrng`,
  stream `k` starts `k` jumps of \\2^{64}\\ draws ahead of the seeded
  state, so `stream = 0` gives the same numbers as no stream. See the
  section on batches.

- h1s.hazard:

  Hazard(s) of switching after the intermediate event, for subjects who
  did not switch at it, on the clock of `switch.clock`. Same group,
  subgroup, and piecewise conventions as `h12.hazard`. Defaults to no
  switching after the intermediate event.

- h1s.median:

  Median(s) of the time to a switch after the intermediate event; an
  alternative to `h1s.hazard`.

- h1s.time:

  Breakpoints for a piecewise `h1s.hazard` (last element `Inf`).

- h12.switch.clock:

  Clock of `h12.switch.*` after a switch at or after the intermediate
  event: `"switch"` (default, the time since the switch) or `"same"`
  (the clock of `switch.clock`). The two give the same data for a switch
  at the intermediate event with `switch.clock = "reset"`.

- switch.aft.factor:

  Optional acceleration factor of an accelerated failure time effect of
  a switch at or after the intermediate event: the remaining time to the
  terminal event without switching is multiplied by it, as with the
  `aft.factor` argument of
  [`switch_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/switch_fast.md),
  so that a value above 1 prolongs survival. A single positive value or
  a two-element list (control, treatment). It replaces `h12.switch.*`
  and cannot be combined with `h0s.*`.

- h0s.hazard:

  Hazard(s) of switching before the intermediate event, measured from
  randomization. Same conventions as `h01.hazard`. Defaults to no
  switching before the intermediate event. A switch before the
  intermediate event requires `h12.switch.*`.

- h0s.median:

  Median(s) of the time to a switch before the intermediate event; an
  alternative to `h0s.hazard`.

- h0s.time:

  Breakpoints for a piecewise `h0s.hazard` (last element `Inf`).

- h01.switch.hazard:

  Hazard(s) of the intermediate event after a switch before it, measured
  from randomization. Defaults to `h01.hazard`.

- h01.switch.median:

  Median(s); an alternative to `h01.switch.hazard`.

- h01.switch.time:

  Breakpoints for a piecewise `h01.switch.hazard`.

- h02.switch.hazard:

  Hazard(s) of the terminal event without an intermediate event after a
  switch before the intermediate event, measured from randomization.
  Defaults to `h02.hazard`.

- h02.switch.median:

  Median(s); an alternative to `h02.switch.hazard`.

- h02.switch.time:

  Breakpoints for a piecewise `h02.switch.hazard`.

- e1.censor.switch:

  Logical; when `TRUE`, the first endpoint is censored at a switch
  before the intermediate event (for example progression-free survival
  censored at the start of a new therapy). Defaults to `FALSE`, under
  which the first endpoint is followed up to the intermediate or
  terminal event after such a switch.

- d1.hazard:

  Hazard(s) of a censoring of the first endpoint only in the
  illness-death model (for example the end of tumor assessments, which
  censors progression-free survival but not overall survival), measured
  from randomization and independent of everything else, as
  `dropout_pfs` of
  [`DesignComplexSurvival::ms_model()`](https://gosukehommaEX.github.io/DesignComplexSurvival/reference/ms_model.html).
  Same group, subgroup, and piecewise conventions as `d.hazard`. It does
  not change the switching rules (a switch at the intermediate event
  requires the event to be on or before `dropout_time` only). When it is
  given the output has the column `e1_dropout_time`, and `e1_tte` is the
  minimum of the time of the first endpoint, `dropout_time`, and
  `e1_dropout_time`.

- d1.median:

  Median(s) of the censoring of the first endpoint only; an alternative
  to `d1.hazard`.

- d1.time:

  Breakpoints for a piecewise `d1.hazard` (last element `Inf`).

- switch.start:

  Calendar time (time since the start of accrual) before which nobody
  switches treatment after the intermediate event, for example when
  switching is allowed only after an interim analysis, as `switch_start`
  of
  [`DesignComplexSurvival::ms_scenario()`](https://gosukehommaEX.github.io/DesignComplexSurvival/reference/ms_scenario.html).
  A subject enrolled at time \\e\\ can switch from the follow-up time
  \\o = \max(s - e, 0)\\ on, where \\s\\ is `switch.start`: an
  intermediate event before \\o\\ does not lead to a switch at it
  (`switch.prop`), and the switching hazard `h1s.*` after it starts at
  \\o\\. A single non-negative value shared by all groups; the default 0
  means that switching is possible from randomization. It cannot be
  combined with switching before the intermediate event (`h0s.*`).

- e.dist:

  Distribution of the survival time of the single endpoint:
  `"exponential"` (default; piecewise exponential with `e.hazard` or
  `e.median`), `"weibull"`, `"lognormal"`, or `"loglogistic"` (with
  `e.shape` and `e.scale`; see Details). A single value shared by all
  groups.

- e.shape, e.scale:

  Shape and scale of the distribution given by `e.dist` (see Details),
  with the structure of `e.hazard`: shared, a list with one element per
  group, or per subgroup cell.

- e.fun:

  A function that returns the survival times of all subjects of all
  simulated trials at once, for a single endpoint. It is called once as
  `e.fun(group = , subgroup = , n = )`, where `group` is the group of
  every row of the output (1 to the number of groups), `subgroup` is the
  subgroup cell of every row (cells numbered as the per-cell lists of
  `e.hazard`; `NULL` without subgroups), and `n` is the number of rows,
  and it must return `n` non-negative times (`Inf` is allowed). The
  other columns are those of the same call with `e.hazard = 1`. A
  function that draws random numbers uses R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) is needed for
  reproducible times. Cannot be combined with `e.hazard`, `e.median`,
  `e.time`, `e.dist`, `e.shape`, and `e.scale`.

- adaptable:

  Logical; when `TRUE` the data are generated in one enrollment stream
  per simulated trial, from random numbers of each simulated trial and
  patient (see the section on that generation), for data that are to be
  modified after an interim analysis by
  [`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md).
  The output then has the attribute `"generator"` with the seed and the
  arguments of the call. Defaults to `FALSE`, which keeps the generation
  of the other paths.

- alloc.method:

  Allocation to the groups in the generation in one enrollment stream:
  `"permuted"` (default; the group sizes are fixed and given to the
  patients in the order of a random key of each patient, a random order
  in every simulated trial) or `"simple"` (simple randomization with
  probabilities proportional to the group sizes, so that the group sizes
  vary between the simulated trials).

- d.dist:

  Distribution of the dropout time: `"exponential"` (default; piecewise
  exponential with `d.hazard` or `d.median`), `"weibull"`,
  `"lognormal"`, or `"loglogistic"` (with `d.shape` and `d.scale`, as
  the distributions of `e.dist`; see Details). A single value shared by
  all groups.
  [`dropout_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/dropout_fast.md)
  gives these arguments from the proportions of dropout at given times.

- d.shape, d.scale:

  Shape and scale of the distribution given by `d.dist`, with the
  structure of `d.hazard`: shared, a list with one element per group, or
  per subgroup cell.

- gumbel.theta:

  Optional parameter \\\theta \ge 1\\ of a Gumbel copula of the latent
  times of the illness-death model (see the section on the Gumbel
  copula), with the structure of `switch.prop`: shared, a list with one
  element per group, or per subgroup cell. With it, `h01.*` and `h02.*`
  are the marginal hazards of the latent times, and `h12.*` and the
  switching rules cannot be given.
  [`pfsos_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pfsos_fast.md)
  with `model = "gumbel"` gives `h01.hazard`, `h02.hazard`, and
  `gumbel.theta` from the medians of PFS and OS and Kendall's tau.

## Value

A `data.frame` with `nsim * sum(n)` rows. The columns are `sim`,
`group`, any subgroup columns, `accrual_time`, `surv_time`,
`dropout_time`, `tte`, `event`, and `calendar_time`. In the
illness-death model the columns are instead `sim`, `group`, any subgroup
columns, `accrual_time`, `e1_surv_time`, `e2_surv_time`, `dropout_time`,
`e1_tte`, `e1_event`, `e2_tte`, `e2_event`, `e1_calendar_time`,
`e2_calendar_time`, `intermediate`, `switched`, and `switch_time`, where
`e1` is the first (state-0 exit) endpoint and `e2` is the terminal
endpoint. In oncology `e1` is progression-free survival, `e2` is overall
survival, and `intermediate` flags progression. The column
`intermediate` describes the latent process (an intermediate event
before the terminal event, `e1_surv_time < e2_surv_time`), also when it
would occur after dropout; the observed intermediate event is
`intermediate == 1` with `e1_event == 1`. With `switch.prop` only, a
switch (`switched == 1`, at `switch_time`, the intermediate-event time)
occurs only at an observed intermediate event; with `h1s.*` or `h0s.*`,
`switch_time` can also be after or before it (see the section on
switching rules). With `d1.*` the column `e1_dropout_time` follows
`dropout_time`. With `adaptable = TRUE` the data frame has the attribute
`"generator"`, a list with the `seed` and `stream` that were used, the
group sizes `n`, and the arguments `args` of the call, from which
[`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md)
generates the data again; with `e.fun` the list also has `e.fun = TRUE`,
and the data cannot be changed by
[`adapt_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md).

## Details

For each subject the observed time-to-event is
`tte = pmin(surv_time, dropout_time)` and `event` is 1 when the survival
time occurs first. The calendar time of the observed event is
`accrual_time + tte`.

A hazard of zero in the last piece (for example a cure fraction, as in
`e.hazard = c(0.1, 0)` with `e.time = c(0, 24, Inf)`) gives an infinite
latent time to some subjects. A subject with neither a finite survival
time nor a finite dropout time has `tte = Inf` and `event = 0`, and an
analysis at a finite cutoff censors the subject at the cutoff.

The total enrolled is fixed at `sum(n)`. With `a.rate` the rates are
absolute (subjects per unit time): when the accrual period is fully
specified the rates must accrue exactly `sum(n)`, and when one extra
rate is given the end of the final interval is solved so the total is
met. With `a.prop` the values are relative proportions that distribute
`sum(n)` across the fully specified intervals. Each accrual interval
receives a deterministic number of subjects (the rate or proportion
times the group total, rounded to keep the per-group total exact),
placed uniformly within the interval.

Survival and dropout are exponential when a single hazard (or median) is
supplied and piecewise-exponential when a vector is supplied together
with the corresponding `e.time` or `d.time` breakpoints, whose last
element must be `Inf`. Group-specific parameters are supplied as a
two-element list (control first, treatment second). The times are
generated by applying the inverse of the cumulative hazard to a unit
exponential variable (Bender, Augustin, and Blettner, 2005).

With `e.dist` the survival time of the single endpoint can instead
follow a Weibull distribution, with survival function \\S(t) =
\exp(-(t/b)^a)\\ (as `pweibull(t, shape = a, scale = b)`), a lognormal
distribution, with \\\log T\\ normal with mean \\\log b\\ and standard
deviation \\a\\ (as `plnorm(t, log(b), a)`), or a log-logistic
distribution, with \\S(t) = 1/(1 + (t/b)^a)\\, where \\a\\ is `e.shape`
and \\b\\ is `e.scale` (the median for the lognormal and log-logistic
distributions). The time is obtained from the same unit exponential
variable \\E\\ as the exponential time, by solving \\S(T) = \exp(-E)\\,
so the random numbers are used in the same way. `e.shape` and `e.scale`
follow the structure of `e.hazard` (shared, per group, or per subgroup
cell), and `e.dist` applies to all groups. With `e.fun` the survival
times are instead returned by a function of the user (see the argument),
and the accrual, the groups, the subgroups, and the dropout are
generated as with an exponential survival time with hazard 1.

With `d.dist` the dropout time can follow the same Weibull, lognormal,
or log-logistic distributions, with `d.shape` and `d.scale` in the roles
of `e.shape` and `e.scale`. The time is obtained from the same unit
exponential variable as the exponential dropout time, so a call with
`d.dist` draws the same random numbers as the call with `d.hazard` (only
the dropout times differ). `d.dist` is used by all the paths (one, two
or more groups, subgroups, the illness-death model, and the generation
in one enrollment stream) and applies to all groups; the censoring of
the first endpoint only (`d1.*`) remains piecewise exponential.

When `prevalence` is supplied the trial has subgroups. A numeric vector
defines a single factor; a list of numeric vectors defines several
independent factors; a multi-dimensional array defines the joint
distribution of correlated factors. Per-cell hazards may be supplied as
a list with one element per cell (cells in column-major order, the first
factor varying fastest). With `fixed.alloc = TRUE` the subgroup sizes
are deterministic and the fixed labels are assigned to subjects in a
random order within each simulated trial, so subgroup membership does
not depend on the accrual time; otherwise subgroup membership is drawn
from the prevalence distribution.

The number of groups is determined as follows. A length-two `n` always
gives two groups. A scalar `n` gives two groups, with the total split by
`alloc`, in any of these cases: `alloc` is supplied explicitly; the
prevalence is group-specific; without subgroups, any of `e.hazard`,
`e.median`, `d.hazard`, and `d.median` is a list; with subgroups, one of
them is a length-two list with a list element (per-cell values within a
group, as in `list(list(0.10, 0.08, 0.06), 0.05)`). Otherwise a scalar
`n` gives one group, and with subgroups a list is read as one element
per cell of that group. So with subgroups and a scalar `n`,
`e.hazard = list(0.10, 0.05)` means per-cell hazards of a single group
unless `alloc` is supplied, in which case it means per-group hazards. In
a two-group simulation each specification is either shared by both
groups (not a list) or a list of length two (control first), and each
group's element may be a per-cell list when there are subgroups. Without
subgroups, a length-two `n` requires at least one of the survival and
dropout specifications to be such a list. The breakpoints `e.time` and
`d.time` follow the same structure (per group in a two-group simulation,
per cell in a one-group simulation with subgroups).

When `n` is a vector of length greater than two together with a per-arm
survival list, the simulation is a multi-arm trial. Each arm is
generated in turn with the validated single-group kernel over a common
accrual window, and the arms are stacked into one data frame with a
`group` column labeled 1 to `length(n)` in the order of `n`. Per-arm
survival is supplied as an `e.hazard` or `e.median` list with one
element per arm, and optional dropout as a shared value or a per-arm
list through `d.hazard` or `d.median`. The arms share the master `seed`,
so the result is reproducible. A multi-arm design is analyzed as a set
of pairwise contrasts by subsetting the output to the control arm and
one other arm and calling
[`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
once per contrast, which
[`pairwise_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md)
does for every experimental arm. A multi-arm trial with subgroups or
with the illness-death model is generated in one enrollment stream (see
the section on that generation); the per-arm specifications are then
shared or lists with one element per arm, and the element of an arm can
be a per-cell list. The prevalence is shared by the arms.

The illness-death model (activated by `h01.*` or `h02.*`) also accepts
`prevalence` and `fixed.alloc`. The transition hazards (`h01.*`,
`h02.*`, `h12.*`, `h12.switch.*`), `switch.prop`, and the dropout
specification then follow the rules of `e.hazard` with subgroups: in a
two-group simulation each is shared or a list with one element per
group, and each group's element is shared or a list with one element per
subgroup cell, for example `h01.hazard = list(list(0.10, 0.06), 0.05)`;
with a scalar `n` and no `alloc`, a list without list elements holds one
element per cell of a single group. All subjects share one accrual
process and the subgroup cells are assigned after accrual, so the
subgroups enroll over the same calendar in proportion to their
prevalence. This gives a mixture of illness-death models without
generating the subgroups separately and adjusting their accrual rates.
With a single cell (for example `prevalence = 1`) the data equal those
without `prevalence`, with the subgroup column added.

## Gumbel copula of the latent times

In the illness-death model the latent time \\T\_{01}\\ of the
intermediate event and the latent time \\T\_{02}\\ of the terminal event
are independent, and after the intermediate event the terminal event
follows `h12.*`. With `gumbel.theta` they are instead dependent, with
the joint survival function \$\$P(T\_{01} \> s, T\_{02} \> t) =
\exp\[-\\H\_{01}(s)^\theta + H\_{02}(t)^\theta\\^{1/\theta}\],\$\$ where
\\H\_{01}\\ and \\H\_{02}\\ are the cumulative hazards of `h01.*` and
`h02.*` (piecewise exponential), the marginal hazards of the latent
times. This is the Gumbel-Hougaard copula (Hougaard 1986; Nelsen 2006,
family 4.2.4 of Table 4.1), under which Kendall's tau of the latent
times is \\1 - 1/\theta\\ (Nelsen 2006, Example 5.4). The first endpoint
(for example PFS) is \\\min(T\_{01}, T\_{02})\\, the terminal endpoint
(for example OS) is \\T\_{02}\\ whether or not the intermediate event
occurs, and the intermediate event occurs when \\T\_{01} \< T\_{02}\\,
so that PFS is never longer than OS. With \\\theta = 1\\ the latent
times are independent and the data equal those of the model without
`gumbel.theta` and without `h12.*` (\\h\_{12} = h\_{02}\\) in
distribution, and the first endpoint, the intermediate event, and the
terminal event of the subjects without an intermediate event are the
same numbers. A larger \\\theta\\ gives a stronger dependence. With
constant hazards, PFS is exponential with hazard \\(h\_{01}^\theta +
h\_{02}^\theta)^{1/\theta}\\, and Kendall's tau of PFS and OS is \\1 -
(1 - r^\theta)/\theta\\, where \\r\\ is the ratio of the medians of PFS
and OS.

The times are made by the mixture construction of Marshall and Olkin
(1988, Section 5 and Example 4.1) from \\V\\, a positive stable variable
with the Laplace transform \\\exp(-s^{1/\theta})\\ (the frailty of
Hougaard 1986): \\H\_{01}(T\_{01}) = (E_1/V)^{1/\theta}\\ and
\\H\_{02}(T\_{02}) = (E_2/V)^{1/\theta}\\, where \\E_1\\ and \\E_2\\ are
the unit exponential variables of the latent times without the copula.
\\V\\ is made by the representation of Kanter (1975, Corollary 4.1; see
also Chambers, Mallows and Stuck 1976, equation 2.2) from the uniform
variable of the switch at the intermediate event and the unit
exponential variable of the time after it, which are drawn for every
subject. So the call draws the same random numbers as the call without
`gumbel.theta`, and the accrual, the groups, the subgroups, and the
dropout are the same. The copula cannot be combined with `h12.*` and the
switching rules, and can be combined with the dropout (`d.*` and
`d.dist`), `d1.*`, subgroups, more than two groups, `adaptable = TRUE`,
and
[`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md).

## Switching rules in the illness-death model

A subject can switch treatment before, at, or after the intermediate
event. A switch before the intermediate event occurs with hazard `h0s.*`
(time since randomization) when it comes before the intermediate event,
the terminal event, and dropout. After it, the intermediate and terminal
events follow `h01.switch.*` and `h02.switch.*` (time since
randomization, given survival to the switch), and the terminal event
after an intermediate event follows `h12.switch.*` on the clock of
`switch.clock`. At an intermediate event observed before dropout, a
subject switches with probability `switch.prop`. After the intermediate
event, a subject who did not switch at it switches with hazard `h1s.*`
when the switch comes before the terminal event (hazard `h12.*`) and
before dropout. After a switch at or after the intermediate event, the
terminal event follows `h12.switch.*` on the clock of
`h12.switch.clock`, given survival to the switch on that clock, or, with
`switch.aft.factor`, the remaining time without switching multiplied by
the factor.

With `switch.clock = "reset"` the post-event hazards are functions of
the time since the intermediate event (a semi-Markov model); with
`"forward"` they are functions of the time since randomization (a Markov
model when the post-switch hazard is on the same clock). The two clocks
give the same model when the post-event hazards are constant. Competing
events are generated as independent latent times, and a time after a
switch, or after the intermediate event on the forward clock, by the
inverse of the cumulative hazard given survival to that time (Bender,
Augustin, and Blettner, 2005). The rules follow the multistate model of
the DesignComplexSurvival package
(<https://CRAN.R-project.org/package=DesignComplexSurvival>), and the
script `validation/validate_switching.R` of the installed package
compares the simulated data with its analytic values.

With `switch.start`, switching after the intermediate event is possible
only from that calendar time on (the rule of `switch_start` of
DesignComplexSurvival): a subject enrolled at time \\e\\ whose
intermediate event comes before the follow-up time \\o = \max(s - e,
0)\\, where \\s\\ is `switch.start`, does not switch at it, and can
switch with hazard `h1s.*` from \\o\\ on, given no switch before (on the
clock of `switch.clock`, whose value at \\o\\ is \\o - t_1\\ for an
intermediate event at \\t_1\\ with the reset clock and \\o\\ with the
forward clock). The censoring of the first endpoint only (`d1.*`) does
not change these rules.

The columns `switched` and `switch_time` record all three kinds of
switch: `switch_time` is before `e1_surv_time` for a switch before the
intermediate event, equal to it for a switch at the intermediate event,
and after it for a switch after the intermediate event. `e1_surv_time`
is always the time of leaving the event-free states; with
`e1.censor.switch = TRUE` only the observed columns of the first
endpoint (`e1_tte`, `e1_event`, and `e1_calendar_time`) are censored at
a switch before the intermediate event. The random numbers of these
rules are drawn after the others and only in the groups (and subgroup
cells) that use them, so the data of a call without them are unchanged.

## Generation in one enrollment stream

With `adaptable = TRUE`, and for more than two groups with subgroups or
the illness-death model, every simulated trial is generated as one
stream of `sum(n)` patients in the order of enrollment, who are then
allocated to the groups. The \\k\\-th patient (\\k = 1, 2, \ldots\\) is
enrolled at \\A^{-1}(k - 1 + u_k)\\, where \\A\\ is the expected
cumulative number enrolled given by `a.time` and `a.rate` (or `a.prop`)
and \\u_k\\ is uniform, so that the accrual follows the same expected
curve as in the other paths. The groups are allocated by `alloc.method`,
and the subgroup cells are drawn from the prevalence or, with
`fixed.alloc`, given in fixed numbers within each group. Fixed numbers
(the group sizes with `alloc.method = "permuted"`, and the subgroup
counts with `fixed.alloc`) are given in the order of a random key of
each patient: the `n[1]` patients with the smallest keys form the first
group, the next `n[2]` the second, and so on, so that a group size
larger by one changes the group of at most one of the other patients.
The rows of a simulated trial are in the order of the groups and, within
a group, of enrollment.

The random numbers do not come from the `dqrng` stream of the session:
every simulated trial has a generator of its own (Xoroshiro128++, the
default generator of `dqrng`), whose state is made from `seed`,
`stream`, and the number of the simulated trial by splitmix64, so that a
simulated trial gets the same data whatever the value of `nsim`. Every
patient receives the same number of random numbers, used in a fixed
order whatever the rules that use them, so that the patient in a given
place of the enrollment order gets the same random numbers when the
sample size, the allocation, or the rules change (common random
numbers); with accrual rates (`a.rate`) the entry times of the first
patients do not depend on the total either. Without `seed` the seed is
taken from the current state of the `dqrng` generator. The data are
therefore not the same as those of the other paths for the same `seed`.
They follow the same model, except that the entry times are spread
evenly along the expected accrual curve (one patient in each unit of the
expected cumulative number) instead of independently within each accrual
interval, so that the number enrolled by a calendar time varies less.

## Batches and parallel execution

The output has `nsim * sum(n)` rows, so memory rather than time limits
the number of simulated trials in one call. A large study can be run in
batches: each batch is generated with the same `seed` and its own
`stream`, analyzed with
[`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md),
and only the analysis results are kept. Because each stream is an
independent sequence of the `dqrng` generator, the data of batch `b` are
the same whether the batches are run one after another or distributed
over parallel workers (for example with
[`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html) or
the future framework), and whatever the number of workers. The
simulation identifiers start at 1 in every batch, so they are renumbered
before the batch results are combined. Functions that draw further
random numbers, such as
[`switch_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/switch_fast.md),
continue the same stream within a batch. The max-combo p-values of
[`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
with four or more weights (or a two-sided test) are computed with R's
own random-number generator, so a batch should also call
[`set.seed()`](https://rdrr.io/r/base/Random.html) before the analysis
for p-values that are identical across runs.

## References

Bender, R., Augustin, T., & Blettner, M. (2005). Generating survival
times to simulate Cox proportional hazards models. *Statistics in
Medicine*, *24*(11), 1713-1723.

Chambers, J. M., Mallows, C. L., & Stuck, B. W. (1976). A method for
simulating stable random variables. *Journal of the American Statistical
Association*, *71*(354), 340-344.

Fleischer, F., Gaschler-Markefski, B., & Bluhmki, E. (2009). A
statistical model for the dependence between progression-free survival
and overall survival. *Statistics in Medicine*, *28*(21), 2669-2686.

Hougaard, P. (1986). A class of multivariate failure time distributions.
*Biometrika*, *73*(3), 671-678.

Kanter, M. (1975). Stable densities under change of scale and total
variation inequalities. *The Annals of Probability*, *3*(4), 697-707.

Marshall, A. W., & Olkin, I. (1988). Families of multivariate
distributions. *Journal of the American Statistical Association*,
*83*(403), 834-841.

Nelsen, R. B. (2006). *An Introduction to Copulas* (2nd ed.). Springer,
New York.

## See also

[`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md),
[`cutoff_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md),
[`switch_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/switch_fast.md),
[`pairwise_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md),
[`dropout_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/dropout_fast.md)

## Examples

``` r
# Batches from independent random-number streams: the simulations of each
# batch are renumbered before the analysis results are combined.
run_batch <- function(b, nsim = 20) {
  d <- simdata_fast(nsim = nsim, n = c(100, 100), a.time = c(0, 12),
                    a.rate = 200 / 12, e.median = list(12, 16),
                    seed = 2026, stream = b)
  r <- analysis_fast(d, control = 1, event.looks = 120)
  r$sim <- r$sim + (b - 1) * nsim
  r
}
res <- do.call(rbind, lapply(1:3, run_batch))
range(res$sim)
#> [1]  1 60

# One-group simulation, simple exponential, no dropout
df1 <- simdata_fast(
  nsim     = 100,
  n        = 50,
  a.time   = c(0, 12),
  a.rate   = 50 / 12,
  e.median = 18,
  seed     = 1
)
head(df1)
#>   sim group accrual_time surv_time dropout_time       tte event calendar_time
#> 1   1     1    0.3819659 71.464787          Inf 71.464787     1     71.846753
#> 2   1     1    4.3863151 50.157102          Inf 50.157102     1     54.543417
#> 3   1     1    1.8796625  1.363115          Inf  1.363115     1      3.242777
#> 4   1     1    4.1827192  4.388424          Inf  4.388424     1      8.571144
#> 5   1     1    2.6645346 27.617923          Inf 27.617923     1     30.282457
#> 6   1     1   10.4718355  9.350214          Inf  9.350214     1     19.822049

# Accrual rate with the final interval computed from the total: 20 per unit
# time for the first 12 units, then 30 per unit time until 500 are enrolled
df1b <- simdata_fast(
  nsim     = 100,
  n        = 500,
  a.time   = c(0, 12),
  a.rate   = c(20, 30),
  e.median = 18,
  seed     = 1
)
head(df1b)
#>   sim group accrual_time surv_time dropout_time      tte event calendar_time
#> 1   1     1    0.3819659  35.69947          Inf 35.69947     1      36.08143
#> 2   1     1    4.3863151  19.97617          Inf 19.97617     1      24.36248
#> 3   1     1    1.8796625  30.96883          Inf 30.96883     1      32.84849
#> 4   1     1    4.1827192  45.91519          Inf 45.91519     1      50.09791
#> 5   1     1    2.6645346  15.75625          Inf 15.75625     1      18.42079
#> 6   1     1   10.4718355  29.59420          Inf 29.59420     1      40.06603

# Accrual by proportion: 30% enrolled in [0, 6], 70% in [6, 12]
df1c <- simdata_fast(
  nsim     = 100,
  n        = 50,
  a.time   = c(0, 6, 12),
  a.prop   = c(0.3, 0.7),
  e.median = 18,
  seed     = 1
)
head(df1c)
#>   sim group accrual_time surv_time dropout_time       tte event calendar_time
#> 1   1     1    0.1909830 71.464787          Inf 71.464787     1     71.655770
#> 2   1     1    2.1931575 50.157102          Inf 50.157102     1     52.350260
#> 3   1     1    0.9398312  1.363115          Inf  1.363115     1      2.302946
#> 4   1     1    2.0913596  4.388424          Inf  4.388424     1      6.479784
#> 5   1     1    1.3322673 27.617923          Inf 27.617923     1     28.950190
#> 6   1     1    5.2359177  9.350214          Inf  9.350214     1     14.586131

# Two-group simulation, simple exponential, with dropout
df2 <- simdata_fast(
  nsim     = 100,
  n        = c(60, 60),
  a.time   = c(0, 6, 12),
  a.rate   = c(8, 12),
  e.median = list(18, 24),
  d.hazard = list(0.01, 0.01),
  seed     = 2
)
head(df2)
#>   sim group accrual_time surv_time dropout_time       tte event calendar_time
#> 1   1     1     3.356372 49.398104    338.23794 49.398104     1     52.754476
#> 2   1     1     4.642096 15.082166     68.86648 15.082166     1     19.724261
#> 3   1     1     1.722016 10.150280     34.10893 10.150280     1     11.872297
#> 4   1     1     2.639623 19.258733     52.33605 19.258733     1     21.898356
#> 5   1     1     1.618623  4.988974    111.28931  4.988974     1      6.607597
#> 6   1     1     4.107536 60.757715     46.11484 46.114837     0     50.222374

# One factor with three levels: single subgroup column
df3 <- simdata_fast(
  nsim       = 100,
  n          = c(150, 150),
  a.time     = c(0, 12),
  a.rate     = 300 / 12,
  e.hazard   = list(list(0.10, 0.08, 0.06), 0.05),
  prevalence = c(0.5, 0.3, 0.2),
  seed       = 3
)
head(df3)
#>   sim group subgroup accrual_time surv_time dropout_time       tte event
#> 1   1     1        1     1.777177  5.115282          Inf  5.115282     1
#> 2   1     1        2     6.189047 14.841849          Inf 14.841849     1
#> 3   1     1        1     2.772930 16.503950          Inf 16.503950     1
#> 4   1     1        3     5.795480  7.764437          Inf  7.764437     1
#> 5   1     1        3     6.756990 42.481282          Inf 42.481282     1
#> 6   1     1        2    11.895699  8.678879          Inf  8.678879     1
#>   calendar_time
#> 1       6.89246
#> 2      21.03090
#> 3      19.27688
#> 4      13.55992
#> 5      49.23827
#> 6      20.57458

# The same trial specified by the total sample size and the allocation ratio
df3b <- simdata_fast(
  nsim       = 100,
  n          = 300,
  alloc      = c(1, 1),
  a.time     = c(0, 12),
  a.rate     = 300 / 12,
  e.hazard   = list(list(0.10, 0.08, 0.06), 0.05),
  prevalence = c(0.5, 0.3, 0.2),
  seed       = 3
)
identical(df3, df3b)
#> [1] TRUE

# Two independent factors (2 x 2): columns subgroup1 and subgroup2.
# Four cells in column-major order: (1,1), (2,1), (1,2), (2,2).
df4 <- simdata_fast(
  nsim       = 100,
  n          = 200,
  a.time     = c(0, 12),
  a.rate     = 200 / 12,
  e.hazard   = list(0.10, 0.08, 0.07, 0.05),
  prevalence = list(c(0.5, 0.5), c(0.6, 0.4)),
  seed       = 4
)
head(df4)
#>   sim group subgroup1 subgroup2 accrual_time  surv_time dropout_time        tte
#> 1   1     1         1         1    9.1022179  5.9978017          Inf  5.9978017
#> 2   1     1         1         1    2.8634934  0.7745617          Inf  0.7745617
#> 3   1     1         1         2    7.8409159  4.3302474          Inf  4.3302474
#> 4   1     1         1         1   11.1231621 18.1107495          Inf 18.1107495
#> 5   1     1         2         1    0.1179968 21.9852009          Inf 21.9852009
#> 6   1     1         1         2    8.8916664 15.3635872          Inf 15.3635872
#>   event calendar_time
#> 1     1     15.100020
#> 2     1      3.638055
#> 3     1     12.171163
#> 4     1     29.233912
#> 5     1     22.103198
#> 6     1     24.255254

# Two correlated factors via a joint-distribution array (2 x 2)
df5 <- simdata_fast(
  nsim       = 100,
  n          = 200,
  a.time     = c(0, 12),
  a.rate     = 200 / 12,
  e.hazard   = 0.08,
  prevalence = array(c(0.40, 0.10, 0.15, 0.35), dim = c(2, 2)),
  seed       = 5
)
head(df5)
#>   sim group subgroup1 subgroup2 accrual_time surv_time dropout_time       tte
#> 1   1     1         1         2     2.799254 27.395432          Inf 27.395432
#> 2   1     1         2         1    11.012518  2.739611          Inf  2.739611
#> 3   1     1         1         1     9.539372 16.660831          Inf 16.660831
#> 4   1     1         1         2     8.875943 25.432814          Inf 25.432814
#> 5   1     1         1         1     6.182424  5.134396          Inf  5.134396
#> 6   1     1         1         1     7.800613 10.776088          Inf 10.776088
#>   event calendar_time
#> 1     1      30.19469
#> 2     1      13.75213
#> 3     1      26.20020
#> 4     1      34.30876
#> 5     1      11.31682
#> 6     1      18.57670

# Two correlated endpoints, no switching (the maximal-independence model of
# Fleischer et al., 2009, because h12 defaults to h02). In oncology e1 is PFS
# and e2 is OS; here the
# control has faster intermediate events and faster direct terminal events.
dfid <- simdata_fast(
  nsim       = 100,
  n          = c(150, 150),
  a.time     = c(0, 12),
  a.rate     = 300 / 12,
  h01.median = list(8, 12),
  h02.median = list(24, 30),
  seed       = 6
)
head(dfid)
#>   sim group accrual_time e1_surv_time e2_surv_time dropout_time    e1_tte
#> 1   1     1     3.210288     1.262139    86.027025          Inf  1.262139
#> 2   1     1     5.488111    13.830983    91.509522          Inf 13.830983
#> 3   1     1    10.250797     2.811514     6.206717          Inf  2.811514
#> 4   1     1     9.997081    10.769714    19.784649          Inf 10.769714
#> 5   1     1     6.210510    15.100728    56.583233          Inf 15.100728
#> 6   1     1     7.528979     7.054905    10.651538          Inf  7.054905
#>   e1_event    e2_tte e2_event e1_calendar_time e2_calendar_time intermediate
#> 1        1 86.027025        1         4.472427         89.23731            1
#> 2        1 91.509522        1        19.319094         96.99763            1
#> 3        1  6.206717        1        13.062311         16.45751            1
#> 4        1 19.784649        1        20.766795         29.78173            1
#> 5        1 56.583233        1        21.311238         62.79374            1
#> 6        1 10.651538        1        14.583884         18.18052            1
#>   switched switch_time
#> 1        0          NA
#> 2        0          NA
#> 3        0          NA
#> 4        0          NA
#> 5        0          NA
#> 6        0          NA

# With treatment switching: 40 percent of control subjects who reach the
# intermediate event switch and then follow a more favorable post-event hazard
dfsw <- simdata_fast(
  nsim              = 100,
  n                 = c(150, 150),
  a.time            = c(0, 12),
  a.rate            = 300 / 12,
  h01.median        = list(8, 12),
  h02.median        = list(24, 30),
  switch.prop       = list(0.4, 0),
  h12.switch.median = list(36, 36),
  seed              = 7
)
head(dfsw)
#>   sim group accrual_time e1_surv_time e2_surv_time dropout_time     e1_tte
#> 1   1     1     7.559415   14.4396084   36.8236195          Inf 14.4396084
#> 2   1     1     1.437074    0.6125605    0.6125605          Inf  0.6125605
#> 3   1     1     4.659691   61.4042624   61.4042624          Inf 61.4042624
#> 4   1     1     8.729861    0.6111453   83.4156438          Inf  0.6111453
#> 5   1     1     1.966126   10.6181068  101.0631930          Inf 10.6181068
#> 6   1     1    11.790063    3.0603097   87.5269704          Inf  3.0603097
#>   e1_event      e2_tte e2_event e1_calendar_time e2_calendar_time intermediate
#> 1        1  36.8236195        1        21.999024        44.383035            1
#> 2        1   0.6125605        1         2.049635         2.049635            0
#> 3        1  61.4042624        1        66.063953        66.063953            0
#> 4        1  83.4156438        1         9.341006        92.145505            1
#> 5        1 101.0631930        1        12.584233       103.029319            1
#> 6        1  87.5269704        1        14.850373        99.317034            1
#>   switched switch_time
#> 1        0          NA
#> 2        0          NA
#> 3        0          NA
#> 4        1   0.6111453
#> 5        0          NA
#> 6        0          NA

# Switching rules: control subjects also switch after the intermediate
# event with hazard 0.03 and before it with hazard 0.01, and the first
# endpoint is censored at a switch before the intermediate event. The sign
# of switch_time - e1_surv_time gives the kind of switch.
dfr <- simdata_fast(
  nsim              = 20,
  n                 = c(150, 150),
  a.time            = c(0, 12),
  a.rate            = 300 / 12,
  h01.median        = list(8, 12),
  h02.median        = list(24, 30),
  switch.prop       = list(0.4, 0),
  h12.switch.median = list(36, 36),
  h1s.hazard        = list(0.03, 0),
  h0s.hazard        = list(0.01, 0),
  e1.censor.switch  = TRUE,
  seed              = 9
)
table(dfr$group, sign(dfr$switch_time - dfr$e1_surv_time),
      useNA = "ifany")
#>    
#>       -1    0    1 <NA>
#>   1  252  811  626 1311
#>   2    0    0    0 3000

# Illness-death model with two subgroups (prevalence 0.4 and 0.6): the
# treatment effect on progression is larger in subgroup 2.
dfsg <- simdata_fast(
  nsim       = 100,
  n          = c(150, 150),
  a.time     = c(0, 12),
  a.rate     = 300 / 12,
  h01.median = list(8, list(10, 14)),
  h02.median = list(24, 30),
  prevalence = c(0.4, 0.6),
  seed       = 8
)
table(dfsg$group, dfsg$subgroup) / 100
#>    
#>         1     2
#>   1 59.63 90.37
#>   2 60.12 89.88

# PFS and OS from a Gumbel copula with medians of 6 and 18 months and a
# Kendall's tau of 0.6 (pfsos_fast() gives h01.hazard, h02.hazard, and
# gumbel.theta)
gb <- pfsos_fast(median.pfs = 6, median.os = 18, model = "gumbel", tau = 0.6)
dfgb <- do.call(simdata_fast, c(list(nsim = 20, n = c(150, 150),
                                     a.time = c(0, 12), a.rate = 300 / 12,
                                     seed = 15), gb))
c(median(dfgb$e1_surv_time), median(dfgb$e2_surv_time))
#> [1]  6.020822 17.871271

# Three-arm trial (one control and two treatment arms) analyzed as pairwise
# contrasts against the shared control.
dfk <- simdata_fast(
  nsim     = 100,
  n        = c(120, 120, 120),
  a.time   = c(0, 12),
  a.rate   = 360 / 12,
  e.median = list(12, 16, 20),
  seed     = 8
)
# Control arm (group 1) versus treatment arm 2, one-sided log-rank at month 24.
sub12 <- dfk[dfk$group %in% c(1, 2), ]
res12 <- analysis_fast(sub12, control = 1, time.looks = 24, side = 1)
head(res12)
#>   sim look look.value cutoff reached n.enrolled n.event n.dropout n.pipeline
#> 1   1    1         24     24    TRUE        240     145         0         95
#> 2   2    1         24     24    TRUE        240     137         0        103
#> 3   3    1         24     24    TRUE        240     149         0         91
#> 4   4    1         24     24    TRUE        240     149         0         91
#> 5   5    1         24     24    TRUE        240     142         0         98
#> 6   6    1         24     24    TRUE        240     137         0        103
#>    logrank.z logrank.chisq  logrank.p
#> 1 -1.4795251    2.18899443 0.06950002
#> 2 -1.6694771    2.78715368 0.04751144
#> 3 -0.9410187    0.88551621 0.17334764
#> 4 -2.1927002    4.80793424 0.01416449
#> 5  0.2683545    0.07201412 0.60578676
#> 6 -1.9520367    3.81044737 0.02546692

# Censoring of PFS only (the end of tumor assessments) and switching in the
# control group that is possible only from month 15
dfd1 <- simdata_fast(
  nsim              = 20,
  n                 = c(150, 150),
  a.time            = c(0, 12),
  a.rate            = 300 / 12,
  h01.median        = list(8, 12),
  h02.median        = list(24, 30),
  switch.prop       = list(0.4, 0),
  h1s.hazard        = list(0.03, 0),
  h12.switch.median = list(36, 36),
  d1.hazard         = 0.01,
  switch.start      = 15,
  seed              = 10
)
summary(dfd1$switch_time[dfd1$switched == 1])
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>    3.03   12.81   19.59   24.82   31.72  145.59 

# Weibull survival times with a decreasing hazard (shape below 1)
dfw <- simdata_fast(nsim = 20, n = c(100, 100), a.time = c(0, 12),
                    a.rate = 200 / 12, e.dist = "weibull", e.shape = 0.8,
                    e.scale = list(15, 20), seed = 11)
tapply(dfw$surv_time, dfw$group, median)
#>        1        2 
#>  8.95785 13.43055 

# Weibull dropout with 5 percent of dropout by month 12 and 15 percent by
# month 24 (dropout_fast() gives d.dist, d.shape, and d.scale)
dw <- dropout_fast(time = c(12, 24), prob = c(0.05, 0.15))
dfdw <- do.call(simdata_fast, c(list(nsim = 20, n = c(100, 100),
                                     a.time = c(0, 12), a.rate = 200 / 12,
                                     e.median = list(12, 16), seed = 14),
                                dw))
mean(dfdw$dropout_time <= 12)
#> [1] 0.048

# Survival times from a function of the user (a cure fraction of 20 percent
# in group 2)
set.seed(12)
cure <- function(group, subgroup, n) {
  t <- stats::rexp(n, log(2) / 12)
  t[group == 2 & stats::runif(n) < 0.2] <- Inf
  t
}
dff <- simdata_fast(nsim = 20, n = c(100, 100), a.time = c(0, 12),
                    a.rate = 200 / 12, e.fun = cure, seed = 12)
tapply(is.infinite(dff$surv_time), dff$group, mean)
#>     1     2 
#> 0.000 0.202 

# Three arms with the illness-death model and two subgroups, generated in
# one enrollment stream per trial
dfk3 <- simdata_fast(
  nsim       = 20,
  n          = c(100, 100, 100),
  a.time     = c(0, 12),
  a.rate     = 300 / 12,
  h01.median = list(8, 10, list(10, 14)),
  h02.median = 30,
  prevalence = c(0.4, 0.6),
  seed       = 13
)
table(dfk3$group, dfk3$subgroup) / 20
#>    
#>         1     2
#>   1 40.35 59.65
#>   2 40.10 59.90
#>   3 41.40 58.60
```
