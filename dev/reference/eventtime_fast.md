# Calendar Times at Which Numbers of Events Are Reached

For each target number of events, the calendar time at which the mean
number of events over the simulated trials reaches the target, and the
distribution over the simulated trials of the calendar time at which the
trial reaches it. This is the simulation counterpart of
`ms_event_time()` of DesignComplexSurvival, which gives the time at
which the expected number of events reaches the target.

## Usage

``` r
eventtime_fast(
  data,
  events,
  tte.col = "tte",
  event.col = "event",
  event.subset = NULL,
  probs = c(0.05, 0.25, 0.5, 0.75, 0.95)
)
```

## Arguments

- data:

  Simulated data from
  [`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
  (or
  [`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md)),
  with the columns `sim`, `accrual_time` and the columns named by
  `tte.col` and `event.col`.

- events:

  Target numbers of events (positive numbers).

- tte.col:

  Name of the column of the observed time. Defaults to `"tte"`; in the
  illness-death model, for example, `"e2_tte"` for the terminal
  endpoint.

- event.col:

  Name of the column of the event indicator (0 or 1). Defaults to
  `"event"`.

- event.subset:

  `NULL` (default), or a logical vector with one element per row of
  `data`: only the events of the rows with `TRUE` are counted (as in
  [`cutoff_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md)).

- probs:

  Probabilities of the quantiles of the times of the trials.

## Value

A data frame with one row per target: `events`, the calendar time `time`
at which the mean number of events reaches it, the share `reached` of
the trials that reach it, the mean `time.mean` and the standard
deviation `time.sd` of their times, and one column per element of
`probs` with the quantiles (`time.q5` for 0.05, and so on). The
attribute `nsim` holds the number of simulated trials.

## Details

The calendar time of an event is `accrual_time` plus the observed time.
The mean number of events by time `t` is the number of events of all
simulated trials at or before `t` divided by the number of trials, a
step function, so that the first time at which it reaches `d` is the
`ceiling(d * nsim)`-th smallest calendar time of the events of all
trials together (`NA` when the trials have fewer events in total). The
time of a trial is the first calendar time at which its number of events
reaches the target, that is the time of its `ceiling(d)`-th event, as in
[`cutoff_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md);
the trials with fewer events are left out of its mean, standard
deviation and quantiles
([`stats::quantile()`](https://rdrr.io/r/stats/quantile.html) of type
7), and `reached` gives their share. The mean of these times is in
general not the time at which the mean number of events reaches the
target.

## See also

[`cutoff_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md),
[`size_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/size_fast.md)

## Examples

``` r
d <- simdata_fast(nsim = 500, n = c(200, 200), a.time = c(0, 20),
                  a.rate = 20, e.median = list(12, 12 / 0.7), seed = 1)
eventtime_fast(d, events = c(150, 300))
#>   events     time reached time.mean   time.sd  time.q5 time.q25 time.q50
#> 1    150 20.47551       1  20.43625 0.7981777 19.20801 19.89948 20.42086
#> 2    300 39.65047       1  39.59375 1.8449870 36.95723 38.23283 39.41809
#>   time.q75 time.q95
#> 1 20.95201 21.75040
#> 2 40.81730 42.79113

# The terminal endpoint of an illness-death model
di <- simdata_fast(nsim = 200, n = c(150, 150), a.time = c(0, 15),
                   a.rate = 20, h01.median = list(6, 9),
                   h02.median = list(24, 30), seed = 2)
eventtime_fast(di, events = 100, tte.col = "e2_tte", event.col = "e2_event")
#>   events     time reached time.mean  time.sd time.q5 time.q25 time.q50 time.q75
#> 1    100 23.24769       1  23.21487 1.589786 20.8526 22.02986 23.14645 24.19832
#>   time.q95
#> 1 26.14538
```
