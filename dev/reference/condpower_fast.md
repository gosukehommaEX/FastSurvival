# Conditional Power of Simulated Trials at an Interim Look

Computes, for every simulated trial, the probability that the trial
crosses an efficacy bound at a later look, given its statistic at an
interim look, under a chosen distribution of the statistics. This is the
conditional power (Jennison and Turnbull 2025, Section 11.2) of
`ms_cond_power()` of the DesignComplexSurvival package and of `gsCP()`
of gsDesign, applied to the output of
[`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
so that, for example, the sample size or the number of events can be
re-estimated trial by trial.

## Usage

``` r
condpower_fast(
  data,
  look,
  bounds,
  under = c("trend", "hr", "null", "mean"),
  hr = NULL,
  mean = NULL,
  sigma = NULL,
  events = NULL,
  alloc = c(1, 1),
  col = "logrank.z",
  direction = c("lower", "upper"),
  r = 18L
)
```

## Arguments

- data:

  A data frame from
  [`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
  with one population and one comparison, with the columns `sim`,
  `look`, `col` and, unless `under = "mean"`, `n.event`.

- look:

  The interim look (an integer from 1 to the number of looks of `bounds`
  minus 1).

- bounds:

  A data frame with the columns `upper` and `lower`, one row per look,
  on the benefit-positive scale, such as the result of
  [`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
  or
  [`simbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simbound_fast.md).

- under:

  The distribution of the statistics: `"trend"` (default), `"hr"`,
  `"null"` or `"mean"` (see Details).

- hr:

  Hazard ratio (treatment versus control) for `under = "hr"`.

- mean, sigma:

  Mean vector and covariance matrix of the statistics at all looks, on
  the benefit-positive scale, for `under = "mean"`.

- events:

  The events of the looks after `look`: `NULL` (default) for the
  `look.value` of these looks in `data` (event-driven looks; for looks
  at calendar times it must be given), a numeric vector with one value
  per later look, or a matrix with one row per simulated trial (in
  increasing order of `sim`) and one column per later look. Not used
  with `under = "mean"`.

- alloc:

  Allocation ratio of the control and the treatment group (for `"trend"`
  and `"hr"`). Defaults to `c(1, 1)`.

- col:

  Name of the column of `data` with the Z statistic. Defaults to
  `"logrank.z"`.

- direction:

  `"lower"` (default; the treatment is better when the statistic is
  small, as for `logrank.z`) or `"upper"`.

- r:

  Parameter of the grid of the numerical integration (an integer of at
  least 2). Defaults to 18.

## Value

A data frame with one row per simulated trial: `sim`, the statistic at
the interim look on the benefit-positive scale `z`, the events at the
interim look `events` (`NA` when `data` has no column `n.event`), the
hazard ratio of `"trend"` and `"hr"` `hr` (`NA` otherwise), `crossed`
(see Details), `cond.power` and `cond.power.nonbinding`. The attributes
`look` and `under` record the inputs.

## Details

At the interim look j with the statistic z (on the scale on which a
large value favors the treatment, as for
[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)),
the statistics of the later looks given `Z_j = z` have the conditional
normal distribution of the joint normal distribution chosen by `under`.
The conditional power `cond.power` is the probability that, at some
later look k, the statistic crosses the efficacy bound `upper` after the
statistics of the looks between j and k have stayed between the futility
bound `lower` and the efficacy bound; `cond.power.nonbinding` leaves out
the futility bounds of the later interim looks (a trial that continues
despite non-binding futility bounds). As in DesignComplexSurvival and
gsDesign, the conditioning uses the statistic at the interim look only,
not the fact that the trial did not stop at the earlier looks.

The distributions (`under`):

- `"trend"`:

  The current trend (Ortega-Villa et al. 2025): a constant hazard ratio
  `exp(-z / sqrt(p0 p1 d_j))` estimated from z, where p0 and p1 are the
  allocation probabilities (`alloc`) and `d_j` the events of the trial
  at the interim look (`n.event`), so that the mean of the statistic at
  a later look k is `z sqrt(d_k / d_j)`, with the correlations
  `sqrt(d_j / d_k)`.

- `"hr"`:

  A constant hazard ratio `hr`: the mean at look k is
  `-log(hr) sqrt(p0 p1 d_k)`, with the same correlations.

- `"null"`:

  Mean zero with the same correlations; the result is the conditional
  type I error.

- `"mean"`:

  The mean vector `mean` and the covariance matrix `sigma` of the
  statistics at all looks, the same for all trials, for example from
  [`zmoments_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/zmoments_fast.md)
  or from `ms_power()` of DesignComplexSurvival (its `"design"` and
  `"scenario"`).

`"trend"`, `"hr"` and `"null"` use the Schoenfeld approximation with the
events as the information: `d_k` are the events of the later looks, by
default the targets of the looks (`look.value` of event-driven looks),
or the values given in `events`. A trial whose events of the later looks
are not above its events at the interim look gets `NA` with a warning.

With `"trend"`, `"hr"` and `"null"` the statistics have independent
increments, and the probabilities are computed in C++ by the recursion
of Armitage, McPherson and Rowe (1969) with the numerical integration of
gsDesign (its grid and Simpson's rule; Jennison and Turnbull 2025,
Section 31.2); the parameter `r` of the grid (18, as in gsDesign, by
default) gives an error below `1e-6`, and the error decreases as `r^-4`
(at most 5.4e-7 with `r = 18` and 1.1e-8 with `r = 48` in 600 random
cases checked against a fine grid; tools/condpower in the development
repository). With one later look the probability is a normal
probability. With `"mean"` the probabilities are computed for every
trial by the multivariate normal integration of
[`gsprob_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsprob_fast.md),
which is slower (about 1 ms per trial). The code that conditions the
statistics and integrates them for `"mean"` is that of `ms_cond_power()`
of DesignComplexSurvival (version 0.4.0), which has the same author. The
columns `cond.power` and `cond.power.nonbinding` correspond to the
elements `cond_power` and `cond_power_nonbinding` of the result of
`ms_cond_power()`.

The column `crossed` records whether the statistic of the trial crossed
the efficacy bound at the interim look or before it (`"efficacy"`; such
a trial has stopped and its conditional power is `NA`), fell below the
futility bound there or before (`"futility"`; its conditional power is
computed, since a trial may continue despite a non-binding futility
bound), or neither (`"none"`). A trial whose statistic at the interim
look is missing (for example a look that was not reached) gets `NA`.

## References

Armitage P, McPherson CK, Rowe BC (1969). Repeated significance tests on
accumulating data. Journal of the Royal Statistical Society, Series A
132:235-244.

Jennison C, Turnbull BW (2025). Group Sequential and Adaptive Methods
for Clinical Trials, second edition. Chapman and Hall/CRC, Boca Raton.

Ortega-Villa AM, Grieco MC, Rubenstein K, Wang J, Proschan MA (2025).
Futility monitoring in clinical trials. Statistics in Medicine
44:e70157.

## See also

[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md),
[`zmoments_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/zmoments_fast.md),
[`cutoff_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md)

## Examples

``` r
# Three looks at 100, 200 and 300 events, hazard ratio 0.75
d <- simdata_fast(nsim = 200, n = c(200, 200), a.time = c(0, 12),
                  a.rate = 400 / 12, e.median = list(12, 16), seed = 1)
r <- analysis_fast(d, control = 1, event.looks = c(100, 200, 300), side = 1)
b <- gsbound_fast(c(1, 2, 3) / 3, futility = "fixed", fut.bound = c(0, 0.5))
cp <- condpower_fast(r, look = 1, bounds = b)
head(cp)
#>   sim          z events        hr  crossed   cond.power cond.power.nonbinding
#> 1   1 -0.6011534    100 1.1277570 futility 9.060312e-05          0.0001017323
#> 2   2  2.6259268    100 0.5914457     none 9.992692e-01          0.9992702079
#> 3   3  1.8138598    100 0.6957451     none 9.240023e-01          0.9242100215
#> 4   4 -0.7577704    100 1.1636412 futility 2.244504e-05          0.0000259163
#> 5   5  1.6402093    100 0.7203329     none 8.553399e-01          0.8557698566
#> 6   6  0.1871350    100 0.9632647     none 2.005218e-02          0.0206960035
# Conditional power under the hazard ratio of the design
head(condpower_fast(r, look = 1, bounds = b, under = "hr", hr = 0.75))
#>   sim          z events   hr  crossed cond.power cond.power.nonbinding
#> 1   1 -0.6011534    100 0.75 futility  0.1878811             0.2028745
#> 2   2  2.6259268    100 0.75     none  0.9364990             0.9365240
#> 3   3  1.8138598    100 0.75     none  0.8174538             0.8177730
#> 4   4 -0.7577704    100 0.75 futility  0.1570832             0.1730254
#> 5   5  1.6402093    100 0.75     none  0.7811822             0.7816888
#> 6   6  0.1871350    100 0.75     none  0.3849663             0.3927772
```
