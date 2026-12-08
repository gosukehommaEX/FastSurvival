# Closed Combination Test of Simulated Adaptive Trials

Applies the inverse normal combination test with weights fixed in
advance (Lehmacher and Wassmer 1999; Wassmer 2006), or the Fisher
combination test (Bauer and Koehne 1994; Wassmer 1999), to the log-rank
statistics of every simulated trial, so that the number of events, the
groups, or the population can be changed at the interim looks, for
example by
[`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md),
under control of the type I error. With `bounds`, the hypotheses are
tested by the closed testing principle with intersection tests of
Bonferroni, Simes, Sidak, or Dunnett type, and hypotheses can be dropped
at the interim looks (Bauer and Kieser 1999). Without `bounds`, the
combined statistics of each hypothesis are returned, for example for
[`graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md).

## Usage

``` r
combtest_fast(
  data,
  bounds = NULL,
  weights = NULL,
  selected = NULL,
  intersection = c("bonferroni", "simes", "sidak", "dunnett"),
  alloc = NULL,
  increments = TRUE,
  col = "logrank.z",
  direction = "lower",
  info.col = "n.event",
  details = FALSE,
  combination = c("normal", "fisher")
)
```

## Arguments

- data:

  The analysis output of one hypothesis, or a named list with one
  element per hypothesis: the output of
  [`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
  or of one arm of
  [`pairwise_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md)
  (one population and one comparison), with the columns `sim`, `look`,
  the statistic `col`, and, with `increments = TRUE`, the number of
  events `info.col`. All the elements must hold the same simulated
  trials and the same number of looks. The output of
  [`pairwise_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md)
  with two or more arms gives one hypothesis per arm, named by the arm
  (`"2"`, `"3"`); in a named list, an element with two or more arms
  gives hypotheses named `"<name>.<arm>"`.

- bounds:

  `NULL` (default) for the combined statistics only, or the efficacy
  bounds of the looks on the benefit-positive scale for the closed test:
  a numeric vector, or a data frame with the column `upper`, such as the
  result of
  [`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md),
  whose column `info.frac` then gives the default weights. For the
  Fisher combination test: the critical values of the products, numbers
  in `(0, 1]`, or a data frame with the column `alpha.spent` (the
  cumulative type I error spent at the looks), such as the result of
  [`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
  with `sf.eff = "Pocock"`, from which the critical values are computed,
  and whose column `info.frac` then gives the default weights.

- weights:

  Positive weights of the stages, one per look, fixed in advance.
  Defaults to the weights from the information fractions of `bounds` or
  from the column `look.value` (the planned numbers of events of
  event-driven looks; for looks at calendar times, `weights` or the
  column `info.frac` of `bounds` must be given).

- selected:

  `NULL` (default; all the hypotheses at all the looks), or the
  hypotheses selected after the first look: a logical vector with one
  value per hypothesis, or a logical matrix with one row per simulated
  trial (in increasing order of `sim`) and one column per hypothesis,
  for all the later looks, or a list of such vectors and matrices with
  one element per look after the first. Used with `bounds`.

- intersection:

  The test of the intersection hypotheses (with `bounds`):
  `"bonferroni"` (default), `"simes"`, `"sidak"`, or `"dunnett"`.

- alloc:

  For `intersection = "dunnett"`: the planned ratios of the size of the
  experimental group of each hypothesis to the size of the shared
  control, one value for all the hypotheses or one per hypothesis.
  Defaults to 1.

- increments:

  Whether the stage-wise statistics are the increments of the cumulative
  statistics of the looks (`TRUE`, default) or the statistics of the
  looks themselves (`FALSE`).

- col:

  Name of the column of the statistic, one value or one per hypothesis.
  Defaults to `"logrank.z"`.

- direction:

  `"lower"` (default; the treatment is better when the statistic is
  small, as for `logrank.z`) or `"upper"`, one value or one per
  hypothesis.

- info.col:

  Name of the column of the number of events. Defaults to `"n.event"`.

- details:

  Whether the result also holds the test of every intersection at every
  look (with `bounds`).

- combination:

  The combination test (with `bounds`): `"normal"` (default), the
  inverse normal combination test, or `"fisher"`, the Fisher combination
  test.

## Value

Without `bounds`, the list of the data frames of `data` with the columns
`stage.z` (the stage-wise statistic) and `comb.z` (the combined
statistic) added, both on the benefit-positive scale, and the attributes
`weights` and `info.frac`; `graphtest_fast(res, graph)` applies a
graphical procedure to the combined statistics (with `col = "comb.z"`,
`direction = "upper"` and these information fractions).

With `bounds`, an object of class `"combtest_fast"`: a list

- `decisions`:

  A data frame with one row per simulated trial and hypothesis: `sim`,
  `hypothesis`, `rejected`, `look` (the look at which the hypothesis was
  rejected) and `cutoff` (its calendar time); `NA` for a hypothesis that
  was not rejected.

- `trials`:

  A data frame with one row per simulated trial: `sim`, `n.rejected`,
  and `n.selected` (the number of hypotheses selected at the last look).

- `summary`:

  A data frame with the probability of rejecting each hypothesis, at
  least one (`"any"`) and all (`"all"`), with their Monte Carlo standard
  errors.

- `intersections`:

  With `details = TRUE`, a data frame with one row per simulated trial,
  intersection (named by its hypotheses, separated by commas) and look:
  `sim`, `intersection`, `look`, `n.tested` (the number of selected
  hypotheses), the stage-wise p-value `p`, the combined statistic `z`
  (`product` for the Fisher combination test), and `rejected` (at that
  look or before).

- `weights`, `info.frac`, `bounds`, `combination`, `intersection`,
  `alloc`, `nsim`:

  The settings; `bounds` holds the critical values for the Fisher
  combination test.

## Details

Each look of the analysis output is the end of a stage. With
`increments = TRUE` (the default) the stage-wise statistic of a
hypothesis at look k is the increment of its cumulative statistic,
`(sqrt(d_k) Z_k - sqrt(d_(k-1)) Z_(k-1)) / sqrt(d_k - d_(k-1))`, where
`Z_k` is the statistic of look k on the scale on which a large value
favors the treatment and `d_k` the number of events of the comparison
(`info.col`), and the statistic of the first look is `Z_1` (Wassmer
2006, equation 3.2). The increments of the log-rank statistic are
approximately independent and standard normal under the null hypothesis.
With `increments = FALSE` the statistics of the looks are the stage-wise
statistics, for example log-rank statistics computed separately for the
patients enrolled in each stage (the column `stage` of
[`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md)).
A stage-wise statistic that cannot be computed (a missing statistic or
number of events, or no new events) is given the p-value 1 (the
statistic `-qnorm(1e-100, lower.tail = FALSE)`, the truncation below),
so that the stage adds no evidence against the null hypothesis and the
test keeps its level, and a warning gives the number of such statistics
of the selected hypotheses. Without `bounds`, the stage-wise and the
combined statistics of such a look are `NA`, so that
[`graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md)
does not test it, for example after the group was dropped.

The stage-wise p-values `p_k = 1 - pnorm(Z_(k))` are combined into
`sum_(i <= k) w_i qnorm(1 - p_i) / sqrt(sum_(i <= k) w_i^2)` with the
weights `w` fixed in advance (Lehmacher and Wassmer 1999; Wassmer 2006,
equation 3.1). Under the null hypothesis the combined statistics have
the joint distribution of group sequential statistics with the
information fractions `t_k = sum_(i <= k) w_i^2 / sum_i w_i^2`, whatever
the numbers of events of the stages, so that bounds computed for these
fractions
([`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md))
keep the type I error when the numbers of events are changed at the
interim looks. By default the weights are `sqrt(t_k - t_(k-1))` with the
information fractions of `bounds`, or `sqrt(n_k - n_(k-1))` with the
planned numbers of events `n_k` in the column `look.value`, which must
then be the same for all the hypotheses (Wassmer 2006, equation 3.4).
With these weights, a trial whose numbers of events are the planned ones
has combined statistics equal to its cumulative statistics.

With `combination = "fisher"`, the stage-wise p-values are combined into
the product `prod_(i <= k) p_i^(v_i)` with the exponents
`v_i = w_i / w_1`, as in `getDesignFisher()` of the rpact package (where
they are `sqrt((t_i - t_(i-1)) / t_1)`, the default weights above
divided by the first), and an intersection is rejected at look k when
the product is at most the critical value `c_k` of `bounds`. The
p-values are not truncated, as in rpact. Critical values can be given,
or computed from the cumulative type I error spent at the looks (the
column `alpha.spent` of `bounds`): with independent uniform stage-wise
p-values, `-log(p_i)` are independent standard exponential variables,
and the probability of the first rejection at each look is a
one-dimensional integral over the trials that continue, computed with
Gauss-Legendre rules of 16 points on panels of width at most 0.5; in the
validation, the type I error spent by these critical values agreed with
an independent numerical integration within a relative error of 1e-9
(`inst/validation/validate_adapt.R`, part e). As in rpact, the critical
values must not increase over the looks, so that an alpha spending of
O'Brien-Fleming type, which spends little at the first looks, is
refused; spending of Pocock type gave decreasing critical values in all
the designs of the validation (`inst/validation/validate_adapt.R`).

With `bounds`, every intersection of the hypotheses is tested with the
same bounds by the combination test, and the hypotheses are tested by
the closed testing principle (Bauer and Kieser 1999), as in
`getClosedCombinationTestResults()` of the rpact package. At look k, an
intersection is tested with the hypotheses that are selected at k, of
which there are h: the stage-wise p-value of the intersection is
`min(1, h min_j p_j)` for `"bonferroni"`, `min_j h p_(j) / j` over the
ordered p-values for `"simes"` (Simes 1986), `1 - (1 - min_j p_j)^h` for
`"sidak"`, and, for `"dunnett"`, the probability that the maximum of h
standard normal variables exceeds the largest stage-wise statistic, with
the correlation `sqrt(r_i / (1 + r_i)) sqrt(r_j / (1 + r_j))` of the
comparisons of two experimental groups with a shared control (Dunnett
1955), where `r_i` is the planned ratio of the size of the experimental
group of hypothesis i to the size of the control (`alloc`), as in the
simulations of rpact. The Dunnett probability is a one-dimensional
integral, computed with a Gauss-Hermite rule of 128 points (errors below
1e-12). The p-values are combined over the stages as above, with
`qnorm(1 - p)` truncated at plus or minus `qnorm(1e-100)`, as in rpact,
so that a p-value of 1 gives a finite statistic. An intersection is
rejected at the first look at which its combined statistic reaches the
bound and stays rejected; an intersection without a selected hypothesis
at a look is not tested at that look or later. A hypothesis is rejected
at the first look at which every intersection that contains it has been
rejected, at that look or before, so that a hypothesis that is no longer
selected can still be rejected through intersections rejected earlier
(Bauer and Kieser 1999, Section 3). The trials are not stopped by a
rejection: all the looks are evaluated, and the looks of the rejections
give the stopping rules. Only the efficacy bounds (`upper`) are used; a
trial that stops for futility selects no hypothesis.

The type I error is kept when the stage-wise p-values are independent
and uniform under the null hypotheses, given the data used for the
changes. For the increments of the log-rank statistic, this holds when
the changes depend only on the log-rank statistics of the interim looks
and on the events observed by then; changes that use other information
on patients still in follow-up, such as an intermediate endpoint
correlated with the time to event, can inflate the type I error, because
the follow-up of these patients enters the later stages (Bauer and Posch
2004; Jenkins, Stone and Jennison 2011). For such changes the stage-wise
statistics can be computed from the patients enrolled in each stage with
a follow-up fixed in advance (`increments = FALSE`; Jenkins, Stone and
Jennison 2011). The type I error of a design can be checked by
simulation under the null hypotheses. The looks of the hypotheses are
the same stages, and with `bounds` the looks of all the hypotheses must
be at the same calendar times (column `cutoff`), as with
[`pairwise_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md)
or with
[`analysis_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
at the cutoffs of
[`cutoff_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md).

## References

Bauer P, Koehne K (1994). Evaluation of experiments with adaptive
interim analyses. Biometrics 50:1029-1041.

Bauer P, Kieser M (1999). Combining different phases in the development
of medical treatments within a single trial. Statistics in Medicine
18:1833-1848.

Bauer P, Posch M (2004). Letter to the editor: Modification of the
sample size and the schedule of interim analyses in survival trials
based on data inspections. Statistics in Medicine 23:1333-1335.

Dunnett CW (1955). A multiple comparison procedure for comparing several
treatments with a control. Journal of the American Statistical
Association 50:1096-1121.

Jenkins M, Stone A, Jennison C (2011). An adaptive seamless phase II/III
design for oncology trials with subpopulation selection using correlated
survival endpoints. Pharmaceutical Statistics 10:347-356.

Lehmacher W, Wassmer G (1999). Adaptive sample size calculations in
group sequential trials. Biometrics 55:1286-1290.

Simes RJ (1986). An improved Bonferroni procedure for multiple tests of
significance. Biometrika 73:751-754.

Wassmer G (1999). Multistage adaptive test procedures based on Fisher's
product criterion. Biometrical Journal 41:279-293.

Wassmer G (2006). Planning and analyzing adaptive group sequential
survival trials. Biometrical Journal 48:714-729.

## See also

[`adapt_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md),
[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md),
[`pairwise_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md),
[`graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md)

## Examples

``` r
# Two experimental groups (2 and 3) and a shared control (group 1). At the
# interim look at 150 events the group with the smaller log-rank statistic
# is dropped, a decision that uses only the interim log-rank statistics.
d <- simdata_fast(nsim = 100, n = c(150, 150, 150), a.time = c(0, 15),
                  a.rate = 30, e.median = list(12, 15, 18), seed = 1,
                  adaptable = TRUE)
cut1 <- cutoff_fast(d, event.looks = 150)
r1 <- pairwise_fast(d, control = 1, cutoff.looks = cut1)
z2 <- r1$logrank.z[r1$arm == 2]
z3 <- r1$logrank.z[r1$arm == 3]
keep <- cbind(H2 = z2 <= z3, H3 = z3 < z2)
a <- adapt_fast(d, cutoff = cut1, arms = cbind(TRUE, keep))
cut <- cutoff_fast(a, event.looks = c(150, 300))
r <- pairwise_fast(a, control = 1, cutoff.looks = cut)
b <- gsbound_fast(c(0.5, 1))
res <- combtest_fast(list(H2 = r[r$arm == 2, ], H3 = r[r$arm == 3, ]),
                     bounds = b, selected = keep, intersection = "dunnett")
res
#> Closed inverse normal combination test (dunnett intersection tests) applied to 100 simulated trials with 2 looks
#> Weights: 0.7071, 0.7071
#> Information fractions: 0.5, 1.0
#> Bounds: 2.963, 1.969
#>  quantity probability      se
#>        H2        0.14 0.03470
#>        H3        0.56 0.04964
#>       any        0.68 0.04665
#>       all        0.02 0.01400

# The Fisher combination test, with critical values from an alpha spending
# function of Pocock type
bf <- gsbound_fast(c(0.5, 1), sf.eff = "Pocock")
combtest_fast(list(H2 = r[r$arm == 2, ], H3 = r[r$arm == 3, ]), bounds = bf,
              selected = keep, intersection = "dunnett", combination = "fisher")
#> Closed Fisher combination test (dunnett intersection tests) applied to 100 simulated trials with 2 looks
#> Weights: 0.7071, 0.7071
#> Information fractions: 0.5, 1.0
#> Critical values: 0.015500, 0.002279
#>  quantity probability      se
#>        H2        0.19 0.03923
#>        H3        0.55 0.04975
#>       any        0.63 0.04828
#>       all        0.11 0.03129

# Combined statistics without closed testing
cs <- combtest_fast(list(H2 = r[r$arm == 2, ], H3 = r[r$arm == 3, ]),
                    weights = c(1, 1))
head(cs$H2[, c("sim", "look", "logrank.z", "stage.z", "comb.z")])
#>   sim look  logrank.z    stage.z     comb.z
#> 1   1    1 -1.0847230  1.0847230  1.0847230
#> 2   2    1 -3.0876140  3.0876140  3.0876140
#> 3   3    1  0.7246201 -0.7246201 -0.7246201
#> 4   4    1 -3.1280488  3.1280488  3.1280488
#> 5   5    1 -2.8540386  2.8540386  2.8540386
#> 6   6    1 -1.9803810  1.9803810  1.9803810

# The output of pairwise_fast() gives one hypothesis per arm ("2" and "3"),
# and the combined statistics can be tested by a graphical procedure
r |> combtest_fast(bounds = b, selected = unname(keep),
                   intersection = "dunnett")
#> Closed inverse normal combination test (dunnett intersection tests) applied to 100 simulated trials with 2 looks
#> Weights: 0.7071, 0.7071
#> Information fractions: 0.5, 1.0
#> Bounds: 2.963, 1.969
#>  quantity probability      se
#>         2        0.14 0.03470
#>         3        0.56 0.04964
#>       any        0.68 0.04665
#>       all        0.02 0.01400
g <- graph_fast(c("2" = 0.5, "3" = 0.5), matrix(c(0, 1, 1, 0), 2))
r |> combtest_fast(weights = c(1, 1)) |> graphtest_fast(g)
#> Graphical procedure applied to 100 simulated trials (alpha 0.025, current looks only)
#>  quantity probability      se
#>         2        0.37 0.04828
#>         3        0.67 0.04702
#>       any        0.69 0.04625
#>       all        0.35 0.04770
#>  futility        0.00 0.00000
#> Bounds computed at 4 levels
```
