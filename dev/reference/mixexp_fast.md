# Medians of a Mixture of Exponential Distributions

Gives the median of a mixture of exponential distributions with given
proportions and medians, or the median of one component for which the
mixture has a given median. This helps to choose the medians of the
subgroup cells of
[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
(with `prevalence`) that give a population the planned median.

## Usage

``` r
mixexp_fast(prop, median, overall = NULL)
```

## Arguments

- prop:

  Proportions of the components (two or more, positive, adding up to 1).

- median:

  Medians of the components; with `overall`, exactly one of them is
  `NA`.

- overall:

  Median of the mixture, or `NULL` (default).

## Value

Without `overall`, the median of the mixture; with `overall`, `median`
with the missing value filled in.

## Details

The survival function of the mixture is
`S(t) = sum_k prop_k 2^(-t / median_k)`. Without `overall`, the median
of the mixture (the root of `S(t) = 1/2`, between the smallest and the
largest median) is found by
[`uniroot()`](https://rdrr.io/r/stats/uniroot.html). With `overall`, the
missing median `median_j` is `-overall log(2) / log(r / prop_j)`, where
`r = 1/2 - sum_(k != j) prop_k 2^(-overall / median_k)`; there is such a
median when `0 < r < prop_j`. The function
`solveMixtureExponentialDistribution()` of the TrialSimulator package
does the same for two components.

## See also

[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md),
[`pfsos_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pfsos_fast.md)

## Examples

``` r
# Median of a population in which a proportion of 0.3 of the patients
# have a median of 10 months and the others a median of 6 months
mixexp_fast(prop = c(0.3, 0.7), median = c(10, 6))
#> [1] 6.928296
# Median of the second subgroup for an overall median of 8 months
mixexp_fast(prop = c(0.3, 0.7), median = c(10, NA), overall = 8)
#> [1] 10.000000  7.305935
```
