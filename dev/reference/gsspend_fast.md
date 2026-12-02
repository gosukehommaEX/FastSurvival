# Error Spending Functions of Group Sequential Designs

Cumulative (one-sided) error spent at information fractions `t` for a
total error `alpha`, for the alpha spending of the efficacy bounds and
the beta spending of the futility bounds of
[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md).

## Usage

``` r
gsspend_fast(
  t,
  alpha = 0.025,
  type = c("OF", "Pocock", "HSD", "power", "user"),
  param = NULL
)
```

## Arguments

- t:

  Information fractions between 0 and 1.

- alpha:

  Total error to spend.

- type:

  Type of spending function: `"OF"`, `"Pocock"`, `"HSD"`, `"power"` or
  `"user"`.

- param:

  Parameter of the spending function (required for `"HSD"`, `"power"`
  and `"user"`).

## Value

Numeric vector of cumulative error spent.

## Details

The available types are

- `"OF"`: Lan-DeMets spending function of O'Brien-Fleming type (Lan and
  DeMets 1983), `2 - 2 pnorm(qnorm(1 - alpha / 2) / sqrt(t))`.

- `"Pocock"`: Lan-DeMets spending function of Pocock type (Lan and
  DeMets 1983), `alpha log(1 + (exp(1) - 1) t)`.

- `"HSD"`: Hwang-Shih-DeCani family (Hwang, Shih and DeCani 1990) with
  parameter `param` (gamma),
  `alpha (1 - exp(-gamma t)) / (1 - exp(-gamma))`, and `alpha t` for
  gamma = 0.

- `"power"`: Kim-DeMets power family with parameter `param` (rho),
  `alpha t^rho` (Kim and DeMets 1987 studied rho = 1, 1.5 and 2).

- `"user"`: cumulative proportions of `alpha` given in `param`, one
  value per element of `t`.

The same functions are used for beta spending, with `alpha` replaced by
the total type II error.

The function is the same as `gs_spend()` of the DesignComplexSurvival
package (version 0.4.0), which has the same author.

## References

Hwang IK, Shih WJ, DeCani JS (1990). Group sequential designs using a
family of type I error probability spending functions. Statistics in
Medicine 9:1439-1445.

Kim K, DeMets DL (1987). Design and analysis of group sequential tests
based on the type I error spending rate function. Biometrika 74:149-154.

Lan KKG, DeMets DL (1983). Discrete sequential boundaries for clinical
trials. Biometrika 70:659-663.

## See also

[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)

## Examples

``` r
gsspend_fast(c(0.5, 0.75, 1), alpha = 0.025, type = "OF")
#> [1] 0.001525323 0.009649325 0.025000000
gsspend_fast(c(0.5, 0.75, 1), alpha = 0.1, type = "HSD", param = -2)
#> [1] 0.02689414 0.05449458 0.10000000
```
