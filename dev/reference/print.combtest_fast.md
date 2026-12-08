# Print the Results of a Closed Combination Test

Prints the probabilities of rejecting each hypothesis, at least one and
all of them, estimated by
[`combtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md),
with their Monte Carlo standard errors, after the combination test, the
intersection test, the weights, the information fractions, and the
bounds (the critical values for the Fisher combination test).

## Usage

``` r
# S3 method for class 'combtest_fast'
print(x, digits = 4, ...)
```

## Arguments

- x:

  An object of class `"combtest_fast"`.

- digits:

  Number of significant digits.

- ...:

  Not used.

## Value

`x`, invisibly.

## Examples

``` r
z <- data.frame(sim = rep(1:4, each = 2), look = rep(1:2, 4),
                logrank.z = c(-2.9, -3.1, -1.0, -2.4, 0.3, -0.2, -1.8, -2.6))
print(combtest_fast(list(H1 = z, H2 = z), bounds = c(2.8, 2.0),
                    weights = c(1, 1), increments = FALSE))
#> Closed inverse normal combination test (bonferroni intersection tests) applied to 4 simulated trials with 2 looks
#> Weights: 1, 1
#> Information fractions: 0.5, 1.0
#> Bounds: 2.8, 2.0
#>  quantity probability   se
#>        H1         0.5 0.25
#>        H2         0.5 0.25
#>       any         0.5 0.25
#>       all         0.5 0.25
```
