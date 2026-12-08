# Print a Design Solved by Simulation

Prints the solution of
[`size_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/size_fast.md)
with its interval from the Monte Carlo error, the power of the target
and the design at the solution (sample size, end of accrual, final
number of events, follow-up), the looks, the futility bounds by beta
spending (when there are any) and the probabilities of rejection.

## Usage

``` r
# S3 method for class 'size_fast'
print(x, digits = 4, ...)
```

## Arguments

- x:

  An object of class `"size_fast"`.

- digits:

  Number of significant digits.

- ...:

  Not used.

## Value

`x`, invisibly.

## Examples

``` r
gen <- list(nsim = 500, n = c(100, 100), a.time = c(0, 10), a.rate = 20,
            e.median = list(12, 12 / 0.6), seed = 1)
res <- size_fast(gen, looks = list(fraction = 1), power = 0.8)
print(res)
#> Design solved by simulation for the final number of events (500 simulated trials)
#> Solution: 129 (95% interval from the Monte Carlo error: 119 to 136)
#> Power for H1: 0.806 (target 0.8, standard error 0.01768)
#> Sample size: 100 + 100; end of accrual: 10; final number of events: 129; follow-up: -
#> Looks:
#>  look events time cutoff.mean reached n.event.H1
#>     1    129   NA       28.21       1        129
#> Probabilities:
#>  quantity probability      se
#>        H1       0.806 0.01768
#>       any       0.806 0.01768
#>       all       0.806 0.01768
#>  futility       0.000 0.00000
```
