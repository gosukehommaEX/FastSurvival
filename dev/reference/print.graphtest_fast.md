# Print the Results of a Graphical Multiple Testing Procedure

Prints the probabilities of rejecting each hypothesis, at least one and
all of them, and of stopping for futility, estimated by
[`graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md),
with their Monte Carlo standard errors.

## Usage

``` r
# S3 method for class 'graphtest_fast'
print(x, digits = 4, ...)
```

## Arguments

- x:

  An object of class `"graphtest_fast"`.

- digits:

  Number of significant digits.

- ...:

  Not used.

## Value

`x`, invisibly.

## Examples

``` r
z <- data.frame(sim = 1:4, look = 1, cutoff = 1,
                logrank.z = c(-2.5, -1.0, -2.3, 0.5))
g <- graph_fast(c(H1 = 0.5, H2 = 0.5), matrix(c(0, 1, 1, 0), 2))
print(graphtest_fast(list(H1 = z, H2 = z), g, info.frac = 1))
#> Graphical procedure applied to 4 simulated trials (alpha 0.025, current looks only)
#>  quantity probability   se
#>        H1         0.5 0.25
#>        H2         0.5 0.25
#>       any         0.5 0.25
#>       all         0.5 0.25
#>  futility         0.0 0.00
#> Bounds computed at 3 levels
```
