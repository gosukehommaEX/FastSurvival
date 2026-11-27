# Print the Graph of a Graphical Multiple Testing Procedure

Prints the initial weights and the transition matrix of a
[`graph_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graph_fast.md)
object.

## Usage

``` r
# S3 method for class 'graph_fast'
print(x, digits = 4, ...)
```

## Arguments

- x:

  An object of class `"graph_fast"`.

- digits:

  Number of significant digits.

- ...:

  Not used.

## Value

`x`, invisibly.

## Examples

``` r
print(graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2)))
#> Graph of 2 hypotheses (total initial weight 1)
#> Initial weights:
#> PFS  OS 
#> 0.8 0.2 
#> Transition matrix:
#>     PFS OS
#> PFS   0  1
#> OS    1  0
```
