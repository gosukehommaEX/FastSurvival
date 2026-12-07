# Print Arguments of simdata_fast()

Prints the arguments of
[`simdata_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
given by
[`pfsos_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pfsos_fast.md),
[`pwexp_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pwexp_fast.md)
or
[`dropout_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/dropout_fast.md),
and their details for each group (and subgroup cell).

## Usage

``` r
# S3 method for class 'simargs_fast'
print(x, digits = 4, ...)
```

## Arguments

- x:

  An object of class `"simargs_fast"`.

- digits:

  Number of significant digits.

- ...:

  Further arguments passed to
  [`print.data.frame()`](https://rdrr.io/r/base/print.dataframe.html).

## Value

`x`, invisibly.

## Examples

``` r
print(pfsos_fast(median.pfs = 4, median.os = 12))
#> Arguments of simdata_fast() from pfsos_fast(model = "fleischer")
#>   h01.hazard = 0.1155
#>   h02.hazard = 0.05776
#> 
#>  median.pfs median.os    h01     h02     h12   corr prob.progression
#>           4        12 0.1155 0.05776 0.05776 0.3333           0.6667
```
