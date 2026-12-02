# Print Group Sequential Bounds

Prints the bounds of
[`gsbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
or
[`simbound_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simbound_fast.md)
with a line that says how they were obtained.

## Usage

``` r
# S3 method for class 'gsbound_fast'
print(x, digits = 4, ...)
```

## Arguments

- x:

  An object of class `"gsbound_fast"`.

- digits:

  Number of significant digits.

- ...:

  Further arguments passed to
  [`print.data.frame()`](https://rdrr.io/r/base/print.dataframe.html).

## Value

`x`, invisibly.

## Examples

``` r
print(gsbound_fast(c(0.5, 0.75, 1)))
#> Group sequential bounds with 3 looks, by the normal approximation
#>  look info.frac alpha.spent beta.spent upper lower nominal.p
#>     1      0.50    0.001525         NA 2.963  -Inf  0.001525
#>     2      0.75    0.009649         NA 2.359  -Inf  0.009162
#>     3      1.00    0.025000         NA 2.014 2.014  0.022000
```
