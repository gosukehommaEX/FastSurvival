# Print the States and Transitions of the Data Generation

Prints the states, the transitions of each group with the arguments and
values that give them, and the notes of a
[`statediagram_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/statediagram_fast.md)
object.

## Usage

``` r
# S3 method for class 'statediagram_fast'
print(x, digits = 4, ...)
```

## Arguments

- x:

  An object of class `"statediagram_fast"`.

- digits:

  Number of significant digits of the values.

- ...:

  Not used.

## Value

`x`, invisibly.

## Examples

``` r
print(statediagram_fast(list(n = c(150, 150), h01.median = list(6, 9),
                             h02.median = list(20, 24))))
#> States and transitions of the illness-death model (2 groups)
#> States:
#>  state               name
#>      0         Event-free
#>      1 Intermediate event
#>      2     Terminal event
#> Group 1:
#>  from to   argument value start end              clock
#>     0  1 h01.median     6     0 Inf      randomization
#>     0  2 h02.median    20     0 Inf      randomization
#>     1  2 h02.median    20     0 Inf intermediate event
#> Group 2:
#>  from to   argument value start end              clock
#>     0  1 h01.median     9     0 Inf      randomization
#>     0  2 h02.median    24     0 Inf      randomization
#>     1  2 h02.median    24     0 Inf intermediate event
```
