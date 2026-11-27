# Graph of a Graphical Multiple Testing Procedure

Defines the initial weights and the transition matrix of a
Bonferroni-based graphical multiple testing procedure (Bretz et al.
2009), for
[`graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md).
The hypotheses are, for example, the comparisons of several endpoints
(progression-free and overall survival), of several experimental arms
with a common control, or of several populations.

## Usage

``` r
graph_fast(weights, transition = NULL, names = NULL)
```

## Arguments

- weights:

  Initial weights: nonnegative numbers that add up to at most 1, one per
  hypothesis. A hypothesis with weight 0 is tested only after it has
  received a level from a rejected hypothesis.

- transition:

  Transition matrix: an `m` by `m` matrix with entries between 0 and 1,
  a zero diagonal and row sums of at most 1, where row `i` gives the
  fractions of the level of `H_i` passed on to the other hypotheses when
  `H_i` is rejected. It may be omitted for one hypothesis.

- names:

  Names of the hypotheses. Defaults to the names of `weights`, or to
  `H1`, `H2`, and so on.

## Value

An object of class `"graph_fast"`: a list with the named vector
`weights` and the matrix `transition` with the names of the hypotheses
as row and column names.

## Details

Hypothesis `H_i` starts with the local level `alpha * w_i`. When it is
rejected, the fraction `g_ij` of its level is passed on to `H_j`, and
the transition matrix is updated (Bretz et al. 2009, Algorithm 1). Many
common procedures are special cases: Bonferroni (`transition` zero),
Holm (`g_ij = 1 / (m - 1)`), the fixed sequence (weight 1 on the first
hypothesis and `g_{i,i+1} = 1`), fallback and gatekeeping procedures,
and the Bonferroni procedure with recycling of the level between two
endpoints of `ms_test(mtp = "bonferroni", transition = c(g12, g21))` in
the DesignComplexSurvival package
(`transition = matrix(c(0, g21, g12, 0), 2)`).

## References

Bretz F, Maurer W, Brannath W, Posch M (2009). A graphical approach to
sequentially rejective multiple test procedures. Statistics in Medicine
28:586-604.

## See also

[`graphtest_fast`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md)

## Examples

``` r
# PFS and OS with weights 0.8 and 0.2 and full recycling
graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2))
#> Graph of 2 hypotheses (total initial weight 1)
#> Initial weights:
#> PFS  OS 
#> 0.8 0.2 
#> Transition matrix:
#>     PFS OS
#> PFS   0  1
#> OS    1  0

# Two experimental arms on PFS and OS: each OS hypothesis is tested after
# the PFS hypothesis of its arm, and the level of a rejected OS hypothesis
# goes to the PFS hypothesis of the other arm
graph_fast(c(0.5, 0.5, 0, 0),
           rbind(c(0, 0, 1, 0), c(0, 0, 0, 1), c(0, 1, 0, 0), c(1, 0, 0, 0)),
           names = c("PFS_A", "PFS_B", "OS_A", "OS_B"))
#> Graph of 4 hypotheses (total initial weight 1)
#> Initial weights:
#> PFS_A PFS_B  OS_A  OS_B 
#>   0.5   0.5   0.0   0.0 
#> Transition matrix:
#>       PFS_A PFS_B OS_A OS_B
#> PFS_A     0     0    1    0
#> PFS_B     0     0    0    1
#> OS_A      0     1    0    0
#> OS_B      1     0    0    0
```
