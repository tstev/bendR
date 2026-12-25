# Fill missing elements with the mean of the known correlations

Fills each missing element with the mean of the known off-diagonal
correlations, either of the whole matrix or, with `groups`, of the same
pair of trait groups.

## Usage

``` r
fill_mean(groups = NULL)
```

## Arguments

- groups:

  `NULL` (the default) for the mean of the whole matrix, or a vector
  with the group of each trait, in the order of the rows of the matrix.
  A named vector is matched to the row names of the matrix when it has
  them.

## Value

An object of class `bendR_fill`.

## Details

With `groups`, a missing correlation between a trait of group A and a
trait of group B is filled with the mean of the known correlations
between traits of A and traits of B, and one between two traits of A
with the mean of the known correlations within A. When a pair of groups
has no known correlation, the mean of the whole matrix is used.

The mean ignores what the known correlations say about a missing one
(see
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md)).
Wrap the method in
[`fill_within_bounds()`](https://tstev.github.io/bendR/reference/fill_within_bounds.md)
to move a fill to the nearest value they allow, or use
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md),
which fills from those bounds.

## See also

Other fill methods:
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`fill_none()`](https://tstev.github.io/bendR/reference/fill_none.md),
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md),
[`fill_value()`](https://tstev.github.io/bendR/reference/fill_value.md),
[`fill_within_bounds()`](https://tstev.github.io/bendR/reference/fill_within_bounds.md)

## Examples

``` r
RG_gaps <- RG
RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA

# The mean of all known correlations
filled <- fill_missing(RG_gaps, fill = fill_mean())
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with `fill_mean()`.
filled["MAS", "MY305"]
#> [1] 0.1872222

# The mean of the known correlations between disease and milk production
# traits
groups <- stats::setNames(ren_traits$group, ren_traits$trait)
filled <- fill_missing(RG_gaps, fill = fill_mean(groups = groups))
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with `fill_mean(groups = groups)`.
filled["MAS", "MY305"]
#> [1] 0.05625

bend(RG_gaps, method_jorjani(), fill = fill_mean(groups = groups))
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with `fill_mean(groups = groups)`.
#> <bend> 14x14 correlation matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_jorjani()
#>   Weights                     weights_none()
#>   Fill                        fill_mean(groups = groups), 1 element filled
#>   Smallest eigenvalue         -0.508 → 0.000173
#>   Condition number            25,254
#>   Largest correlation change  0.970 → 0.773  [FSTC, CI]
#> 
#>           MAS    MET     KET   MY305   PY305   FY305    ASCS   ADSCC
#> MAS    1.0000 0.4140  0.1552  0.0932  0.0491 -0.0370  0.7569  0.6298
#> MET    0.4140 1.0000  0.3453  0.1738  0.1405  0.0371  0.1978  0.1905
#> KET    0.1552 0.3453  1.0000  0.0169  0.0246  0.0519  0.0902 -0.0565
#> MY305  0.0932 0.1738  0.0169  1.0000  0.8299  0.6294 -0.0487  0.0839
#> PY305  0.0491 0.1405  0.0246  0.8299  1.0000  0.8117 -0.0717  0.0613
#> FY305 -0.0370 0.0371  0.0519  0.6294  0.8117  1.0000 -0.1089 -0.0129
#> ASCS   0.7569 0.1978  0.0902 -0.0487 -0.0717 -0.1089  1.0000  0.8643
#> ADSCC  0.6298 0.1905 -0.0565  0.0839  0.0613 -0.0129  0.8643  1.0000
#> # 6 more traits: APROPER, AFATPER, CTFS, FSTC, NUMS, CI
#> # `as.matrix()` gives the whole matrix
#> # `summary()` shows all changes, `plot()` draws them
```
