# A symmetric matrix as a data frame

Gives one row per pair of traits, for filtering, tables and your own
plots. Every pair occurs once, because the two triangles of a symmetric
matrix are the same.

## Usage

``` r
tidy_matrix(x, diag = TRUE)
```

## Arguments

- x:

  A symmetric numeric matrix. It may contain `NA`.

- diag:

  If `TRUE`, the default, include the diagonal.

## Value

A data frame with the columns `row`, `col` and `value`, in the order of
the matrix. `row` and `col` are factors with their levels in that order
too, so that a plot keeps it. Without row and column names they are the
row and column numbers.

## See also

[`tidy()`](https://tstev.github.io/bendR/reference/tidy.bend.md) for the
result of [`bend()`](https://tstev.github.io/bendR/reference/bend.md),
with the values before and after bending.

Other matrix tools:
[`cor2cov()`](https://tstev.github.io/bendR/reference/cor2cov.md),
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md),
[`is_pd()`](https://tstev.github.io/bendR/reference/is_pd.md),
[`plot_matrix()`](https://tstev.github.io/bendR/reference/plot_matrix.md)

## Examples

``` r
tidy_matrix(V)
#>    row col value
#> 1    1   1   100
#> 2    1   2    95
#> 3    1   3    80
#> 4    1   4    40
#> 5    1   5    40
#> 6    2   2   100
#> 7    2   3    95
#> 8    2   4    80
#> 9    2   5    40
#> 10   3   3   100
#> 11   3   4    95
#> 12   3   5    80
#> 13   4   4   100
#> 14   4   5    95
#> 15   5   5   100

# The strongest genetic correlations
rg <- tidy_matrix(RG, diag = FALSE)
head(rg[order(-abs(rg$value)), ])
#>      row   col value
#> 90  FSTC    CI  0.97
#> 64  ASCS ADSCC  0.94
#> 89  FSTC  NUMS  0.94
#> 37 MY305 PY305  0.91
#> 47 PY305 FY305  0.83
#> 6    MAS  ASCS  0.78
```
