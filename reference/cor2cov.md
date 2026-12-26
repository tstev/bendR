# Convert a correlation matrix to a covariance matrix

The inverse of [`stats::cov2cor()`](https://rdrr.io/r/stats/cor.html). A
correlation matrix doesn't contain the variances, so you supply them,
usually the diagonal of the original covariance matrix, `diag(V)`. The
covariance matrix is \$\$V = D^{1/2} R D^{1/2},\$\$ where \\D\\ is the
diagonal matrix of the variances `var`. To bend a covariance matrix
through its correlation matrix, see
[`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md).

## Usage

``` r
cor2cov(mat, var)
```

## Arguments

- mat:

  A numeric correlation matrix.

- var:

  A numeric vector with the variance of each trait, in the same order as
  the rows of `mat`.

## Value

A numeric covariance matrix.

## See also

Other matrix tools:
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md),
[`is_pd()`](https://tstev.github.io/bendR/reference/is_pd.md),
[`plot_matrix()`](https://tstev.github.io/bendR/reference/plot_matrix.md),
[`tidy_matrix()`](https://tstev.github.io/bendR/reference/tidy_matrix.md)

## Examples

``` r
R <- stats::cov2cor(V)
cor2cov(R, diag(V))
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]  100   95   80   40   40
#> [2,]   95  100   95   80   40
#> [3,]   80   95  100   95   80
#> [4,]   40   80   95  100   95
#> [5,]   40   40   80   95  100
```
