# Check whether a matrix is positive-definite

A matrix is positive-definite (**PD**) when all its eigenvalues are
positive.

## Usage

``` r
is_pd(mat, tol = sqrt(.Machine$double.eps))

is_pd2(mat)
```

## Arguments

- mat:

  A numeric \\n \times n\\
  [`base::matrix()`](https://rdrr.io/r/base/matrix.html).

- tol:

  The threshold that the smallest eigenvalue must exceed for the matrix
  to count as positive-definite. The default is about `1.5e-8`.

## Value

A logical value indicating whether the matrix is positive-definite.

## Details

`is_pd()` checks this directly, with a tolerance. The smallest
eigenvalue must be above `tol`. This is the rule
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) uses, so a
matrix that `is_pd()` accepts is one that
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) treats as
done.

`is_pd2()` is the less strict check, and cheaper for large matrices. It
asks whether a [Cholesky](https://rdrr.io/r/base/chol.html)
decomposition exists, which is true for any PD matrix. It has no
tolerance, so it accepts a matrix whose smallest eigenvalue is positive
but tiny (say `1e-9`), which `is_pd()` rejects with the default `tol`.
Such a matrix is PD on paper but nearly singular, and can cause trouble
when inverted.

## See also

[`base::eigen()`](https://rdrr.io/r/base/eigen.html) and
[`base::chol()`](https://rdrr.io/r/base/chol.html)

Wikipedia entry on
[definitions](https://en.wikipedia.org/wiki/Definite_matrix#Definitions_for_real_matrices)
for real matrices.

Other matrix tools:
[`cor2cov()`](https://tstev.github.io/bendR/reference/cor2cov.md),
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md),
[`plot_matrix()`](https://tstev.github.io/bendR/reference/plot_matrix.md),
[`tidy_matrix()`](https://tstev.github.io/bendR/reference/tidy_matrix.md)

## Examples

``` r
is_pd(V)
#> [1] FALSE
is_pd(V, 1) # unrealistic tolerance
#> [1] FALSE
is_pd2(V)
#> [1] FALSE
```
