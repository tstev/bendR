# Reconstruct a matrix from eigenvalues

Rebuilds a symmetric matrix from the eigenvectors of an
eigen-decomposition and a new set of eigenvalues, \\U
\mathrm{diag}(values) U'\\. A building block for bend methods; see
[`new_bend_method()`](https://tstev.github.io/bendR/reference/new_bend_method.md).
The result is positive-definite only if all `values` are positive.

## Usage

``` r
reconstruct(eig, values)
```

## Arguments

- eig:

  An eigen-decomposition, as returned by
  [`eigen()`](https://rdrr.io/r/base/eigen.html).

- values:

  New eigenvalues: a numeric vector of finite values, one per
  eigenvector in `eig`.

## Value

A numeric matrix, symmetric up to rounding error;
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) symmetrises
it.

## See also

Other extending bendR:
[`bendR-conditions`](https://tstev.github.io/bendR/reference/bendR-conditions.md),
[`bendR-extending`](https://tstev.github.io/bendR/reference/bendR-extending.md),
[`new_bend_method()`](https://tstev.github.io/bendR/reference/new_bend_method.md),
[`new_fill_method()`](https://tstev.github.io/bendR/reference/new_fill_method.md),
[`new_weight_method()`](https://tstev.github.io/bendR/reference/new_weight_method.md)

## Examples

``` r
eig <- eigen(V, symmetric = TRUE)
reconstruct(eig, pmax(eig$values, 1e-4))
#>           [,1]      [,2]      [,3]      [,4]      [,5]
#> [1,] 103.16918  90.83313  79.47122  44.53731  37.07254
#> [2,]  90.83313 106.49734  94.18961  74.07039  44.53731
#> [3,]  79.47122  94.18961 102.31355  94.18961  79.47122
#> [4,]  44.53731  74.07039  94.18961 106.49734  90.83313
#> [5,]  37.07254  44.53731  79.47122  90.83313 103.16918
```
