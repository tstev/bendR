# Higham's nearest correlation matrix

Finds the nearest correlation matrix with all eigenvalues at least
`eps`, nearest in the Frobenius norm, with the alternating projections
of Higham (2002) . Unlike most bend methods, it doesn't stop at the
first positive-definite matrix but runs until the matrix no longer
changes, because only then is it the nearest one.

## Usage

``` r
method_higham(eps = 1e-04, conv_tol = 1e-08)
```

## Arguments

- eps:

  The floor for the eigenvalues of the result on the correlation scale,
  a number between 0 and 1. It must be above `bend_control(tol = )`.

- conv_tol:

  The convergence tolerance, a number between 0 and 1. The method is
  done when no correlation changes by more than `conv_tol` in an
  iteration. See "Stopping rule".

## Value

An object of class `bendR_method`.

## Details

Use it when the bent matrix should stay as close as possible to the
estimates. It changes the matrix less than
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
but needs more iterations. It can't be combined with `weights`.
[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
finds the nearest matrix with standard errors.

## Covariance matrices

A (co)variance matrix is bent on its correlation scale and keeps its
variances exactly, so the units of the traits don't matter. The result
is the matrix with the same variances and the nearest correlations. The
variances must be positive.

The distance in
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md)
is that of the covariances, so a method that changes the variances can
have a smaller distance there.

## Stopping rule

The matrix is positive-definite after a few iterations, well before it
is the nearest one.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) therefore
goes on until no correlation changes by more than `conv_tol`. The
smallest eigenvalue is then `eps`.

Each factor of 10 in `conv_tol` costs about the same number of
iterations. The default `1e-8` is the tolerance of the first example in
Higham (2002) . For estimates accurate to only 2 or 3 significant digits
the paper uses `1e-4`.

Like every bend method, it returns an input that is already
positive-definite unchanged, even when its smallest eigenvalue is below
`eps`. To floor such an input, also set
`bend_control(max_condition = )`, for example to `2 * nrow(mat) / eps`.

Capping with `bend_control(max_correlation = )` or rounding with
`bend_control(digits = )` changes the matrix between the projections, so
the result is then no longer exactly the nearest matrix.

## Algorithm

The result lies in two sets of matrices, those with all eigenvalues at
least `eps` and those with a unit diagonal. Each iteration projects the
matrix onto the first set, by flooring its eigenvalues, and the result
onto the second, by setting its diagonal to 1. These projections alone
end at some matrix in both sets. Dykstra's correction makes them end at
the nearest one, by undoing the change of the previous floor before each
new one. With \\Y_0\\ the input and \\\Delta S_0 = 0\\, iteration \\k\\
computes

\$\$R_k = Y\_{k-1} - \Delta S\_{k-1}, \quad X_k = P_S(R_k), \quad \Delta
S_k = X_k - R_k, \quad Y_k = P_U(X_k),\$\$

where \\P_S\\ floors the eigenvalues and \\P_U\\ sets the diagonal to 1.
The correction needs every element to move fully, so weights can't be
used.

In Higham (2002) the eigenvalues are floored at 0, so the result can be
singular. The floor `eps` is an extension that makes it
positive-definite. As `eps` goes to 0, the result approaches that of
Higham. Higham (2002) also tests convergence with the relative change of
the matrix in the infinity norm, instead of the largest change of a
correlation.

## References

Higham NJ (2002). “Computing the Nearest Correlation Matrix—A Problem
from Finance.” *IMA Journal of Numerical Analysis*, **22**(3), 329–343.
[doi:10.1093/imanum/22.3.329](https://doi.org/10.1093/imanum/22.3.329) .

## See also

Other bend methods:
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md),
[`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md),
[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)

## Examples

``` r
fit <- bend(RG, method = method_higham())
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
fit$iterations
#> [1] 28

# Higham's method changes the matrix less than Jorjani's
summary(fit)$distance
#>     total  relative  spectral 
#> 0.6599525 0.1053122 0.5352040 
summary(bend(RG, method_jorjani()))$distance
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#>     total  relative  spectral 
#> 0.7167593 0.1143772 0.5295993 

# A covariance matrix keeps its variances
fit <- bend(V, method = method_higham())
all.equal(diag(fit$result), diag(V))
#> [1] TRUE
```
