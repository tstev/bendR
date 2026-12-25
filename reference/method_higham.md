# Higham's nearest correlation matrix

Finds the nearest correlation matrix with all eigenvalues at least
`eps`, nearest in the Frobenius norm, with the alternating projections
of Higham (2002) , extended with the floor `eps`. Unlike the other bend
methods, it doesn't stop at the first positive-definite matrix but runs
until the matrix no longer changes, because only then is it the nearest
one.

## Usage

``` r
method_higham(eps = 1e-04, conv_tol = 1e-08)
```

## Arguments

- eps:

  The floor for the eigenvalues of the result on the correlation scale,
  a number between 0 and 1. It must be above `bend_control(tol = )`, or
  the result isn't positive-definite by the rule of
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md).

- conv_tol:

  The convergence tolerance. Bending stops when no element of the
  matrix, on the correlation scale, changes by more than `conv_tol` in
  an iteration. A positive number of at most 1. A looser tolerance suits
  estimates with few accurate digits; see "Stopping rule".

## Value

An object of class `bendR_method`.

## Details

Use it when the bent matrix should stay as close as possible to the
estimates. It changes the matrix less than
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
but needs more iterations. It can't be weighted, so use it with the
default `weights = weights_none()`.

## Algorithm

The result lies in two sets of matrices, those with all eigenvalues at
least `eps` and those with a unit diagonal. Each iteration projects the
current matrix onto the first set, by flooring its eigenvalues at `eps`,
and the result onto the second, by setting its diagonal to 1.
Alternating projections alone end at some matrix in both sets, not the
nearest one. Dykstra's correction makes them end at the nearest. Before
each floor, it undoes the change made by the previous floor. With
\\Y_0\\ the input and \\\Delta S_0 = 0\\, iteration \\k\\ computes

\$\$R_k = Y\_{k-1} - \Delta S\_{k-1}, \quad X_k = P_S(R_k), \quad \Delta
S_k = X_k - R_k, \quad Y_k = P_U(X_k),\$\$

where \\P_S\\ floors the eigenvalues and \\P_U\\ sets the diagonal to 1.
One iteration of
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) is one
iteration of the algorithm. The correction \\\Delta S\\ can't be
recomputed from the matrix, because setting the diagonal to 1 mixes it
away, so it is the state of the method; see
[`new_bend_method()`](https://tstev.github.io/bendR/reference/new_bend_method.md).

In Higham (2002) the first set is the positive semidefinite matrices,
with eigenvalues of at least 0, so the result is the nearest correlation
matrix that is positive semidefinite. It can be singular. The floor
`eps` is an extension that makes the result positive-definite. The
matrices with all eigenvalues at least `eps` are still a closed convex
set, so the iterations still converge to the nearest matrix in both
sets. As `eps` goes to 0, the result approaches that of Higham.

Setting the diagonal to 1 is a projection, unlike rescaling to a unit
diagonal. With rescaling instead the iterations would converge to a
matrix as far from the input as that of
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md).
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) rescales a
correlation matrix after every update, but the targets of this method
already have a unit diagonal, which the rescaling leaves as it is.

## Stopping rule

Each iteration returns a matrix with a unit diagonal, which becomes
positive-definite after a few iterations, well before it is the nearest
matrix. The method therefore tells
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) that it is
done only when no element changes by more than `conv_tol` in an
iteration. [`bend()`](https://tstev.github.io/bendR/reference/bend.md)
stops when the method is done and the result is positive-definite and
meets `bend_control(max_condition = )`. At convergence the smallest
eigenvalue is `eps`, so the result is well-conditioned for a large
enough `eps`.

Higham (2002) tests convergence with the relative change of the iterates
in the infinity norm, the largest row sum of the absolute values.
`conv_tol` is the absolute change of the largest element instead, which
for a correlation matrix differs from the relative change in the
infinity norm by at most a factor of the number of traits. The default
`1e-8` is the tolerance of the first example in the paper. For estimates
accurate to only 2 or 3 significant digits the paper uses `1e-4`, since
a tighter tolerance only adds iterations that the data can't support.
Convergence is linear, so each factor of 10 in `conv_tol` costs about
the same number of iterations.

Like every bend method, it returns an input that is already
positive-definite unchanged, even when its smallest eigenvalue is below
`eps`. To floor such an input at `eps`, also set
`bend_control(max_condition = )`, for example to `2 * nrow(mat) / eps`.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) then runs
the method until the condition number meets it.

Capping with `bend_control(max_correlation = )` or rounding with
`bend_control(digits = )` changes the matrix between the projections, so
the result is then no longer exactly the nearest matrix.

## Covariance matrices

A (co)variance matrix is bent on its correlation scale, and its
variances are kept exactly. The result is the nearest matrix with the
same variances, measured as the Frobenius distance of the correlations,
and its correlation matrix has all eigenvalues at least `eps`. Measuring
a trait in other units doesn't change how the matrix is bent, so
`bend(100 * mat)` gives 100 times `bend(mat)`. The variances must be
positive.

Other bend methods change the variances too, and the distance in
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md)
is that of the covariances, so another method can give a (co)variance
matrix with a smaller distance there.

## Weights

The algorithm needs each iteration to move the matrix fully to the
projection, because Dykstra's correction assumes it.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) therefore
stops with an error when the method is combined with weights that move
some elements only part of the way, such as
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md).
A weighted version of the algorithm (Higham 2002) changes the
projections themselves and is a different method.

## References

Higham NJ (2002). “Computing the Nearest Correlation Matrix—A Problem
from Finance.” *IMA Journal of Numerical Analysis*, **22**(3), 329–343.
[doi:10.1093/imanum/22.3.329](https://doi.org/10.1093/imanum/22.3.329) .

## See also

Other bend methods:
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md),
[`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md)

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
