# Scaled clip: a floor relative to the largest eigenvalue

Floors the eigenvalues at `eps` times the largest eigenvalue of the
input matrix and reconstructs the matrix. The floor follows the scale of
the matrix as a whole, and the target of each step has a condition
number of at most `1 / eps`.

## Usage

``` r
method_scaled_clip(eps = 0.001)
```

## Arguments

- eps:

  The floor as a fraction of the largest eigenvalue of the input, a
  number between 0 and 1. The default `1e-3` gives a target with a
  condition number of at most 1000.

## Value

An object of class `bendR_method`.

## Details

Use it when you want a well-conditioned result, or when the result is
rounded to significant digits (see "Rounding the result" in
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md)).
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
is the published method, with a floor in the units of the matrix. If the
variances of the traits differ a lot, see "Traits on different scales"
first.

## Traits on different scales

Because the floor is relative, bending `100 * mat` gives 100 times the
result of bending `mat`. This holds for the matrix as a whole, but not
for the units of a single trait. All traits share one floor, and in a
(co)variance matrix the largest eigenvalue is at least as large as the
largest variance. One trait with a large variance therefore raises the
floor for every trait. If the floor isn't small compared with the
variances of the other traits, bending inflates those variances and
changes their correlations a lot.

For such a matrix, bend the correlation matrix and put the variances
back with
[`cor2cov()`](https://tstev.github.io/bendR/reference/cor2cov.md). That
keeps the variances, and the units of the traits don't matter.
[`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md)
compares the two routes.

## Condition number

Every eigenvalue of the target is at least `eps` times the largest
eigenvalue of the input, so an unweighted bend has a condition number of
at most about `1 / eps`. For a correlation matrix, rescaling to a unit
diagonal can put it slightly above `1 / eps`.

Weighted bending stops at the first positive-definite matrix, before it
reaches the target, so its result can have a much larger condition
number. To bound it, combine the method with
`bend_control(max_condition = )`.

`method_scaled_clip()` floors the eigenvalues at `eps` times the largest
eigenvalue of the input, so its target has a condition number of about
`1 / eps`, whatever the units of the traits. Choose `eps` around
`2 / max_condition`. You don't need to compute an eigenvalue.

## Algorithm

The algorithm, for readers who want the details.

Before the first iteration the floor is computed once, as \\f =
\varepsilon \lambda\_{\max}\\, where \\\lambda\_{\max}\\ is the largest
eigenvalue of the input. Each iteration then decomposes the current
matrix, \\M = U D U'\\, replaces every eigenvalue \\d_i\\ by \\\max(d_i,
f)\\, and reconstructs the target from them. For a correlation matrix,
the updated matrix is rescaled to a unit diagonal after each iteration.

The floor comes from the input and not from the matrix of each
iteration, so the whole run has one target and the result follows from
the input and `eps` alone. The input needs a positive eigenvalue.

Unlike
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
the floor is the same for both matrix types. There is no factor 2 and no
rescaling of the eigenvalues to keep the trace of a correlation matrix.
`eps` then means the same for a (co)variance and a correlation matrix.

## See also

Other bend methods:
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md),
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
[`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md),
[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)

## Examples

``` r
fit <- bend(V, method = method_scaled_clip(), type = "V")
summary(fit)$condition
#> before  after 
#>     NA   1000 

# A condition number of at most 1000, also with weights
bend(
  V,
  method = method_scaled_clip(eps = 2e-3),
  weights = weights_hadamard(n = W),
  control = bend_control(max_condition = 1000),
  type = "V"
)
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 111 iterations
#>   Method                      method_scaled_clip(eps = 0.002)
#>   Weights                     weights_hadamard(n = W)
#>   Smallest eigenvalue         -18.5 → 0.391
#>   Condition number            992
#>   Largest correlation change  0.800 → 0.593  [2, 4]
#>   Largest variance change     100 → 101  [3], +0.7%
#> 
#>       [,1]  [,2]  [,3]  [,4]  [,5]
#> [1,] 100.2  94.5  83.2  43.8  39.1
#> [2,]  94.5 100.7  93.9  59.6  46.2
#> [3,]  83.2  93.9 100.7  84.0  72.9
#> [4,]  43.8  59.6  84.0 100.3  94.2
#> [5,]  39.1  46.2  72.9  94.2 100.2
#> # `summary()` shows all changes, `plot()` draws them
```
