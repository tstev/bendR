# Iteration settings for `bend()`

Sets how many iterations
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) runs, the
tolerance for positive-definiteness, and three optional limits: on the
condition number, on the size of correlations and on the digits of the
result. It also sets whether to keep the iteration trace.

## Usage

``` r
bend_control(
  max_iter = 10000L,
  tol = sqrt(.Machine$double.eps),
  max_condition = NULL,
  max_correlation = NULL,
  digits = NULL,
  rounding = NULL,
  trace = TRUE
)
```

## Arguments

- max_iter:

  The maximum number of iterations, a whole number of at least 1.
  Weighted bending can need thousands of iterations, for example with
  standard errors from published estimates (see
  [matrices_ren](https://tstev.github.io/bendR/reference/matrices_ren.md)),
  so the default is high. An iteration of a small matrix takes well
  under a millisecond.

- tol:

  The tolerance for positive-definiteness, as in
  [`is_pd()`](https://tstev.github.io/bendR/reference/is_pd.md). The
  result is positive-definite when all its eigenvalues are above `tol`.

- max_condition:

  `NULL` (the default) for no limit, or a number greater than 1: the
  maximum condition number (largest / smallest eigenvalue) of the
  result. `Inf` also means no limit. See "Choosing max_condition".

- max_correlation:

  `NULL` (the default) for no limit, or a number between 0 and 1: the
  maximum absolute correlation between two variables. See "Maximum
  absolute correlation".

- digits:

  `NULL` (the default) for no rounding, or a whole number of at least 0:
  the number of digits of the result, which is then positive-definite as
  rounded. See "Rounding the result".

- rounding:

  What `digits` counts: `"decimals"` or `"significant"` digits. With
  `NULL` (the default), decimals for a correlation matrix and
  significant digits for a (co)variance matrix. Significant digits need
  `digits` of at least 1 and at most 22. `rounding` is only used
  together with `digits`.

- trace:

  If `TRUE` (the default), keep the iteration trace in the result's
  `trace` element. `FALSE` saves time when it isn't needed.

## Value

An object of class `bendR_control`.

## Choosing max_condition

With `max_condition`,
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) keeps
bending until the matrix is positive-definite and has a condition number
of at most `max_condition`.
[`vignette("condition-number")`](https://tstev.github.io/bendR/articles/condition-number.md)
explains what a suitable limit depends on.

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) can only
reach the limit if the bend method proposes a well-conditioned target.
Weighted bending stops before it reaches the target, so set the method's
floor for a target with a condition number of about half of
`max_condition`, and raise it if
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) reports
`converged = FALSE`.

[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
floors the eigenvalues at `eps`, in the units of the matrix, so its
target has a condition number of about the largest eigenvalue divided by
`eps`. For a (co)variance matrix, choose `eps` around twice the largest
eigenvalue divided by `max_condition`. For a correlation matrix, choose
half that, because the method floors the eigenvalues of a correlation
matrix at `2 * eps`.

[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
floors the eigenvalues at `eps` times the largest eigenvalue of the
input, so its target has a condition number of about `1 / eps`, whatever
the units of the traits. Choose `eps` around `2 / max_condition`. You
don't need to compute an eigenvalue.

[`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md)
has no floor to set. It only changes negative eigenvalues, so it can't
lower the condition number of a matrix that is already
positive-definite. Use a method with a floor, or a larger
`max_condition`.

The condition number of a covariance matrix depends on the units of the
traits; see
[`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md).

## Maximum absolute correlation

With `max_correlation`,
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) caps every
off-diagonal correlation at that absolute value and keeps its sign. With
`max_correlation = 0.8`, 0.9 becomes 0.8 and -0.9 becomes -0.8. Genetic
correlations can be 1 or -1 for very similar traits, so a cap trades
some fidelity for a better-conditioned matrix. It doesn't say that
larger correlations are implausible.

For a (co)variance matrix the limit applies to the implied correlation,
so a covariance \\c\_{ij}\\ is capped at \\\pm\\ `max_correlation`
\\\sqrt{c\_{ii} c\_{jj}}\\. This needs positive variances, so
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) stops with
an error if a variance of the input isn't positive. Capping never
changes the variances.

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) caps the
input before the first iteration and the matrix after every iteration,
so the result always meets the limit, also when the input needs no
bending, and checks positive-definiteness on the capped matrix. If
capping undoes all of a bending step,
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) stops and
reports `converged = FALSE`. Elements that the weights keep fixed are
never capped.

## Rounding the result

A bent matrix is often used with a limited number of digits, for example
in the parameter file of other software. Its smallest eigenvalue is
small, so rounding can make it negative again.

With `digits`,
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) rounds a
copy of the matrix after every iteration and checks
positive-definiteness and `max_condition` on that copy. The result is
the rounded copy, so it is positive-definite exactly as written with
those digits. The iterations continue at full precision, so that the
small steps of weighted bending add up, which takes a few more
iterations.

`rounding` says what `digits` counts:

- `"decimals"`, as in [`round()`](https://rdrr.io/r/base/Round.html),
  gives every element the same absolute precision. This suits a
  correlation matrix.

- `"significant"`, as in
  [`signif()`](https://rdrr.io/r/base/Round.html), gives every element
  the same relative precision, whatever the units of the traits. This
  suits a (co)variance matrix, where a number of decimals that is right
  for a large variance wipes out a small one.

With `rounding = NULL` (the default),
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) rounds a
correlation matrix to decimals and a (co)variance matrix to significant
digits. The result says which it used, in `control$rounding`.

Rounding never helps convergence, so the floor that the bend method puts
under the eigenvalues must be well above what rounding changes. As rules
of thumb:

- For decimals, use a floor of at least `10^-digits`.
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
  with its default `eps = 1e-4` needs `digits = 4` or more, and
  `digits = 2` needs `eps = 0.01` or more.

- For significant digits, use a floor of at least `10^-digits` times the
  largest eigenvalue, which
  [`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
  with `eps = 10^-digits` gives. The absolute floor of
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
  rarely fits. For `V`, with variances of about 100, its default `eps`
  needs 7 significant digits.

If the matrix is positive-definite at full precision but not when
rounded, [`bend()`](https://tstev.github.io/bendR/reference/bend.md)
reports `converged = FALSE` and says which floor to use. All elements
are rounded, including fixed elements and capped correlations, which can
then end slightly above `max_correlation`.

Write the matrix with the same digits, for example with
[`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md).
A matrix derived from the result, such as a (co)variance matrix made
with [`cor2cov()`](https://tstev.github.io/bendR/reference/cor2cov.md),
is another matrix, so check it with
[`is_pd()`](https://tstev.github.io/bendR/reference/is_pd.md) after
rounding.

## See also

Other bending functions:
[`autoplot.bend()`](https://tstev.github.io/bendR/reference/autoplot.bend.md),
[`autoplot.bend_sensitivity()`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md),
[`bend()`](https://tstev.github.io/bendR/reference/bend.md),
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md),
[`summary.bend_sensitivity()`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md),
[`tidy.bend()`](https://tstev.github.io/bendR/reference/tidy.bend.md),
[`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md)

## Examples

``` r
# Stop after at most 1000 iterations, without the iteration trace
bend(
  V,
  method = method_jorjani(),
  weights = weights_hadamard(n = W),
  control = bend_control(max_iter = 1000, trace = FALSE)
)
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 428 iterations
#>   Method                      method_jorjani()
#>   Weights                     weights_hadamard(n = W)
#>   Smallest eigenvalue         -18.5 → 1.21e-06
#>   Condition number            320,000,000
#>   Largest correlation change  0.800 → 0.597  [2, 4]
#>   Largest variance change     100 → 101  [3], +0.7%
#> 
#>       [,1]  [,2]  [,3]  [,4]  [,5]
#> [1,] 100.2  94.5  82.9  43.6  39.2
#> [2,]  94.5 100.6  94.0  60.0  45.8
#> [3,]  82.9  94.0 100.7  84.9  73.1
#> [4,]  43.6  60.0  84.9 100.3  94.2
#> [5,]  39.2  45.8  73.1  94.2 100.2
#> # `summary()` shows all changes, `plot()` draws them

# Keep bending until the condition number is at most 1000; the largest
# eigenvalue of V is about 400, so eps = 2 * 400 / 1000
fit <- bend(
  V,
  method = method_jorjani(eps = 0.8),
  weights = weights_hadamard(n = W),
  control = bend_control(max_condition = 1000)
)
fit
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 111 iterations
#>   Method                      method_jorjani(eps = 0.8)
#>   Weights                     weights_hadamard(n = W)
#>   Smallest eigenvalue         -18.5 → 0.391
#>   Condition number            989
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

# Cap correlations at 0.8 in absolute value
fit <- bend(
  RG,
  method = method_jorjani(),
  control = bend_control(max_correlation = 0.8)
)
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
max(abs(fit$result[upper.tri(fit$result)]))
#> [1] 0.7992936

# A correlation matrix that is positive-definite as written with 2
# decimals. The floor of the bend method must fit the rounding, with eps of
# at least 10^-2
fit <- bend(
  RG,
  method = method_jorjani(eps = 0.01),
  control = bend_control(digits = 2)
)
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
is_pd(round(as.matrix(fit), 2))
#> [1] TRUE

# A (co)variance matrix is rounded to significant digits, which fit a
# floor relative to the largest eigenvalue
fit <- bend(
  V,
  method = method_scaled_clip(eps = 1e-4),
  control = bend_control(digits = 4)
)
fit
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_scaled_clip(eps = 1e-04)
#>   Weights                     weights_none()
#>   Smallest eigenvalue         -18.5 → 0.0107
#>   Condition number            37,415
#>   Largest correlation change  0.800 → 0.695  [2, 4]
#>   Largest variance change     100 → 106  [2], +6.5%
#>   Rounded to                  4 significant digits
#> 
#>       [,1]  [,2]  [,3]  [,4]  [,5]
#> [1,] 103.2  90.8  79.5  44.5  37.1
#> [2,]  90.8 106.5  94.2  74.1  44.5
#> [3,]  79.5  94.2 102.3  94.2  79.5
#> [4,]  44.5  74.1  94.2 106.5  90.8
#> [5,]  37.1  44.5  79.5  90.8 103.2
#> # `summary()` shows all changes, `plot()` draws them
```
