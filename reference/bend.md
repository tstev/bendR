# Bend a matrix to positive-definiteness

Turns a symmetric (co)variance or correlation matrix that isn't
positive-definite into one that is, changing it as little as possible.
Give `weights`, such as
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md),
to let less reliable elements change more. Use
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md)
or [plot()](https://tstev.github.io/bendR/reference/autoplot.bend.md) to
see how much the matrix changed.

## Usage

``` r
bend(
  mat,
  method,
  weights = weights_none(),
  fill = fill_none(),
  type = NULL,
  control = bend_control()
)
```

## Arguments

- mat:

  A symmetric numeric matrix (covariance or correlation). It can have
  `NA` at missing off-diagonal elements if you choose a fill method with
  `fill`.

- method:

  A bend method, created by a `method_*()` function, such as
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
  or
  [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md),
  or by
  [`new_bend_method()`](https://tstev.github.io/bendR/reference/new_bend_method.md).
  There is no default, because the methods suit different matrices.
  [`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md)
  compares them.

- weights:

  A weight method that decides how far each element moves towards the
  target in each iteration:
  [`weights_none()`](https://tstev.github.io/bendR/reference/weights_none.md)
  (the default, unweighted bending),
  [`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)
  or one created by
  [`new_weight_method()`](https://tstev.github.io/bendR/reference/new_weight_method.md).
  See
  [`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)
  for how the multipliers work.

- fill:

  A fill method that proposes a value for each missing element (`NA`) of
  `mat` before bending:
  [`fill_none()`](https://tstev.github.io/bendR/reference/fill_none.md)
  (the default, which doesn't accept missing elements),
  [`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md),
  [`fill_mean()`](https://tstev.github.io/bendR/reference/fill_mean.md),
  [`fill_value()`](https://tstev.github.io/bendR/reference/fill_value.md)
  or one created by
  [`new_fill_method()`](https://tstev.github.io/bendR/reference/new_fill_method.md).
  See "Missing elements".

- type:

  `"V"` for a (co)variance matrix or `"R"` for a correlation matrix,
  which keeps its unit diagonal. With `"R"`, estimates outside \[-1, 1\]
  are allowed and bent back into range with a warning; with `NULL` (the
  default), the type is detected.

- control:

  Iteration settings, created by
  [`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md).

## Value

An object of class `bend`: a list with

- `result`: the bent matrix (also available with
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html)), rounded if
  `bend_control(digits = )` is set.

- `input`: the input matrix, `mat`, as given.

- `missing`: a logical matrix that is `TRUE` at the missing elements of
  `mat`, or `NULL` when it has none.

- `fixed`: a logical matrix that is `TRUE` at the off-diagonal elements
  with a multiplier of 0, which bending didn't change. `NULL` when there
  are none, or when the multipliers are unknown (with a custom
  [`update()`](https://rdrr.io/r/stats/update.html)).

- `filled`: `mat` with its missing elements filled by the fill method,
  the matrix that bending started from, or `NULL` when `mat` has no
  missing elements.

- `iterations`: the number of iterations performed.

- `positive_definite`: whether all eigenvalues of `result` are above
  `bend_control(tol = )`, the rule of
  [`is_pd()`](https://tstev.github.io/bendR/reference/is_pd.md).

- `converged`: whether `result` is positive-definite and, with
  `max_condition`, has a condition number of at most that limit. A bend
  method that runs to convergence, such as
  [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md),
  must also have converged. Without `max_condition` or such a method it
  equals `positive_definite`; see
  [`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md).

- `type`: the matrix type used, `"V"` or `"R"`.

- `method`, `weights`, `fill`: the calls that created the bend, weight
  and fill methods, such as
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md).

- `control`: the settings used, from
  [`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md).
  With `digits`, its `rounding` is the one that was used, also when you
  left the choice to `bend()`.

- `eigenvalues`: a list with `before` and `after`, the eigenvalues of
  `mat` (or of `filled` when `mat` has missing elements) and of
  `result`. `before` is taken before capping with
  `bend_control(max_correlation = )` and rounding with
  `bend_control(digits = )`.

- `trace`: unless `bend_control(trace = FALSE)`, a data frame with one
  row per iteration; see "Iteration trace". `NULL` otherwise.

## Details

`bend()` repeats a bend method until the matrix is positive-definite, or
until it reaches the maximum number of iterations.
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md)
sets the limits, and can also ask for a well-conditioned result. A
method such as
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
can ask to go on until it has converged. Rounding can undo a bend, so if
you use the result with a limited number of digits, set
`bend_control(digits = )`.

With `type = NULL`, a matrix with a unit diagonal and all values in
\[-1, 1\] is treated as a correlation matrix and anything else as a
(co)variance matrix. `bend()` says so when it detects a correlation
matrix; pass `type` to skip the message.

Bending a (co)variance matrix can change the variances as well as the
correlations.
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
keeps the variances, and so does a multiplier of 0 on the diagonal in
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md).
[`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md)
shows these and other ways to keep them.

## Missing elements

By default `bend()` stops when `mat` has `NA`. With a fill method in
`fill`, it fills the missing elements once, before the first iteration,
and then bends the filled values like any other element.
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)
lets you choose how freely they move, and
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md)
describes the fill methods.

A filled value is an assumption, not an estimate. Report which elements
were filled and how.

The result keeps the stages apart. `input` is the matrix as given,
`filled` the matrix after filling and `result` the bent matrix, with
`missing` marking the filled elements. The distances of the iteration
trace and of
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md)
are measured from `filled` over the known elements only, so they say how
far the estimates moved.

## Iteration trace

Unless `bend_control(trace = FALSE)`, the result has a `trace` data
frame with one row per iteration (iteration 0 is the input, after
capping with `bend_control(max_correlation = )`) and the columns

- `iteration`: the iteration number.

- `min_eigenvalue`: the smallest eigenvalue. It is negative until the
  matrix is positive-definite, and shows how far it is from that.

- `condition`: the condition number, the largest eigenvalue divided by
  the smallest. It is `NA` until the matrix is positive-definite. See
  [`vignette("condition-number")`](https://tstev.github.io/bendR/articles/condition-number.md)
  for why it matters.

- `max_change`: the largest absolute change of any element in that
  iteration.

- `distance`: the total change from `mat` so far, 0 at the start, as the
  Frobenius norm of the difference. Filled elements are left out of this
  and the next two columns; see "Missing elements".

- `relative_distance`: `distance` as a fraction of the Frobenius norm of
  `mat`. It is unit-free, so it can be compared across matrices. A value
  of 0.02 means the matrix changed by 2%.

- `weighted_distance`: like `distance`, but a change in a reliable
  element counts more than the same change in an unreliable one; see
  "Weighted distance". Without weights it equals `distance`.

[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md)
reports the distances for the final result.

With `bend_control(digits = )` the rows describe the rounded matrix,
which `bend()` checks and returns. Only `max_change` is that of the
matrix at full precision, from which the iterations continue.

## Weighted distance

`weighted_distance` is \\\sqrt{\sum (m\_{ij} - a\_{ij})^2 / w\_{ij}}\\,
where \\m\\ is the current matrix, \\a\\ is `mat` and \\w\\ the
multipliers of the weight method. The multipliers are proportional to
the sampling variance of each element (\\1 / n\\ for record counts,
\\se^2\\ for standard errors; see
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)),
so dividing the squared changes by them is inverse-variance weighting.
Elements with a multiplier of 0 are fixed and left out.

The multipliers are only known up to a constant, for example after
`scale = TRUE`, so compare weighted distances within one weighting, not
across weightings. With a custom
[`update()`](https://rdrr.io/r/stats/update.html) the multipliers aren't
known, and `weighted_distance` is `NA`.

## Conditions

This section is for code that handles the messages and warnings of
`bend()`. It signals:

- a message of class `bendR_message_type` when it detects a correlation
  matrix;

- a message of class `bendR_message_filled` when it fills missing
  elements;

- a message of class `bendR_message_fixed` when elements won't move
  because their multiplier is 0;

- a warning of class `bendR_warning_out_of_range` when a correlation
  matrix has estimates outside \[-1, 1\];

- a warning of class `bendR_warning_not_converged` when it hasn't
  converged, and, more specifically, `bendR_warning_stalled` when a step
  no longer changes the matrix or `bendR_warning_max_iter` when it
  reached `bend_control(max_iter = )`.

## See also

[`is_pd()`](https://tstev.github.io/bendR/reference/is_pd.md) to check a
matrix,
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md)
for how much bending changed it,
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
for how much the result depends on the methods you chose,
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md)
for matrices with missing elements,
[`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md)
for a worked example, and
[bendR-extending](https://tstev.github.io/bendR/reference/bendR-extending.md)
to write your own bend or weight method.

Other bending functions:
[`autoplot.bend()`](https://tstev.github.io/bendR/reference/autoplot.bend.md),
[`autoplot.bend_sensitivity()`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md),
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md),
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md),
[`summary.bend_sensitivity()`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md),
[`tidy.bend()`](https://tstev.github.io/bendR/reference/tidy.bend.md),
[`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md)

## Examples

``` r
# Unweighted bending
bend(V, method_jorjani())
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_jorjani()
#>   Weights                     weights_none()
#>   Smallest eigenvalue         -18.5 → 0.0001
#>   Condition number            3,990,000
#>   Largest correlation change  0.800 → 0.696  [2, 4]
#>   Largest variance change     100 → 106  [2], +6.5%
#> 
#>       [,1]  [,2]  [,3]  [,4]  [,5]
#> [1,] 103.2  90.8  79.5  44.5  37.1
#> [2,]  90.8 106.5  94.2  74.1  44.5
#> [3,]  79.5  94.2 102.3  94.2  79.5
#> [4,]  44.5  74.1  94.2 106.5  90.8
#> [5,]  37.1  44.5  79.5  90.8 103.2
#> # `summary()` shows all changes, `plot()` draws them

# Weighted bending with the number of records behind each element
fit <- bend(V, method_jorjani(), weights = weights_hadamard(n = W))
fit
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
as.matrix(fit)
#>           [,1]      [,2]      [,3]      [,4]      [,5]
#> [1,] 100.16154  94.51747  82.93843  43.56681  39.18292
#> [2,]  94.51747 100.62488  93.98150  59.99921  45.84555
#> [3,]  82.93843  93.98150 100.69547  84.89294  73.13431
#> [4,]  43.56681  59.99921  84.89294 100.30697  94.23170
#> [5,]  39.18292  45.84555  73.13431  94.23170 100.17942
summary(fit)
#> <summary.bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 428 iterations
#>   Method   method_jorjani()
#>   Weights  weights_hadamard(n = W)
#> 
#>                       before       after
#>   Smallest eigenvalue  -18.5    1.21e-06
#>   Condition number        NA 320,000,000
#> 
#> Absolute changes
#>                         mean    rms largest     at
#>   Correlations        0.0541 0.0794   0.203 [2, 4]
#>   (Co)variances         3.63   6.37      20 [2, 4]
#>   Variances, relative   0.4%   0.5%    0.7%    [3]
#> 
#> Distance from the input
#>   Frobenius norm  34.9, 8.5% of the input
#>   Spectral norm   23, the largest for a trait combination

# Schaeffer's method on a correlation matrix
bend(RG, method = method_schaeffer())
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> <bend> 14x14 correlation matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_schaeffer()
#>   Weights                     weights_none()
#>   Smallest eigenvalue         -0.506 → 0.000138
#>   Condition number            31,803
#>   Largest correlation change  0.970 → 0.773  [FSTC, CI]
#> 
#>           MAS    MET     KET   MY305   PY305   FY305    ASCS   ADSCC
#> MAS    1.0000 0.4182  0.1529  0.1532  0.0563 -0.0310  0.7646  0.6355
#> MET    0.4182 1.0000  0.3461  0.1787  0.1393  0.0359  0.1973  0.1900
#> KET    0.1529 0.3461  1.0000  0.0140  0.0256  0.0526  0.0915 -0.0558
#> MY305  0.1532 0.1787  0.0140  1.0000  0.8380  0.6337 -0.0424  0.0913
#> PY305  0.0563 0.1393  0.0256  0.8380  1.0000  0.8126 -0.0743  0.0590
#> FY305 -0.0310 0.0359  0.0526  0.6337  0.8126  1.0000 -0.1120 -0.0143
#> ASCS   0.7646 0.1973  0.0915 -0.0424 -0.0743 -0.1120  1.0000  0.8648
#> ADSCC  0.6355 0.1900 -0.0558  0.0913  0.0590 -0.0143  0.8648  1.0000
#> # 6 more traits: APROPER, AFATPER, CTFS, FSTC, NUMS, CI
#> # `as.matrix()` gives the whole matrix
#> # `summary()` shows all changes, `plot()` draws them

# The iteration trace
fit <- bend(V, method_jorjani(), weights = weights_hadamard(n = W))
head(fit$trace)
#>   iteration min_eigenvalue condition max_change  distance relative_distance
#> 1         0     -18.523500        NA   0.000000  0.000000        0.00000000
#> 2         1     -14.058738        NA   5.929612  8.445996        0.02047251
#> 3         2     -10.983782        NA   4.121540 14.336847        0.03475153
#> 4         3      -8.842106        NA   2.888019 18.487924        0.04481345
#> 5         4      -7.377177        NA   2.033287 21.436628        0.05196090
#> 6         5      -6.502556        NA   1.437662 23.550088        0.05708378
#>   weighted_distance
#> 1          0.000000
#> 2          9.020524
#> 3         15.437253
#> 4         20.088376
#> 5         23.526676
#> 6         26.128342

# A matrix with a missing element: choose how to fill it
RG_gaps <- RG
RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA
fit <- bend(RG_gaps, method_jorjani(), fill = fill_mean())
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with `fill_mean()`.
fit$filled["MAS", "MY305"]
#> [1] 0.1872222
fit$result["MAS", "MY305"]
#> [1] 0.1873693

# Plot the input and the result side by side, and the change
if (rlang::is_installed("ggplot2")) {
  fit <- bend(V, method_jorjani())
  plot(fit)
  plot(fit, type = "difference")
}


```
