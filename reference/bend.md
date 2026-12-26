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

  A symmetric numeric (co)variance or correlation matrix. Off-diagonal
  elements can be `NA` if you choose a fill method.

- method:

  A bend method, such as
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
  or
  [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md).
  There is no default, because the methods suit different matrices.
  [`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md)
  compares them.

- weights:

  A weight method, which decides how far each element can move. The
  default,
  [`weights_none()`](https://tstev.github.io/bendR/reference/weights_none.md),
  treats all elements alike.
  [`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)
  uses standard errors or numbers of records.

- fill:

  A fill method, which gives each missing element a value before
  bending, such as
  [`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md)
  or
  [`fill_mean()`](https://tstev.github.io/bendR/reference/fill_mean.md).
  The default,
  [`fill_none()`](https://tstev.github.io/bendR/reference/fill_none.md),
  stops when `mat` has missing elements.

- type:

  `"V"` for a (co)variance matrix or `"R"` for a correlation matrix,
  which keeps its unit diagonal. `NULL`, the default, takes a matrix
  with a unit diagonal and no value outside \[-1, 1\] for a correlation
  matrix, and says so. Give `"R"` if some estimates are outside that
  range.

- control:

  Iteration settings, created by
  [`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md).

## Value

An object of class `bend`, a list. These elements are used most:

- `result`: the bent matrix, also available with
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html).

- `converged`: whether the result is positive-definite and meets the
  other limits you set.

- `iterations`: the number of iterations.

- `trace`: a data frame with the progress in each iteration.

[bend-result](https://tstev.github.io/bendR/reference/bend-result.md)
describes all of them.

## Details

`bend()` repeats a bend method until the matrix is positive-definite, or
until it reaches the maximum number of iterations.
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md)
sets that number, and can also limit the condition number, the
correlations and the number of digits of the result. If `bend()` stops
before the result has converged, a warning says why and what you can
try.

Bending a (co)variance matrix can change the variances as well as the
correlations.
[`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md)
shows how to keep them.

## Missing elements

With a fill method, `bend()` fills the missing elements once, before the
first iteration, and then bends them like any other element.
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md)
describes the fill methods and shows the filled matrix without bending
it.

A filled value is an assumption, not an estimate. Report which elements
were filled and how.

## See also

[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
for how much the result depends on the methods you chose,
[`is_pd()`](https://tstev.github.io/bendR/reference/is_pd.md) to check a
matrix,
[`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md)
for a worked example,
[bendR-extending](https://tstev.github.io/bendR/reference/bendR-extending.md)
to write a method of your own, and
[bendR-conditions](https://tstev.github.io/bendR/reference/bendR-conditions.md)
to handle the messages and warnings in code.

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
