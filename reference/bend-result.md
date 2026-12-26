# The result of `bend()`

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) returns an
object of class `bend`, a list with the bent matrix, the input and how
the bend went. [`as.matrix()`](https://rdrr.io/r/base/matrix.html) gives
the bent matrix, and
[summary()](https://tstev.github.io/bendR/reference/summary.bend.md),
[plot()](https://tstev.github.io/bendR/reference/autoplot.bend.md) and
[tidy()](https://tstev.github.io/bendR/reference/tidy.bend.md) show what
changed.

## Matrices

- `result`: the bent matrix, rounded with `bend_control(digits = )`.

- `input`: the matrix as you gave it.

- `filled`: the input with its missing elements filled, where bending
  started. `NULL` without missing elements.

- `missing`: a logical matrix that is `TRUE` at the missing elements of
  the input. `NULL` when there are none.

- `fixed`: a logical matrix that is `TRUE` at the off-diagonal elements
  that bending kept, because their multiplier or standard error is 0.
  `NULL` when there are none, or when the weight method has its own
  [`update()`](https://rdrr.io/r/stats/update.html).

## Outcome

- `converged`: whether the bend finished. The result is then
  positive-definite, meets `bend_control(max_condition = )`, and a
  method that runs to convergence, such as
  [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md),
  has converged.

- `positive_definite`: whether all eigenvalues of `result` are above
  `bend_control(tol = )`, the rule of
  [`is_pd()`](https://tstev.github.io/bendR/reference/is_pd.md).

- `iterations`: the number of iterations.

- `eigenvalues`: a list with the eigenvalues `before` and `after`
  bending. Those before are of the input, or of the filled matrix,
  before any capping and rounding.

- `trace`: a data frame with one row per iteration; see "Iteration
  trace". `NULL` with `bend_control(trace = FALSE)`.

## Settings

- `type`: `"V"` or `"R"`, as given or detected.

- `method`, `weights`, `fill`: the calls that created the methods, such
  as
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md).

- `control`: the settings from
  [`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md).
  `rounding` is the one that was used, also when you left the choice to
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md).

## Iteration trace

Row 0 is the matrix before the first iteration. The columns are:

- `iteration`: the iteration number.

- `min_eigenvalue`: the smallest eigenvalue, which is negative until the
  matrix is positive-definite.

- `condition`: the largest eigenvalue divided by the smallest, `NA`
  until the matrix is positive-definite. See
  [`vignette("condition-number")`](https://tstev.github.io/bendR/articles/condition-number.md).

- `max_change`: the largest absolute change of an element in this
  iteration.

- `distance`: the change from the input so far, as the Frobenius norm of
  the difference.

- `relative_distance`: `distance` as a fraction of the Frobenius norm of
  the input. A value of 0.02 means that the matrix changed by 2%.

- `weighted_distance`: `distance` with more weight on the reliable
  elements; see "Weighted distance".

Filled elements are left out of the three distances. With
`bend_control(digits = )` all columns but `max_change` describe the
rounded matrix.

## Weighted distance

The weighted distance is \\\sqrt{\sum (m\_{ij} - a\_{ij})^2 /
w\_{ij}}\\, where \\m\\ is the current matrix, \\a\\ the input and \\w\\
the multipliers of the weight method. The multipliers are proportional
to the sampling variances of the elements (see
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)),
so a change in a reliable element counts more. Fixed elements, with a
multiplier of 0, are left out.

Compare it only between bends with the same weights, because the
multipliers are known up to a constant. Without weights it equals
`distance`, and with a custom
[`update()`](https://rdrr.io/r/stats/update.html) it is `NA`.

## See also

[`bend()`](https://tstev.github.io/bendR/reference/bend.md), and
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md)
for the settings.

## Examples

``` r
fit <- bend(
  V,
  method_jorjani(),
  weights = weights_hadamard(n = W),
  type = "V"
)
as.matrix(fit)
#>           [,1]      [,2]      [,3]      [,4]      [,5]
#> [1,] 100.16154  94.51747  82.93843  43.56681  39.18292
#> [2,]  94.51747 100.62488  93.98150  59.99921  45.84555
#> [3,]  82.93843  93.98150 100.69547  84.89294  73.13431
#> [4,]  43.56681  59.99921  84.89294 100.30697  94.23170
#> [5,]  39.18292  45.84555  73.13431  94.23170 100.17942
fit$eigenvalues
#> $before
#> [1] 399.475997  98.523500  23.646897  -3.122893 -18.523500
#> 
#> $after
#> [1] 3.876377e+02 1.020313e+02 1.229913e+01 7.667873e-05 1.210388e-06
#> 
tail(fit$trace, 3)
#>     iteration min_eigenvalue condition   max_change distance relative_distance
#> 427       426  -3.975750e-06        NA 2.835503e-06 34.86804        0.08451772
#> 428       427  -1.349514e-06        NA 2.763883e-06 34.86805        0.08451773
#> 429       428   1.210388e-06 320259044 2.694072e-06 34.86805        0.08451774
#>     weighted_distance
#> 427          59.67674
#> 428          59.67676
#> 429          59.67677
```
