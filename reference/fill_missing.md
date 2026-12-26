# Fill the missing elements of a matrix

Fills the missing elements (`NA`) of a symmetric (co)variance or
correlation matrix with a fill method, without bending it. It does
exactly what [`bend()`](https://tstev.github.io/bendR/reference/bend.md)
does with its `fill` argument before the first iteration, so use it to
look at the filled values before you bend.

## Usage

``` r
fill_missing(mat, fill, type = NULL)
```

## Arguments

- mat:

  A symmetric numeric matrix (covariance or correlation), with `NA` at
  the missing elements.

- fill:

  A fill method, created by a `fill_*()` function or
  [`new_fill_method()`](https://tstev.github.io/bendR/reference/new_fill_method.md).

- type:

  `"V"` for a (co)variance matrix or `"R"` for a correlation matrix,
  which keeps its unit diagonal. `NULL`, the default, takes a matrix
  with a unit diagonal and no value outside \[-1, 1\] for a correlation
  matrix, and says so. Give `"R"` if some estimates are outside that
  range.

## Value

The filled matrix, on the scale of `mat`. When elements were filled, it
has an attribute `"missing"`, a logical matrix that is `TRUE` for the
elements that were missing. Without missing elements, `mat` is returned
as-is.

## Missing elements

A matrix assembled from separate analyses often lacks elements, such as
the genetic correlation between two traits that were never analysed
together. Bending can't supply them, because it knows nothing about the
traits. A fill method proposes a value from the known elements or from
prior information you supply:

- [`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md):
  the midpoint of the interval that the known correlations allow, from
  [`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md).

- [`fill_mean()`](https://tstev.github.io/bendR/reference/fill_mean.md):
  the mean of the known correlations, overall or by pair of trait
  groups.

- [`fill_value()`](https://tstev.github.io/bendR/reference/fill_value.md):
  a constant, or values you supply, such as published estimates.

- [`new_fill_method()`](https://tstev.github.io/bendR/reference/new_fill_method.md):
  a method of your own.

[`fill_within_bounds()`](https://tstev.github.io/bendR/reference/fill_within_bounds.md)
wraps any of them to keep its fills within the interval that the known
correlations allow.

Only off-diagonal elements can be missing, and when element `[i, j]` is
missing, `[j, i]` must be too. Filling works on the correlation scale. A
(co)variance matrix is filled as correlations, which are scaled with the
standard deviations of the traits, so its variances must be positive.

A filled value is an assumption, not an estimate. Report which elements
were filled and how.

Bending moves a filled value like any other element, as far as a
positive-definite matrix requires.
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
shows how much the bent matrix depends on the fill.

## Bending a filled matrix

To bend, give
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) the matrix
with its missing elements and the fill method,
`bend(mat, fill = fill_mean())`, not the result of `fill_missing()`.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) then knows
which elements were filled, keeps them apart in its result, and leaves
them out of the distance between the result and the input.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) considers a
matrix that is already filled to be complete and treats all of its
elements as estimates.

## See also

Other fill methods:
[`fill_mean()`](https://tstev.github.io/bendR/reference/fill_mean.md),
[`fill_none()`](https://tstev.github.io/bendR/reference/fill_none.md),
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md),
[`fill_value()`](https://tstev.github.io/bendR/reference/fill_value.md),
[`fill_within_bounds()`](https://tstev.github.io/bendR/reference/fill_within_bounds.md)

Other bending functions:
[`autoplot.bend()`](https://tstev.github.io/bendR/reference/autoplot.bend.md),
[`autoplot.bend_sensitivity()`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md),
[`bend()`](https://tstev.github.io/bendR/reference/bend.md),
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md),
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md),
[`summary.bend_sensitivity()`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md),
[`tidy.bend()`](https://tstev.github.io/bendR/reference/tidy.bend.md),
[`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md)

## Examples

``` r
RG_gaps <- RG
RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA

filled <- fill_missing(RG_gaps, fill = fill_mean())
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with `fill_mean()`.
filled["MAS", "MY305"]
#> [1] 0.1872222
RG["MAS", "MY305"]
#> [1] 0.14
which(attr(filled, "missing"), arr.ind = TRUE)
#>       row col
#> MY305   4   1
#> MAS     1   4

# Bend the matrix with its missing elements, so that `bend()` knows which
# elements were filled
fit <- bend(RG_gaps, method_jorjani(), fill = fill_mean())
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with `fill_mean()`.
fit$filled["MAS", "MY305"]
#> [1] 0.1872222
fit$result["MAS", "MY305"]
#> [1] 0.1873693

# Change a filled value by hand before bending
filled["MAS", "MY305"] <- filled["MY305", "MAS"] <- 0.1
bend(RG_gaps, method_jorjani(), fill = fill_value(filled))
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with `fill_value(filled)`.
#> <bend> 14x14 correlation matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_jorjani()
#>   Weights                     weights_none()
#>   Fill                        fill_value(filled), 1 element filled
#>   Smallest eigenvalue         -0.507 → 0.000173
#>   Condition number            25,299
#>   Largest correlation change  0.970 → 0.773  [FSTC, CI]
#> 
#>           MAS    MET     KET   MY305   PY305   FY305    ASCS   ADSCC
#> MAS    1.0000 0.4163  0.1540  0.1244  0.0529 -0.0339  0.7612  0.6330
#> MET    0.4163 1.0000  0.3457  0.1764  0.1399  0.0365  0.1975  0.1902
#> KET    0.1540 0.3457  1.0000  0.0154  0.0251  0.0523  0.0909 -0.0561
#> MY305  0.1244 0.1764  0.0154  1.0000  0.8345  0.6319 -0.0455  0.0878
#> PY305  0.0529 0.1399  0.0251  0.8345  1.0000  0.8122 -0.0730  0.0600
#> FY305 -0.0339 0.0365  0.0523  0.6319  0.8122  1.0000 -0.1105 -0.0136
#> ASCS   0.7612 0.1975  0.0909 -0.0455 -0.0730 -0.1105  1.0000  0.8646
#> ADSCC  0.6330 0.1902 -0.0561  0.0878  0.0600 -0.0136  0.8646  1.0000
#> # 6 more traits: APROPER, AFATPER, CTFS, FSTC, NUMS, CI
#> # `as.matrix()` gives the whole matrix
#> # `summary()` shows all changes, `plot()` draws them

# A (co)variance matrix is filled on the correlation scale too, so convert
# its filled result before changing a value in correlation units
V_gaps <- V
V_gaps[1, 3] <- V_gaps[3, 1] <- NA
filled_v <- fill_missing(V_gaps, fill = fill_mean(), type = "V")
#> Filled 1 missing element with `fill_mean()`.
cors <- stats::cov2cor(filled_v)
cors[1, 3] <- cors[3, 1] <- 0.2
bend(V_gaps, method_jorjani(), fill = fill_value(cors), type = "V")
#> Filled 1 missing element with `fill_value(cors)`.
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_jorjani()
#>   Weights                     weights_none()
#>   Fill                        fill_value(cors), 1 element filled
#>   Smallest eigenvalue         -34 → 0.0001
#>   Condition number            3,780,000
#>   Largest correlation change  0.950 → 0.755  [2, 3]
#>   Largest variance change     100 → 114  [2], +14.4%
#> 
#>       [,1]  [,2]  [,3]  [,4]  [,5]
#> [1,] 106.8  85.1  27.5  42.1  34.9
#> [2,]  85.1 114.4  84.1  76.8  47.4
#> [3,]  27.5  84.1 108.4  97.1  74.5
#> [4,]  42.1  76.8  97.1 101.2  93.1
#> [5,]  34.9  47.4  74.5  93.1 103.9
#> # `summary()` shows all changes, `plot()` draws them
```
