# Summarise a bend result

Summarises how much
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) changed the
matrix. It gives the average and largest change of the elements, the
change in the variances, the distance between the result and the input,
and the smallest eigenvalue and condition number before and after
bending. With `se`, it also compares the changes with the standard
errors.

## Usage

``` r
# S3 method for class 'bend'
summary(object, se = NULL, ...)

# S3 method for class 'summary.bend'
print(x, digits = 3, ...)
```

## Arguments

- object:

  A `bend` object, as returned by
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md).

- se:

  The standard errors to compare the changes with, a symmetric matrix
  the size of the bent matrix and on its scale. `NULL`, the default,
  leaves the comparison out. See "Changes relative to the standard
  errors".

- ...:

  Must be empty for [`summary()`](https://rdrr.io/r/base/summary.html),
  and isn't used by [`print()`](https://rdrr.io/r/base/print.html).

- x:

  A `summary.bend` object.

- digits:

  Number of significant digits to print.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `summary.bend`, a list with

- `method`, `weights`, `fill`, `type`, `iterations`,
  `positive_definite`, `converged`: as in the [result of
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md)](https://tstev.github.io/bendR/reference/bend-result.md).

- `max_correlation`: from
  [`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md).

- `dim`: the dimensions of the matrix.

- `min_eigenvalue`, `condition`: the smallest eigenvalue and the
  condition number, `before` and `after` bending. The condition number
  is `NA` for a matrix that isn't positive-definite.

- `deviation`, `correlation`: the statistics of "Deviation statistics",
  of the matrix and of its implied correlations. `correlation` is `NULL`
  for a correlation matrix, or without positive variances.

- `variances`: a data frame with the variances `before` and `after`
  bending and their `relative` change. `NULL` for a correlation matrix,
  or when a variance of the input isn't positive.

- `se`: `NULL` without `se`, or a list with

  - `n`: the number of elements with a standard error above 0.

  - `over_1`, `over_2`: how many of them changed by more than 1 and 2
    standard errors.

  - `rmsd`, `max_change`: the root mean square and the largest of the
    changes in standard errors, with the `row` and `col` of the largest.

  - `n_zero`, `n_zero_moved`, `max_zero_change`: the number of elements
    with a standard error of 0, how many of them changed, and their
    largest change.

- `distance`: `total`, `relative` and `spectral`, as in "Distance from
  the input".

- `filled`: a data frame with one row per filled element and the columns
  `row`, `col`, `filled`, `result`, `lower` and `upper`. `NULL` without
  filled elements.

- `fixed`: the number of off-diagonal elements that were kept fixed.

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly.

## Deviation statistics

The changes are taken over the upper triangle, because the two triangles
are the same. The diagonal is included for a (co)variance matrix only.

- `aad`, printed as `mean`: the average absolute change.

- `rmsd`, printed as `rms`: the root mean square of the changes, which
  weighs large changes more.

- `max_change`, printed as `largest`: the largest absolute change, with
  its `row` and `col`. If several elements change by the same amount, it
  is the first one.

For a (co)variance matrix the statistics are also computed for the
implied correlations, which can be compared between traits with
different units. That needs positive variances.

## Changes in variances

For a (co)variance matrix, `variances` has the change in the variance of
each trait, relative to the input. The printed summary shows the average
and the largest one, without their signs.
[`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md)
uses them to compare bending a covariance matrix with bending its
correlation matrix.

## Changes relative to the standard errors

A change of 0.1 matters when the standard error of an estimate is 0.02,
and hardly when it is 0.3. With `se`, the change of each element is
divided by its standard error. The summary has the number of elements
that changed by more than 1 and more than 2 standard errors, the root
mean square of the changes in standard errors, and the largest one. Look
at all of them, because weighting can lower the largest change and still
raise the number of elements that change by more than 2 standard errors,
as it does for `RG`.

For a (co)variance matrix, give the standard errors of the variances and
covariances. They can be `NA` at the filled elements, and on the
diagonal for a correlation matrix. If `se` and the matrix both have row
and column names, they are matched by name, otherwise by position.

Elements with a standard error of 0 are counted on their own, because
their change can't be divided by it.

`se` doesn't have to be what weighted the bend. It works in the same way
for a bend without weights.

## Distance from the input

These measure the change of the matrix as a whole. \\\Delta\\ is the
result minus the input.

- `total`: the Frobenius norm of the change, \\\sqrt{\sum
  \Delta\_{ij}^2}\\, over both triangles. It is the last `distance` in
  the iteration trace; see
  [bend-result](https://tstev.github.io/bendR/reference/bend-result.md).

- `relative`: `total` as a fraction of the Frobenius norm of the input.
  A value of 0.02 means that the matrix changed by 2%. For a correlation
  matrix the unit diagonal is part of the input, so `relative` is
  smaller than the relative change of the correlations alone.

- `spectral`: the spectral norm of the change, its largest absolute
  eigenvalue. It limits how much bending changes the variance of a
  combination of traits, such as a selection index. For a combination
  with coefficients \\x\\, that variance changes by at most `spectral`
  times \\\sum x_i^2\\. It is never larger than `total`, and the closer
  the two are, the more the change is concentrated in one direction.

## Filled elements

If [`bend()`](https://tstev.github.io/bendR/reference/bend.md) filled
missing elements, the result is compared with the filled matrix. A
filled value isn't an estimate, so the filled elements are left out of
all changes and distances.

They are reported on their own, as correlations, with the value they
were filled with, their value after bending, and the bounds that the
known correlations put on them (see
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md)).
A result outside the bounds isn't an error, because bending also changed
the known correlations. The first ten are printed.

## See also

Other bending functions:
[`autoplot.bend()`](https://tstev.github.io/bendR/reference/autoplot.bend.md),
[`autoplot.bend_sensitivity()`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md),
[`bend()`](https://tstev.github.io/bendR/reference/bend.md),
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md),
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`summary.bend_sensitivity()`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md),
[`tidy.bend()`](https://tstev.github.io/bendR/reference/tidy.bend.md),
[`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md)

## Examples

``` r
fit <- bend(V, method_jorjani(), weights = weights_hadamard(n = W))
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

# The statistics as a list
summary(fit)$correlation
#> $aad
#> [1] 0.05407311
#> 
#> $rmsd
#> [1] 0.07935072
#> 
#> $max_change
#> [1] 0.2027897
#> 
#> $row
#> [1] 2
#> 
#> $col
#> [1] 4
#> 

# Are the changes within the estimation error?
fit_rg <- bend(RG, method_jorjani(), type = "R")
summary(fit_rg, se = RG_SE)
#> <summary.bend> 14x14 correlation matrix
#> ✔ Positive-definite after 1 iteration
#>   Method   method_jorjani()
#>   Weights  weights_none()
#> 
#>                       before    after
#>   Smallest eigenvalue -0.506 0.000173
#>   Condition number        NA   25,339
#> 
#> Absolute changes
#>                  mean    rms largest         at
#>   Correlations 0.0322 0.0531   0.197 [FSTC, CI]
#> 
#> Changes relative to the standard errors
#>   More than 1 SE    13 of 89 elements
#>   More than 2 SE    7 of 89 elements
#>   Root mean square  2.47 SE
#>   Largest           19.7 SE  [FSTC, CI]
#>   SE of 0           2 of 2 elements moved, by at most 0.0719
#> 
#> Distance from the input
#>   Frobenius norm  0.717, 11.4% of the input
#>   Spectral norm   0.53, the largest for a trait combination
```
