# Summarise a bend result

Summarises how much
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) changed the
matrix, with deviation statistics comparing the result to the input, the
location of the largest change, the change in the variances, the
distance of the result from the input, and the smallest eigenvalue and
condition number before and after bending.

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

  The standard error of each element, to compare the changes with: a
  symmetric non-negative matrix the size of the bent matrix. When both
  have row and column names they are matched by name, otherwise by
  position. It may be `NA` at the filled elements. The diagonal isn't
  used for a correlation matrix. `NULL`, the default, leaves the
  comparison out.

- ...:

  Not used.

- x:

  A `summary.bend` object.

- digits:

  Number of significant digits to print.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `summary.bend`: a list with

- `method`, `weights`, `fill`, `type`, `iterations`,
  `positive_definite`, `converged`: as in the
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) result.

- `max_correlation`: from
  [`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md),
  `NULL` for no limit.

- `dim`: the dimensions of the matrix.

- `min_eigenvalue`, `condition`: the smallest eigenvalue and the
  condition number, each with the values `before` and `after` bending.
  `condition` is `NA` for a matrix that isn't positive-definite.

- `variances`: a data frame with the variances `before` and `after`
  bending and their `relative` change, one row per trait. `NULL` for a
  correlation matrix, or when a variance of the input isn't positive.

- `deviation`, `correlation`: the statistics of "Deviation statistics"
  as a list with `aad`, `rmsd`, `max_change`, `row` and `col`.
  `deviation` is `NULL` for a 1x1 correlation matrix; `correlation` is
  `NULL` unless the matrix is a (co)variance matrix with a positive
  diagonal.

- `se`: the statistics of "Changes relative to the standard errors", a
  list with `n`, the number of elements with a standard error above 0;
  `over_1` and `over_2`, how many of them changed by more than 1 and 2
  standard errors; `rmsd`, the root mean square of the changes in
  standard errors; `max_change`, the largest change in standard errors,
  with its `row` and `col`; `n_zero`, the number of elements with a
  standard error of 0; `n_zero_moved`, how many of them changed; and
  `max_zero_change`, their largest absolute change. `NULL` without `se`,
  and for a 1x1 correlation matrix.

- `distance`: `total`, `relative` and `spectral`, as in "Distance from
  the input".

- `filled`: a data frame with one row per filled element and the columns
  `row`, `col`, `filled`, `result`, `lower` and `upper`, as in "Filled
  elements". `NULL` when the matrix had no missing elements.

- `fixed`: the number of off-diagonal elements that the weights kept
  fixed with a multiplier of 0, counting each pair of traits once; see
  `fixed` in the result of
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md).

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly.

## Deviation statistics

The statistics are computed over the upper triangle of the matrix, with
the diagonal for a (co)variance matrix and without it for a correlation
matrix, whose unit diagonal doesn't change.

- `aad`: the mean absolute deviation, printed as `mean`. It is the
  average of \\\|b\_{ij} - a\_{ij}\|\\, where \\a\\ is the input and
  \\b\\ the result.

- `rmsd`: the root mean squared deviation, printed as `rms`. It is the
  square root of the average of \\(b\_{ij} - a\_{ij})^2\\, and weighs
  large changes more than `aad`.

- `max_change`: the largest absolute change, printed as `largest`, with
  its `row` and `col` (names when the matrix has dimnames, indices
  otherwise). When several elements change by the same amount, up to
  rounding, the first one in column-major order is reported.

For a (co)variance matrix the same statistics are also computed on the
correlation scale, comparing
[`cov2cor()`](https://rdrr.io/r/stats/cor.html) of the input and of the
result over the upper triangle without the diagonal. Changes on this
scale are easier to interpret for genetic parameters, as changes in
(genetic) correlations, and are comparable across traits measured in
different units. They need positive variances, so they are `NULL` if a
diagonal element of the input or the result isn't positive.

## Changes in variances

For a (co)variance matrix, how much the variance of each trait changed,
relative to the input. Traits can be measured in different units, so
absolute changes can't be compared between them, but relative changes
can. The print method shows the mean absolute relative change and the
largest one, with the trait it belongs to. `variances` holds the
variances before and after bending and the relative change of every
trait.

A correlation matrix has no variances to report, because they are all 1.
Nor is there a relative change when a variance of the input isn't
positive. `variances` is `NULL` in both cases.

[`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md)
uses it to compare bending a covariance matrix with bending its
correlation matrix.

## Changes relative to the standard errors

A change of 0.1 matters when the standard error of an estimate is 0.02,
and hardly when it is 0.3. With `se`, the summary divides the absolute
change of each element by its standard error, over the same elements as
the deviation statistics. It reports how many elements changed by more
than 1 and by more than 2 standard errors, the root mean square of the
changes in standard errors, and the largest one. Look at all of them,
because weighting by the standard errors can lower the largest change
and still raise the number of elements that change by more than 2
standard errors, as it does for `RG`.

The standard errors must be on the scale of the matrix that was bent.
For a (co)variance matrix they are those of the variances and
covariances, not of the correlations.

Elements with a standard error of 0 are counted on their own, because
their change can't be divided by it. A 0 often comes from rounding, so a
small change of such an element needn't be a problem.

`se` doesn't have to be the weights of the bend. It works in the same
way for a bend without weights, or one weighted by numbers of records.

## Distance from the input

The deviation statistics compare element with element. These measure the
distance of the result from the input as one quantity, by what the
change does to the variance of a combination `x` of the traits, such as
a selection index. With \\\Delta\\ the result minus the input, that
variance changes by

\$\$x'\Delta x = \sum_i \Delta\_{ii} x_i^2 + 2 \sum\_{i\<j} \Delta\_{ij}
x_i x_j.\$\$

A covariance enters twice, as in \\Var(a + b) = Var(a) + Var(b) + 2
Cov(a, b)\\, and the distances weigh it the same way.

- `total`: the size of the change over all elements, the Frobenius norm
  \\\\\Delta\\\_F = \sqrt{\sum \Delta\_{ij}^2}\\. It is the same
  quantity as the `distance` column of the iteration trace of
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md).

- `relative`: `total` as a fraction of the same measure of the input. It
  is unit-free, so it can be compared across matrices. A value of 0.02
  means the matrix changed by 2%. For a correlation matrix the
  unchanging unit diagonal adds to the size of the input, so `relative`
  is smaller than the relative change of the correlations alone; use
  `aad` and `rmsd` for those.

- `spectral`: the largest change in variance that a combination of
  traits of unit length can experience, the spectral norm
  \\\\\Delta\\\_2\\, the largest absolute eigenvalue of \\\Delta\\. It
  is never larger than `total`, and the closer it is to `total`, the
  more the change is concentrated in a single direction. For any
  combination `x`, the variance changes by at most `spectral` times
  \\\\x\\^2\\. For unweighted
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
  on a (co)variance matrix it is about the size of the most negative
  eigenvalue of the input.

## Filled elements

When [`bend()`](https://tstev.github.io/bendR/reference/bend.md) filled
missing elements of the matrix, "the input" in all of the above is the
filled matrix, `filled` in the result of
[`bend()`](https://tstev.github.io/bendR/reference/bend.md), and the
filled elements are left out of the deviation statistics, of the changes
relative to the standard errors, and of the distances, where their
change counts as 0. A filled value is an assumption, so its change isn't
a change of an estimate. The eigenvalues `before` are those of the
filled matrix.

The filled elements are reported on their own, as correlations, also for
a (co)variance matrix. The report gives the value each was filled with,
its value after bending, and the bounds that the known correlations of
the input put on it (see
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md)).
A result outside the bounds isn't an error, because bending also moved
the known correlations that the bounds come from. The print method shows
the first ten filled elements.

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
