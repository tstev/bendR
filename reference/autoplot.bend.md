# Plot a bend result

Shows how [`bend()`](https://tstev.github.io/bendR/reference/bend.md)
changed a matrix, as heat maps of the input, the result or the change,
as the changes against their standard errors, as the changes in the
variances, or as the eigenvalues before and after bending. `autoplot()`
returns a ggplot object that you can change further;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it. Both
need the ggplot2 package.

## Usage

``` r
# S3 method for class 'bend'
autoplot(
  object,
  type = c("both", "difference", "result", "input", "se", "variances", "eigen"),
  se = NULL,
  ...
)

# S3 method for class 'bend'
plot(
  x,
  type = c("both", "difference", "result", "input", "se", "variances", "eigen"),
  se = NULL,
  ...
)
```

## Arguments

- object, x:

  A `bend` result from
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md).

- type:

  What to show:

  - `"both"` (the default): the input and the result side by side.

  - `"difference"`: the result minus the input.

  - `"result"`: the bent matrix.

  - `"input"`: the matrix as given to
    [`bend()`](https://tstev.github.io/bendR/reference/bend.md).

  - `"se"`: the changes against the standard errors in `se`.

  - `"variances"`: the changes in the variances of a (co)variance
    matrix.

  - `"eigen"`: the eigenvalues before and after bending.

- se:

  The standard error of each element, only for `type = "se"`: a
  symmetric non-negative matrix the size of the bent matrix, matched by
  name when both have names. For a (co)variance matrix they are those of
  the (co)variances, not of the correlations. See
  [`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md).

- ...:

  Must be empty.

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it and
returns `x` invisibly.

## Matrix plots

The types `"both"`, `"result"`, `"input"` and `"difference"` show the
matrix as a heat map of its lower triangle, with the rows in the same
order as in the printed matrix. The diagonal is left out. A covariance
matrix is shown on the correlation scale, after
[`stats::cov2cor()`](https://rdrr.io/r/stats/cor.html), so that elements
of traits with different variances can be compared. The changes in
variance have a plot of their own, `type = "variances"`. A covariance
matrix with a variance that isn't positive can't be shown on the
correlation scale, so its input can't be plotted as a heat map.

Negative values are purple and positive values amber, darker the further
they are from 0. A value and its negative are equally dark, so strong
positive and strong negative correlations stand out alike. With at most
12 traits, the values are printed in the tiles with 2 decimals.

A missing element of the input is an empty tile with a dashed outline.
The input can have correlations outside \[-1, 1\], such as estimates
that were out of range or covariances larger than the variances allow.
They have the colour of -1 or 1, with a dark outline.

The difference is the result minus the input. Elements that
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) filled
because they were missing have no estimate to change, so they are empty
in `"difference"`, as in the input.

## Changes against the standard errors

`type = "se"` shows the absolute change of each element against its
standard error, with lines at 1 and 2 standard errors. It shows which
elements changed by more than their estimation error, and whether the
imprecise elements changed more than the precise ones, which is the aim
of weighting. The elements that changed by more than 2 standard errors
have a marker of their own, and the 5 largest changes in standard errors
among them are labelled, as far as the labels don't overlap.

The numbers are those of
[`summary(object, se = )`](https://tstev.github.io/bendR/reference/summary.bend.md),
and `se` means the same. Elements with a standard error of 0 have a grey
marker at the left edge, and filled elements are left out.

A (co)variance matrix is shown with its variances. The change and the
standard error of each element are both divided by the product of the
standard deviations of its two traits in the input, so that traits with
different units fit in one plot. That doesn't affect the change in
standard errors.

## Changes in the variances

`type = "variances"` shows how much bending changed the variance of each
trait, as a percentage of the variance in the input, from the largest
increase to the largest decrease. Percentages can be compared between
traits with different units. A large percentage can belong to a tiny
variance, so the variances before and after bending are printed next to
the bars, for at most 30 traits.

There is no percentage for a trait whose variance in the input isn't
positive. It comes first, without a bar. A correlation matrix has no
variances to plot.

## Eigenvalue plot

`type = "eigen"` shows the eigenvalues before and after bending, from
the largest to the smallest, on a pseudo-log scale. The scale is linear
around 0 and logarithmic further out, so that negative eigenvalues, the
small eigenvalues after bending and the largest eigenvalues are all
visible. The eigenvalues of a covariance matrix are those of the
covariance matrix itself, not of its correlation matrix.

## See also

[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md)
for how much bending changed the matrix in numbers.

Other bending functions:
[`autoplot.bend_sensitivity()`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md),
[`bend()`](https://tstev.github.io/bendR/reference/bend.md),
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md),
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md),
[`summary.bend_sensitivity()`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md),
[`tidy.bend()`](https://tstev.github.io/bendR/reference/tidy.bend.md),
[`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md)

## Examples

``` r
library(ggplot2)

fit <- bend(V)

# The input and the result, on the correlation scale
autoplot(fit)


# The change, the result minus the input
autoplot(fit, type = "difference")


# The changes in the variances
autoplot(fit, type = "variances")


# The eigenvalues before and after bending
autoplot(fit, type = "eigen")


# The changes against the standard errors
fit_rg <- bend(RG, type = "R")
autoplot(fit_rg, type = "se", se = RG_SE)
```
