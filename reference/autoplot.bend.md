# Plot a bend result

Shows how [`bend()`](https://tstev.github.io/bendR/reference/bend.md)
changed a matrix, as heat maps of the input, the result or the change,
or as the eigenvalues before and after bending. `autoplot()` returns a
ggplot object that you can change further;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it. Both
need the ggplot2 package.

## Usage

``` r
# S3 method for class 'bend'
autoplot(
  object,
  type = c("both", "difference", "result", "input", "eigen"),
  ...
)

# S3 method for class 'bend'
plot(x, type = c("both", "difference", "result", "input", "eigen"), ...)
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

  - `"eigen"`: the eigenvalues before and after bending.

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
variance are in
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md).
A covariance matrix with a variance that isn't positive can't be shown
on the correlation scale, so its input can only be plotted with
`type = "result"` or `type = "eigen"`.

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
[`bend()`](https://tstev.github.io/bendR/reference/bend.md),
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md),
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md),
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


# The eigenvalues before and after bending
autoplot(fit, type = "eigen")
```
