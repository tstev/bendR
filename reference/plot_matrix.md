# Plot a symmetric matrix

Draws one matrix as a heat map, for example the estimates before you
bend them. For a result of
[`bend()`](https://tstev.github.io/bendR/reference/bend.md),
[`plot()`](https://tstev.github.io/bendR/reference/autoplot.bend.md)
shows the matrix before and after bending. It needs the ggplot2 package.

## Usage

``` r
plot_matrix(x, diag_fill = NULL, limit = NULL)
```

## Arguments

- x:

  A symmetric numeric matrix. It may contain `NA`.

- diag_fill:

  The colour of the diagonal, such as `"grey85"`. With `NULL`, the
  default, the colours of the diagonal follow its values.

- limit:

  The absolute value with the darkest colour, a positive number. The
  colours run from `-limit` to `limit`. `NULL`, the default, uses the
  largest absolute value in the plot, without the diagonal when it has a
  `diag_fill`. Give the same `limit` to plots that you want to compare.
  A larger value also gets the darkest colour, with a dark outline.

## Value

A ggplot object, which you can change further.

## Details

The plot shows the lower triangle and the diagonal, with the rows in the
same order as in the printed matrix. Negative values are purple and
positive values amber, darker the further they are from 0. With at most
15 traits, the values are printed in the tiles. A missing element is an
empty tile with a dashed outline.

The values are shown as they are in `x`. To compare the covariances of
traits with different units, plot the correlations, `cov2cor(x)`. To see
how two matrices differ, plot `x - y`.

## The diagonal

The diagonal has the same colour scale as the other elements. That hides
the other elements when the diagonal is much larger, such as the
variances of a covariance matrix. It says nothing when all its values
are 1, as in a correlation matrix. With `diag_fill` the diagonal gets
one colour of its own and doesn't affect the colours of the other
elements.

You can put other values on the diagonal of `x` first, such as the
heritabilities on that of the genetic correlations; see the examples.

## See also

[`tidy_matrix()`](https://tstev.github.io/bendR/reference/tidy_matrix.md)
for the same matrix as a data frame, for your own plots.

Other matrix tools:
[`cor2cov()`](https://tstev.github.io/bendR/reference/cor2cov.md),
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md),
[`is_pd()`](https://tstev.github.io/bendR/reference/is_pd.md),
[`tidy_matrix()`](https://tstev.github.io/bendR/reference/tidy_matrix.md)

## Examples

``` r
plot_matrix(V)


# Genetic correlations, with the heritabilities on the diagonal
x <- RG
diag(x) <- ren_traits$heritability
plot_matrix(x, diag_fill = "grey85")


# The phenotypic minus the genetic correlations
plot_matrix(RP - RG, limit = 1)
```
