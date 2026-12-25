# Plot how much the bent correlations depend on the choices

Shows the range of each correlation over the bends of
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
for the correlations that depend most on the choices, or, with `bend`,
how one of the bends changed the matrix.
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object that you can change further;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it. Both
need the ggplot2 package.

## Usage

``` r
# S3 method for class 'bend_sensitivity'
autoplot(object, n = NULL, bend = NULL, ...)

# S3 method for class 'bend_sensitivity'
plot(x, n = NULL, bend = NULL, ...)
```

## Arguments

- object, x:

  The result of
  [`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md).

- n:

  The number of pairs of traits to show, by default 15. Make the figure
  taller for many more than that. It can't be used with `bend`.

- bend:

  The number of a bend, as in `bends` of the result and in
  [`summary()`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md),
  to plot only that one. `NULL`, the default, shows the ranges over all
  bends.

- ...:

  With `bend`, the arguments of
  [`autoplot()`](https://tstev.github.io/bendR/reference/autoplot.bend.md)
  of a [`bend()`](https://tstev.github.io/bendR/reference/bend.md)
  result, such as `type` and `se`. Otherwise it must be empty.

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it and
returns `x` invisibly.

## Details

Each row is a pair of traits, the widest range first. The bar runs from
the lowest to the highest correlation over all bends. The circle is the
correlation in the reference bend, which uses the first entry of each
list, and the triangle is the one in the input. An element that was
missing has no value in the input, so it has no triangle, and its label
says "(filled)".

A (co)variance matrix is shown as correlations. The ranges are those of
`range$all` in the result. To see which choice a correlation depends on,
print the result, or look at the other matrices in `range`.

The ranges don't say which bend to use. Compare the bends with
[`summary()`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md),
and look at one of them with `bend`.

## See also

[`tidy()`](https://tstev.github.io/bendR/reference/tidy.bend.md) for the
correlations in every bend as a data frame.

Other bending functions:
[`autoplot.bend()`](https://tstev.github.io/bendR/reference/autoplot.bend.md),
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

sens <- bend_sensitivity(
  RG,
  method = method_jorjani(),
  weights = list(none = weights_none(), se = weights_hadamard(se = RG_SE)),
  type = "R"
)
#> 2 elements won't move with weights "se", because their multiplier is 0.
#> ℹ A small value instead of 0 is usually better, because the other elements now
#>   take all the change.
#> ℹ For standard errors rounded to two decimals, use `pmax(se, 0.005)`.
autoplot(sens)


# Only the 5 widest ranges
autoplot(sens, n = 5)


# What the second bend changed
autoplot(sens, bend = 2, type = "difference")
```
