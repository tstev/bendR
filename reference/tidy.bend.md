# The data behind a bend result

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives the
result of [`bend()`](https://tstev.github.io/bendR/reference/bend.md) or
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
as a data frame with one row per pair of traits, per trait or per
eigenvalue, for filtering, tables and your own plots.

## Usage

``` r
# S3 method for class 'bend'
tidy(x, type = c("correlations", "covariances", "variances", "eigen"), ...)

# S3 method for class 'bend_sensitivity'
tidy(x, ...)
```

## Arguments

- x:

  A `bend` result from
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md), or the
  result of
  [`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md).

- type:

  What each row describes:

  - `"correlations"` (the default): a pair of traits, with its
    correlation. A (co)variance matrix is converted to correlations, as
    in the plots.

  - `"covariances"`: a pair of traits, with its covariance as it is in
    the (co)variance matrix.

  - `"variances"`: a trait of a (co)variance matrix.

  - `"eigen"`: an eigenvalue.

- ...:

  Must be empty.

## Value

A data frame. For a `bend` result its columns depend on `type`:

- `"correlations"` and `"covariances"`: `row`, `col`, `input`, `result`,
  `change` and `filled`, as in "Columns for pairs of traits".

- `"variances"`: `trait`, the variances `before` and `after` bending,
  and their `relative` change, which is `NA` when the variance before
  bending isn't positive.

- `"eigen"`: `rank`, 1 for the largest eigenvalue, and the eigenvalues
  `before` and `after` bending.

For the result of
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
it has one row per pair of traits for each bend, with `bend`, the number
of the bend; `method`, `weights`, `fill` and `control`, the labels of
its choices; and the correlations `row`, `col`, `input`, `result` and
`change`.

The iterations of a bend are already a data frame, `trace` in the result
of [`bend()`](https://tstev.github.io/bendR/reference/bend.md).

## Columns for pairs of traits

Each pair of traits has one row, in the order of the matrix, without the
diagonal.

- `row`, `col`: the two traits, as factors with their levels in the
  order of the matrix. Without row and column names they are the row and
  column numbers.

- `input`: the value before bending, `NA` for a missing element.

- `result`: the value after bending.

- `change`: `result` minus `input`.

- `filled`: the value that a missing element was filled with, `NA` for
  all other elements.

A correlation needs positive variances. For a (co)variance matrix with a
variance that isn't positive, the correlations of that trait are `NA`.

## See also

[`tidy_matrix()`](https://tstev.github.io/bendR/reference/tidy_matrix.md)
for a matrix.

Other bending functions:
[`autoplot.bend()`](https://tstev.github.io/bendR/reference/autoplot.bend.md),
[`autoplot.bend_sensitivity()`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md),
[`bend()`](https://tstev.github.io/bendR/reference/bend.md),
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md),
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md),
[`summary.bend_sensitivity()`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md),
[`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md)

## Examples

``` r
fit <- bend(RG, method_jorjani(), type = "R")

# The correlations that changed most
changes <- tidy(fit)
head(changes[order(-abs(changes$change)), ])
#>      row   col input      result     change filled
#> 90  FSTC    CI  0.97  0.77283554 -0.1971645     NA
#> 13   MAS    CI  0.64  0.45520437 -0.1847956     NA
#> 76 ADSCC    CI -0.23 -0.06360007  0.1663999     NA
#> 88  CTFS    CI  0.66  0.51488142 -0.1451186     NA
#> 7    MAS ADSCC  0.76  0.63553706 -0.1244629     NA
#> 63 FY305    CI  0.56  0.43581759 -0.1241824     NA

# The variances of a covariance matrix
tidy(bend(V, method_jorjani(), type = "V"), type = "variances")
#>   trait before    after   relative
#> 1     1    100 103.1692 0.03169180
#> 2     2    100 106.4973 0.06497343
#> 3     3    100 102.3135 0.02313547
#> 4     4    100 106.4973 0.06497343
#> 5     5    100 103.1692 0.03169180

# The bent correlation of two traits in every bend
sens <- bend_sensitivity(
  RG,
  method = method_jorjani(),
  weights = list(none = weights_none(), se = weights_hadamard(se = RG_SE)),
  type = "R"
)
#> 2 elements won't move with weights "se", because their multiplier is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
subset(tidy(sens), row == "FSTC" & col == "CI")
#>     bend           method weights        fill        control  row col input
#> 90     1 method_jorjani()    none fill_none() bend_control() FSTC  CI  0.97
#> 181    2 method_jorjani()      se fill_none() bend_control() FSTC  CI  0.97
#>        result     change
#> 90  0.7728355 -0.1971645
#> 181 0.9528510 -0.0171490
```
