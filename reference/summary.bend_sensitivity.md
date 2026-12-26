# Compare the bends of `bend_sensitivity()`

Gives one row per bend, with how far it moved the matrix from the input
and how well-conditioned the result is, to help you choose one.

## Usage

``` r
# S3 method for class 'bend_sensitivity'
summary(object, se = NULL, ...)

# S3 method for class 'summary.bend_sensitivity'
print(x, digits = 3, n = 20, ...)
```

## Arguments

- object:

  The result of
  [`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md).

- se:

  The standard errors to compare the changes with, a symmetric matrix
  the size of the bent matrix and on its scale. `NULL`, the default,
  leaves the comparison out. See "Changes relative to the standard
  errors".

- ...:

  Must be empty for [`summary()`](https://rdrr.io/r/base/summary.html),
  and isn't used by [`print()`](https://rdrr.io/r/base/print.html).

- x:

  A `summary.bend_sensitivity` object.

- digits:

  Number of significant digits to print.

- n:

  The number of bends to print.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `summary.bend_sensitivity`: a list with `dim`, the dimensions of
the matrix, and `type` and `varied` as in the result of
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
and `bends`, a data frame with one row per bend and the columns

- `bend`: its number.

- `method`, `weights`, `fill`, `control`, `converged`, `iterations`: as
  in the result of
  [`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md).

- `relative_distance`: the size of the change as a fraction of that of
  the input, printed as `change`; see "Distance from the input" in
  [`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md).

- `max_change`: the largest absolute change of a correlation, also for a
  (co)variance matrix, printed as `largest`.

- `max_variance_change`: for a (co)variance matrix, the largest absolute
  change of a variance, relative to the input, printed as `variance`.

- `se_rmsd`, `se_over_2`, `se_max_change`: with `se`, the root mean
  square of the changes in standard errors, the number of elements that
  changed by more than 2 standard errors, and the largest change in
  standard errors, printed as `rms SE`, `> 2 SE` and `max SE`.

- `condition`: the condition number, `NA` for a matrix that isn't
  positive-definite.

Filled elements are left out of all changes. A value that doesn't exist,
such as a correlation of a trait without a positive variance, is `NA`.

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly.

## Comparing the bends

The criteria can disagree, so which bend to use depends on what matters
for your analysis. The print method marks the best value of each column
with `*`, among the bends that converged. Values that look the same as
printed are all marked.

- The change as a percentage of the input and the largest change count
  every element alike.
  [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
  finds the nearest correlation matrix in this sense, and weighted bends
  are further away, because they move the imprecise elements more to
  spare the precise ones.

- The changes in standard errors count a change of a precise element
  more than the same change of an imprecise one.
  [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
  finds the nearest matrix in this sense. Nilforooshan (2020) compares
  bending methods on distances of both kinds, and uses the weighted ones
  for weighted bending.

- The condition number is lower when `eps` of the bend method is higher,
  but then the matrix moves further. Give all bends the same limit with
  `bend_control(max_condition = )` to compare their distances fairly.
  See
  [`vignette("condition-number")`](https://tstev.github.io/bendR/articles/condition-number.md).

All distances are from the input, which has errors of its own. They
don't say which bend is closest to the true matrix.

`bends` in the result is a data frame, so you can filter and sort the
bends by your own criteria; see the examples. Then look at one of them
with
[`plot(sens, bend = )`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md),
or take its [`bend()`](https://tstev.github.io/bendR/reference/bend.md)
result from `sens$results`.

## References

Nilforooshan MA (2020). “mbend: An R Package for Bending
Non-Positive-Definite Symmetric Matrices to Positive-Definite.” *BMC
Genetics*, **21**, 97.
[doi:10.1186/s12863-020-00881-z](https://doi.org/10.1186/s12863-020-00881-z)
.

## See also

[`plot()`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md)
and [`print()`](https://rdrr.io/r/base/print.html) of the result of
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
show which correlations depend on the choices.

Other bending functions:
[`autoplot.bend()`](https://tstev.github.io/bendR/reference/autoplot.bend.md),
[`autoplot.bend_sensitivity()`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md),
[`bend()`](https://tstev.github.io/bendR/reference/bend.md),
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md),
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md),
[`tidy.bend()`](https://tstev.github.io/bendR/reference/tidy.bend.md),
[`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md)

## Examples

``` r
sens <- bend_sensitivity(
  RG,
  method = list(
    jorjani = method_jorjani(eps = 0.005),
    scaled_clip = method_scaled_clip(eps = 0.002)
  ),
  weights = list(none = weights_none(), se = weights_hadamard(se = RG_SE)),
  type = "R"
)
#> 2 elements won't move with weights "se", because their multiplier is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
comparison <- summary(sens, se = RG_SE)
comparison
#> <summary.bend_sensitivity> 14x14 correlation matrix
#> ✔ 4 of 4 bends converged
#>   Control  bend_control()
#> 
#> Changes from the input, * is the best of a column
#>     method      weights change  largest  rms SE  > 2 SE  max SE  condition 
#>   1 jorjani     none     11.7%*   0.201*   2.54       8    20.1        507*
#>   2 scaled_clip none     11.7%*   0.201*   2.53       8    20.1        536 
#>   3 jorjani     se       33.0%    0.539    1.42      15    4.18  1,040,000 
#>   4 scaled_clip se       16.1%    0.427   0.811*      2*    3.3*   234,000 
#> # `plot(bend = )` draws one of the bends

# Your own criteria, here a condition number of at most 1000, and then the
# smallest changes in standard errors first
chosen <- subset(comparison$bends, converged & condition <= 1000)
chosen <- chosen[order(chosen$se_rmsd), ]
chosen[c("bend", "method", "weights", "se_rmsd", "condition")]
#>   bend      method weights  se_rmsd condition
#> 2    2 scaled_clip    none 2.534296  535.5869
#> 1    1     jorjani    none 2.538069  506.9359

# The bend() result of the first of them
sens$results[[chosen$bend[1]]]
#> <bend> 14x14 correlation matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_scaled_clip(eps = 0.002)
#>   Weights                     weights_none()
#>   Smallest eigenvalue         -0.506 → 0.00817
#>   Condition number            536
#>   Largest correlation change  0.970 → 0.769  [FSTC, CI]
#> 
#>             MAS    MET     KET   MY305   PY305   FY305    ASCS   ADSCC APROPER
#> MAS      1.0000 0.4175  0.1534  0.1542  0.0552 -0.0303  0.7634  0.6332 -0.1520
#> MET      0.4175 1.0000  0.3459  0.1780  0.1393  0.0357  0.1973  0.1900  0.0118
#> KET      0.1534 0.3459  1.0000  0.0149  0.0250  0.0525  0.0913 -0.0561 -0.0210
#> MY305    0.1542 0.1780  0.0149  1.0000  0.8333  0.6300 -0.0427  0.0905 -0.3911
#> PY305    0.0552 0.1393  0.0250  0.8333  1.0000  0.8106 -0.0731  0.0584 -0.0743
#> FY305   -0.0303 0.0357  0.0525  0.6300  0.8106  1.0000 -0.1123 -0.0144  0.0797
#> ASCS     0.7634 0.1973  0.0913 -0.0427 -0.0731 -0.1123  1.0000  0.8630  0.0194
#> ADSCC    0.6332 0.1900 -0.0561  0.0905  0.0584 -0.0144  0.8630  1.0000 -0.0074
#> APROPER -0.1520 0.0118 -0.0210 -0.3911 -0.0743  0.0797  0.0194 -0.0074  1.0000
#> # 5 more traits: AFATPER, CTFS, FSTC, NUMS, CI
#> # `as.matrix()` gives the whole matrix
#> # `summary()` shows all changes, `plot()` draws them

# The largest change of the correlations you trust most
yields <- c("MY305", "PY305", "FY305")
trusted <- subset(tidy(sens), row %in% yields & col %in% yields)
aggregate(abs(change) ~ bend, data = trusted, FUN = max)
#>   bend abs(change)
#> 1    1  0.07696622
#> 2    2  0.07669298
#> 3    3  0.02052183
#> 4    4  0.01895332
```
