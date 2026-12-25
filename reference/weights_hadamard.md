# Hadamard weighting

Lets less reliable elements of the matrix change more than reliable ones
when bending, as described by Jorjani et al. (2003) . Supply exactly one
of `multipliers`, `n` or `se`.

## Usage

``` r
weights_hadamard(
  multipliers = NULL,
  n = NULL,
  se = NULL,
  scale = TRUE,
  fill_multiplier = 1
)
```

## Arguments

- multipliers:

  How far each element moves towards the target: a symmetric
  non-negative matrix the size of the matrix being bent. 0 keeps an
  element and 1 moves it fully. With `scale = FALSE` the values must be
  at most 1.

- n:

  The number of records (or another measure of reliability) behind each
  element, as in Jorjani et al. (2003) : a symmetric matrix the size of
  the matrix being bent, positive except on the diagonal for a
  correlation matrix.

- se:

  The standard error of each element: a symmetric non-negative matrix
  the size of the matrix being bent.

- scale:

  If `TRUE`, divide the multipliers by their largest value.

- fill_multiplier:

  The multiplier of the elements that were missing and have been filled,
  a number between 0 and 1. See "Filled elements".

## Value

An object of class `bendR_weights`.

## Details

For all three, when the matrix and `mat` both have row and column names,
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) matches them
by name, otherwise by position. For a correlation matrix the diagonal is
never changed, so the diagonal of `n` or `se` isn't used.

## How the multipliers work

Each iteration computes \\M - (M - T) \odot W\\, where \\M\\ is the
current matrix, \\T\\ the target proposed by the bend method, \\W\\ the
matrix of multipliers and \\\odot\\ the element-wise (Hadamard) product.
A multiplier is the fraction of the way an element moves towards the
target. A multiplier of 0 keeps it unchanged, and 1 moves it fully to
the target.

The multipliers are proportional to the sampling variance of each
element, so a less reliable element has a larger multiplier and moves
more. They are not reliabilities, which would be larger for more
reliable elements. From `n` the multipliers are \\1 / n\\; from `se`
they are the sampling variances, \\se^2\\.

With `scale = TRUE` (the default) the multipliers are divided by their
largest value, so the least reliable element moves fully to the target.
Only the ratios between multipliers carry information about reliability,
and scaling speeds up convergence. With `scale = FALSE` the multipliers
are used as they are, for example 0.5 everywhere to move halfway. They
must then be at most 1.

## Outlying weights

Because the multipliers are scaled by their largest value, one outlying
value can freeze all other elements. In the package data `RG_SE`, the
median standard error of the genetic correlations is 0.07. If one of
them were 24.1, a meaningless value for a correlation, a typical element
would get a multiplier of \\0.07^2 / 24.1^2 \approx 8 \times 10^{-6}\\
and barely move. Bending doesn't converge even in 300,000 iterations, so
with the default `max_iter`
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) stops and
warns that an outlying weight may dominate the scaling.

Decide what an outlying standard error means, and handle it explicitly.
If the estimate comes from very little data, cap its standard error at a
plausible maximum. If the correlation was never estimated, set it to
`NA` and fill it; see
[`?fill_missing`](https://tstev.github.io/bendR/reference/fill_missing.md).
Report the choice, because it changes the bent matrix, not only the
number of iterations.

## Standard errors of 0

A standard error of 0 gives a multiplier of 0, so the element doesn't
move at all. That is right for an element that is known exactly, but
standard errors of 0 usually come from rounding. Bending must still make
the matrix positive-definite, so the elements that can't move push all
the change onto the others. In the package data `RP_SE`, rounded to two
decimals, 30 of the 91 standard errors are 0.00. Weighted with them, one
correlation of `RP` changes by 0.13, against 0.03 without weights, and
bending needs 1,249 iterations instead of 104 when they are floored at
0.005.

A standard error printed as 0.00 lies between 0 and 0.005. When standard
errors of 0 come from rounding, floor them at half the rounding unit,
for example `pmax(se, 0.005)` for two decimals, and report that choice.

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) gives a
message when elements won't move, and
[`print()`](https://rdrr.io/r/base/print.html) and
[summary()](https://tstev.github.io/bendR/reference/summary.bend.md) of
the result say how many stayed fixed.

## Filled elements

Filled elements (see
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md))
usually have no number of records or standard error. They get the
multiplier `fill_multiplier`, whatever `multipliers`, `n` or `se` has
there, which may be `NA` at those elements and only there. They are left
out of the scaling by the largest multiplier.

With the default, `fill_multiplier = 1`, a filled element moves fully to
the target, like the least reliable estimate. Use a lower value for a
fill you trust more, such as a published estimate given with
[`fill_value()`](https://tstev.github.io/bendR/reference/fill_value.md);
0 keeps it as it was filled.

## References

Jorjani H, Klei L, Emanuelson U (2003). “A Simple Method for Weighted
Bending of Genetic (Co)variance Matrices.” *Journal of Dairy Science*,
**86**(2), 677–679.
[doi:10.3168/jds.S0022-0302(03)73646-7](https://doi.org/10.3168/jds.S0022-0302%2803%2973646-7)
.

## See also

[`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md)
shows weighted bending on an example matrix, and
[`vignette("weighting")`](https://tstev.github.io/bendR/articles/weighting.md)
how to check and prepare the standard errors.

Other weight methods:
[`weights_none()`](https://tstev.github.io/bendR/reference/weights_none.md)

## Examples

``` r
bend(V, method_jorjani(), weights = weights_hadamard(n = W))
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 428 iterations
#>   Method                      method_jorjani()
#>   Weights                     weights_hadamard(n = W)
#>   Smallest eigenvalue         -18.5 → 1.21e-06
#>   Condition number            320,000,000
#>   Largest correlation change  0.800 → 0.597  [2, 4]
#>   Largest variance change     100 → 101  [3], +0.7%
#> 
#>       [,1]  [,2]  [,3]  [,4]  [,5]
#> [1,] 100.2  94.5  82.9  43.6  39.2
#> [2,]  94.5 100.6  94.0  60.0  45.8
#> [3,]  82.9  94.0 100.7  84.9  73.1
#> [4,]  43.6  60.0  84.9 100.3  94.2
#> [5,]  39.2  45.8  73.1  94.2 100.2
#> # `summary()` shows all changes, `plot()` draws them

# The same bending: 1 / W scaled to a maximum of 1
bend(V, method_jorjani(), weights = weights_hadamard(multipliers = 1 / W))
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 428 iterations
#>   Method                      method_jorjani()
#>   Weights                     weights_hadamard(multipliers = 1/W)
#>   Smallest eigenvalue         -18.5 → 1.21e-06
#>   Condition number            320,000,000
#>   Largest correlation change  0.800 → 0.597  [2, 4]
#>   Largest variance change     100 → 101  [3], +0.7%
#> 
#>       [,1]  [,2]  [,3]  [,4]  [,5]
#> [1,] 100.2  94.5  82.9  43.6  39.2
#> [2,]  94.5 100.6  94.0  60.0  45.8
#> [3,]  82.9  94.0 100.7  84.9  73.1
#> [4,]  43.6  60.0  84.9 100.3  94.2
#> [5,]  39.2  45.8  73.1  94.2 100.2
#> # `summary()` shows all changes, `plot()` draws them

# Cap an outlying standard error at a plausible maximum
se <- RG_SE
se["MAS", "MY305"] <- se["MY305", "MAS"] <- 24.1
bend(RG, method_jorjani(), weights = weights_hadamard(se = pmin(se, 0.3)))
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> 2 elements won't move, because their multiplier is 0.
#> ℹ A small value instead of 0 is usually better, because the other elements now
#>   take all the change.
#> ℹ For standard errors rounded to two decimals, use `pmax(se, 0.005)`.
#> <bend> 14x14 correlation matrix
#> ✔ Positive-definite after 3,292 iterations
#>   Method                      method_jorjani()
#>   Weights                     weights_hadamard(se = pmin(se, 0.3)), 2 elements fixed
#>   Smallest eigenvalue         -0.506 → 1.83e-07
#>   Condition number            19,600,000
#>   Largest correlation change  0.660 → 0.125  [CTFS, CI]
#> 
#>             MAS    MET     KET   MY305   PY305   FY305    ASCS   ADSCC APROPER
#> MAS      1.0000 0.2959  0.1164  0.1734  0.0488 -0.0610  0.7612  0.6853 -0.1354
#> MET      0.2959 1.0000  0.1672  0.1227  0.1019  0.0383  0.1495  0.1062  0.0051
#> KET      0.1164 0.1672  1.0000  0.0128  0.0147  0.0276  0.0768 -0.0273 -0.0151
#> MY305    0.1734 0.1227  0.0128  1.0000  0.9100  0.6791 -0.0436  0.0971 -0.3832
#> PY305    0.0488 0.1019  0.0147  0.9100  1.0000  0.8300 -0.0813  0.0676 -0.0730
#> FY305   -0.0610 0.0383  0.0276  0.6791  0.8300  1.0000 -0.1085  0.0160  0.0815
#> ASCS     0.7612 0.1495  0.0768 -0.0436 -0.0813 -0.1085  1.0000  0.9342  0.0274
#> ADSCC    0.6853 0.1062 -0.0273  0.0971  0.0676  0.0160  0.9342  1.0000 -0.0370
#> APROPER -0.1354 0.0051 -0.0151 -0.3832 -0.0730  0.0815  0.0274 -0.0370  1.0000
#> # 5 more traits: AFATPER, CTFS, FSTC, NUMS, CI
#> # `as.matrix()` gives the whole matrix
#> # `summary()` shows all changes, `plot()` draws them

# Standard errors of 0 from rounding to two decimals: floor them at 0.005
bend(
  RP,
  method = method_jorjani(),
  weights = weights_hadamard(se = pmax(RP_SE, 0.005))
)
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> <bend> 14x14 correlation matrix
#> ✔ Positive-definite after 104 iterations
#>   Method                      method_jorjani()
#>   Weights                     weights_hadamard(se = pmax(RP_SE, 0.005))
#>   Smallest eigenvalue         -0.0422 → 2.84e-06
#>   Condition number            1,040,000
#>   Largest correlation change  0.830 → 0.804  [PY305, FY305]
#> 
#>             MAS      MET       KET   MY305   PY305   FY305     ASCS
#> MAS    1.00e+00  0.00997 -2.16e-06 -0.0197 -0.0292 -0.0300  0.21919
#> MET    9.97e-03  1.00000  4.98e-02 -0.0591 -0.0589 -0.0496  0.00997
#> KET   -2.16e-06  0.04981  1.00e+00  0.0196  0.0097  0.0397  0.00995
#> MY305 -1.97e-02 -0.05907  1.96e-02  1.0000  0.9367  0.7768 -0.11806
#> PY305 -2.92e-02 -0.05887  9.70e-03  0.9367  1.0000  0.8036 -0.11813
#> FY305 -3.00e-02 -0.04959  3.97e-02  0.7768  0.8036  1.0000 -0.11855
#> ASCS   2.19e-01  0.00997  9.95e-03 -0.1181 -0.1181 -0.1186  1.00000
#> # 7 more traits: ADSCC, APROPER, AFATPER, CTFS, FSTC, NUMS, CI
#> # `as.matrix()` gives the whole matrix
#> # `summary()` shows all changes, `plot()` draws them

# A missing correlation has no standard error. It is filled, and moves
# fully to the target
RG_gaps <- RG
RG_SE_gaps <- RG_SE
RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA
RG_SE_gaps["MAS", "MY305"] <- RG_SE_gaps["MY305", "MAS"] <- NA
weights <- weights_hadamard(se = RG_SE_gaps)
bend(RG_gaps, method_jorjani(), weights = weights, fill = fill_mean())
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with `fill_mean()`.
#> 2 elements won't move, because their multiplier is 0.
#> ℹ A small value instead of 0 is usually better, because the other elements now
#>   take all the change.
#> ℹ For standard errors rounded to two decimals, use `pmax(se, 0.005)`.
#> <bend> 14x14 correlation matrix
#> ✔ Positive-definite after 2,472 iterations
#>   Method                      method_jorjani()
#>   Weights                     weights_hadamard(se = RG_SE_gaps), 2 elements fixed
#>   Fill                        fill_mean(), 1 element filled
#>   Smallest eigenvalue         -0.507 → 1.35e-07
#>   Condition number            26,600,000
#>   Largest correlation change  0.660 → 0.124  [CTFS, CI]
#> 
#>           MAS    MET     KET   MY305   PY305   FY305    ASCS   ADSCC
#> MAS    1.0000 0.2960  0.1163  0.1740  0.0491 -0.0607  0.7613  0.6853
#> MET    0.2960 1.0000  0.1672  0.1228  0.1019  0.0383  0.1494  0.1062
#> KET    0.1163 0.1672  1.0000  0.0128  0.0146  0.0276  0.0769 -0.0274
#> MY305  0.1740 0.1228  0.0128  1.0000  0.9100  0.6791 -0.0435  0.0972
#> PY305  0.0491 0.1019  0.0146  0.9100  1.0000  0.8300 -0.0813  0.0675
#> FY305 -0.0607 0.0383  0.0276  0.6791  0.8300  1.0000 -0.1086  0.0159
#> ASCS   0.7613 0.1494  0.0769 -0.0435 -0.0813 -0.1086  1.0000  0.9342
#> ADSCC  0.6853 0.1062 -0.0274  0.0972  0.0675  0.0159  0.9342  1.0000
#> # 6 more traits: APROPER, AFATPER, CTFS, FSTC, NUMS, CI
#> # `as.matrix()` gives the whole matrix
#> # `summary()` shows all changes, `plot()` draws them
```
