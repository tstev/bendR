# Weighting with standard errors

Weighted bending lets precise estimates change less than imprecise ones
(Jorjani et al. 2003). With `weights_hadamard(se = )` the standard
errors decide how much each element moves, so the bent matrix depends on
them as much as on the estimates. This article shows how the standard
errors become weights, what to look for before bending, and what to do
about the two extremes, a standard error far larger than the others and
standard errors of 0.
[`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md)
shows the basic use.
[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
takes standard errors as well, but doesn’t turn them into multipliers;
see “The standard errors in the bend method”.

``` r

library(bendR)
off <- \(x) x[upper.tri(x)]
```

`off()` takes the correlations above the diagonal, each once.

## From standard errors to multipliers

In every iteration, each element moves part of the way towards a
positive-definite target. That part is its *multiplier*, from 0 (keep
the element) to 1 (move it fully). `weights_hadamard(se = )` makes the
multipliers proportional to the squared standard errors, and divides
them by the largest. For the genetic correlations of Ren et al. (2024):

``` r

w <- RG_SE^2 / max(RG_SE^2)
round(quantile(off(w), c(0, 0.25, 0.5, 0.75, 1)), 3)
#>    0%   25%   50%   75%  100% 
#> 0.000 0.013 0.072 0.148 1.000
```

The least precise correlation moves fully to the target, half of them
move less than a tenth as far, and the least moving ones not at all.
Only the ratios between standard errors matter, so one value that is far
off changes all the others. And small multipliers make bending slow:

``` r

fit_none <- bend(RG, method_jorjani(), type = "R")
fit_se <- bend(
  RG,
  method = method_jorjani(),
  weights = weights_hadamard(se = RG_SE),
  type = "R"
)
#> 2 elements won't move, because their multiplier is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
c(unweighted = fit_none$iterations, weighted = fit_se$iterations)
#> unweighted   weighted 
#>          1       2453
```

## Look at the standard errors first

Before bending, look at the largest and the smallest standard errors and
where they are:

``` r

summary(off(RG_SE))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> 0.00000 0.03000 0.07000 0.07582 0.10000 0.26000
which(RG_SE == max(off(RG_SE)) & upper.tri(RG_SE), arr.ind = TRUE)
#>     row col
#> MET   2  14
which(RG_SE == 0 & upper.tri(RG_SE), arr.ind = TRUE)
#>         row col
#> MY305     4   5
#> APROPER   9  10
```

For each extreme, decide whether it is plausible. A standard error of a
correlation above about 0.5 says that the estimate carries almost no
information. One of 0 says that the correlation is known exactly.
Neither is likely for an estimate, so check where such a value comes
from.

## An outlying standard error

Suppose the standard error of one correlation was recorded as 24.1, as a
missing value coded as a number would be:

``` r

se <- RG_SE
se["MAS", "MY305"] <- se["MY305", "MAS"] <- 24.1
quantile(off(se), c(0.5, 0.99, 1))
#>    50%    99%   100% 
#>  0.070  2.644 24.100
```

Scaled by this one value, the multipliers of all other correlations
become tiny. Bending hardly moves them, and doesn’t converge (here with
`max_iter = 1000` to keep it short; it doesn’t with the default of
10,000 either):

``` r

fit_out <- bend(
  RG,
  method = method_jorjani(),
  weights = weights_hadamard(se = se),
  type = "R",
  control = bend_control(max_iter = 1000)
)
#> 2 elements won't move, because their multiplier is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
#> Warning in bend(RG, method = method_jorjani(), weights = weights_hadamard(se = se), : Bending with `method_jorjani()` and `weights_hadamard(se = se)` didn't converge
#> in 1000 iterations.
#> ✖ The result isn't positive-definite: its smallest eigenvalue is -0.4919.
#> ℹ Increase `max_iter` in `bend_control()`.
#> ℹ 2 elements are kept fixed, which can make a positive-definite result
#>   impossible.
#> ℹ The median multiplier is 8.4e-06 times the largest, so most elements barely
#>   move. One very large weight may dominate the scaling; see
#>   `weights_hadamard()`.
```

The warning points at the cause.

Decide what an outlying standard error means, and handle it explicitly.
If the estimate comes from very little data, cap its standard error at a
plausible maximum. If the correlation was never estimated, set it to
`NA` and fill it; see
[`?fill_missing`](https://tstev.github.io/bendR/reference/fill_missing.md).
Report the choice, because it changes the bent matrix, not only the
number of iterations.

Suppose the estimate comes from very little data, and cap its standard
error just above the largest of the others:

``` r

fit_cap <- bend(
  RG,
  method = method_jorjani(),
  weights = weights_hadamard(se = pmin(se, 0.3)),
  type = "R"
)
#> 2 elements won't move, because their multiplier is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
fit_cap$iterations
#> [1] 3292
```

## Standard errors of 0

A standard error of 0 gives a multiplier of 0, so the element doesn’t
move at all. That is right for an element that is known exactly, but
standard errors of 0 usually come from rounding. The phenotypic
correlations of Ren et al. (2024) are estimated from many records, and
their standard errors are published with two decimals:

``` r

table(off(RP_SE))
#> 
#>    0 0.01 0.02 
#>   30   60    1
```

Bending must still make the matrix positive-definite, so the
correlations that can’t move push all the change onto the others.

A standard error printed as 0.00 lies between 0 and 0.005. When standard
errors of 0 come from rounding, floor them at half the rounding unit,
for example `pmax(se, 0.005)` for two decimals, and report that choice.

Compare bending without weights, with the published standard errors, and
with those of 0 floored at 0.005:

``` r

fits <- list(
  unweighted = bend(RP, method_jorjani(), type = "R"),
  published = bend(
    RP,
    method = method_jorjani(),
    weights = weights_hadamard(se = RP_SE),
    type = "R"
  ),
  floored = bend(
    RP,
    method = method_jorjani(),
    weights = weights_hadamard(se = pmax(RP_SE, 0.005)),
    type = "R"
  )
)
#> 30 elements won't move, because their multiplier is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
zero <- off(RP_SE) == 0
change <- \(fit) abs(off(as.matrix(fit)) - off(RP))
data.frame(
  iterations = sapply(fits, \(fit) fit$iterations),
  largest_zero_se = sapply(fits, \(fit) round(max(change(fit)[zero]), 3)),
  largest_other = sapply(fits, \(fit) round(max(change(fit)[!zero]), 3))
)
#>            iterations largest_zero_se largest_other
#> unweighted          1           0.027         0.022
#> published        1249           0.000         0.129
#> floored           104           0.020         0.026
```

With the published standard errors, the correlations with a standard
error of 0 keep their values, and one of the others changes about five
times as much as without weights. Floored at 0.005, the changes are
about the size of those without weights, and bending needs far fewer
iterations than with the published standard errors.

Rounding also limits what the weights can say. Most of the other
standard errors of `RP_SE` are 0.01, which can be anything from 0.005 to
0.015, so their squares, and so their multipliers, can differ by a
factor of 9. With standard errors this coarse, weighting adds little
information, and bending without weights is a reasonable alternative.

## The standard errors in the bend method

[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
has its own `se` argument. It finds the positive-definite matrix with
the smallest sum of squared changes, each divided by the squared
standard error, and is used without `weights`. This is what the two
extremes do to it:

- **An outlying standard error** doesn’t slow down the other elements,
  because nothing is divided by the largest one. That element can take
  almost any value.
- **A standard error of 0** keeps the element as it is, as with
  [`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md).
  The advice to floor rounded standard errors is the same.

With the standard error of 24.1 from “An outlying standard error”:

``` r

fit_near <- bend(
  RG,
  method = method_weighted_nearest(se = pmax(se, 0.005)),
  type = "R"
)
fit_near[c("converged", "iterations")]
#> $converged
#> [1] TRUE
#> 
#> $iterations
#> [1] 150
c(
  before = RG["MAS", "MY305"],
  after = as.matrix(fit_near)["MAS", "MY305"]
)
#>   before    after 
#> 0.140000 0.210454
```

## Compare the choices

Whether to weight, and how to treat the extremes, are choices that
change the bent matrix, not only the number of iterations.
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
bends once for each choice and shows how much each correlation depends
on them:

``` r

bend_sensitivity(
  RP,
  method = method_jorjani(),
  weights = list(
    floored = weights_hadamard(se = pmax(RP_SE, 0.005)),
    published = weights_hadamard(se = RP_SE),
    none = weights_none()
  ),
  type = "R"
)
#> 30 elements won't move with weights "published", because their multiplier is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
#> <bend_sensitivity> 14x14 correlation matrix
#> ✔ 3 of 3 bends converged
#>   Varied        weights (3)
#>   Median range  0.00204
#> 
#> Range of the correlations, largest first
#>                      all weights
#>   [CTFS, CI]      0.1226  0.1226
#>   [PY305, FY305]  0.0580  0.0580
#>   [MY305, FY305]  0.0574  0.0574
#>   [ASCS, ADSCC]   0.0517  0.0517
#>   [APROPER, FSTC] 0.0301  0.0301
#> # 86 more in `$range`
#> # `summary()` compares the bends, `plot()` draws the ranges
```

Most correlations hardly depend on the choice, but a few do, by up to
the widest range shown by
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md).
Report the choice you made, and why.

## Summary

- `weights_hadamard(se = )` moves each element in proportion to its
  squared standard error, scaled by the largest one. Only the ratios
  matter.
- Look at the largest and the smallest standard errors before bending.
- One outlying standard error freezes all other elements. Cap it at a
  plausible maximum, or set the estimate to `NA` and fill it.
- Standard errors of 0 freeze their elements and push the change onto
  the others. When they come from rounding, floor them at half the
  rounding unit, such as `pmax(se, 0.005)` for two decimals.
- Coarsely rounded standard errors carry little information; consider
  bending without weights.
- Compare the choices with
  [`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
  and report them.

## References

Jorjani, H., L. Klei, and U. Emanuelson. 2003. “A Simple Method for
Weighted Bending of Genetic (Co)variance Matrices.” *Journal of Dairy
Science* 86 (2): 677–79.
<https://doi.org/10.3168/jds.S0022-0302(03)73646-7>.

Ren, Xiaoli, Haibo Lu, Yachun Wang, et al. 2024. “Phenotypic and Genetic
Analyses of Mastitis, Endometritis, and Ketosis on Milk Production and
Reproduction Traits in Chinese Holstein Cattle.” *Animals* 14 (16):
2372. <https://doi.org/10.3390/ani14162372>.
