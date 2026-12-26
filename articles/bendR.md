# Getting started

Genetic parameters are estimated with error, often in several analyses
or from limited data. The estimated covariance or correlation matrix can
then fail to be positive-definite (PD). It has a negative eigenvalue,
which implies a negative variance for some combination of traits, so it
can’t be used in a mixed model.

*Bending* changes the matrix as little as possible to make it PD. This
article bends a small example matrix, then a published correlation
matrix step by step, and shows how to choose the settings.

``` r

library(bendR)
```

## A first example

`V` is the small covariance matrix for five traits that Jorjani et al.
(2003) use to illustrate bending. A PD matrix has only positive
eigenvalues, and `V` has two negative ones:

``` r

V
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]  100   95   80   40   40
#> [2,]   95  100   95   80   40
#> [3,]   80   95  100   95   80
#> [4,]   40   80   95  100   95
#> [5,]   40   40   80   95  100
round(eigen(V)$values, 2)
#> [1] 399.48  98.52  23.65  -3.12 -18.52
is_pd(V)
#> [1] FALSE
```

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) returns a PD
matrix close to `V`, with the bend method you give it. There is no
default method. The first examples use
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
and “Choose a method” compares it with the others.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) detects that
`V` is a (co)variance matrix, so you don’t need to give the `type`:

``` r

fit_v <- bend(V, method_jorjani())
fit_v
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_jorjani()
#>   Weights                     weights_none()
#>   Smallest eigenvalue         -18.5 → 0.0001
#>   Condition number            3,990,000
#>   Largest correlation change  0.800 → 0.696  [2, 4]
#>   Largest variance change     100 → 106  [2], +6.5%
#> 
#>       [,1]  [,2]  [,3]  [,4]  [,5]
#> [1,] 103.2  90.8  79.5  44.5  37.1
#> [2,]  90.8 106.5  94.2  74.1  44.5
#> [3,]  79.5  94.2 102.3  94.2  79.5
#> [4,]  44.5  74.1  94.2 106.5  90.8
#> [5,]  37.1  44.5  79.5  90.8 103.2
#> # `summary()` shows all changes, `plot()` draws them
```

The printed header shows that the result is PD after one iteration, and
that the smallest eigenvalue went from -18.52 to 0.0001. It also shows
the correlation and the variance that changed the most, with the traits
they belong to. Use `as.matrix(fit_v)` to get the bent matrix, and
`summary(fit_v)` to see all changes.

An element estimated from many animals should change less than one
estimated from few. `W` holds the number of animals behind each element
of `V`, from 1000 for the variances to 5 for the covariance of traits 2
and 4. Pass it with
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md):

``` r

W
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,] 1000  500   20   50  200
#> [2,]  500 1000  500    5   50
#> [3,]   20  500 1000   20   20
#> [4,]   50    5   20 1000  200
#> [5,]  200   50   20  200 1000
fit_vw <- bend(
  V,
  method_jorjani(),
  weights = weights_hadamard(n = W),
  type = "V"
)
round(as.matrix(fit_vw) - V, 2)
#>       [,1]   [,2]   [,3]   [,4]  [,5]
#> [1,]  0.16  -0.48   2.94   3.57 -0.82
#> [2,] -0.48   0.62  -1.02 -20.00  5.85
#> [3,]  2.94  -1.02   0.70 -10.11 -6.87
#> [4,]  3.57 -20.00 -10.11   0.31 -0.77
#> [5,] -0.82   5.85  -6.87  -0.77  0.18
```

Without weights, the variances changed by up to 6.5. With weights, they
change by at most 0.7. The covariance of traits 1 and 2, from 500
animals, goes from 95 to 94.5 instead of 90.8. The covariance of traits
2 and 4, from only 5 animals, takes up the change and goes from 80 to 60
instead of 74.1, as in Jorjani et al. (2003).

## A published correlation matrix

Ren et al. (2024) estimated the genetic correlations between 14 disease,
milk production, milk quality and reproduction traits of Chinese
Holstein cows. They estimated each correlation in a separate two-trait
model, so the correlations were never constrained to fit together. `RG`
holds them as published, `RG_SE` their standard errors, and `ren_traits`
the names of the traits:

``` r

ren_traits[, c("trait", "name")]
#>      trait                                                 name
#> 1      MAS                                             Mastitis
#> 2      MET                                         Endometritis
#> 3      KET                                              Ketosis
#> 4    MY305                                     305-d milk yield
#> 5    PY305                                  305-d protein yield
#> 6    FY305                                      305-d fat yield
#> 7     ASCS              Average somatic cell score in lactation
#> 8    ADSCC Average differential somatic cell count in lactation
#> 9  APROPER              Average protein percentage in lactation
#> 10 AFATPER                  Average fat percentage in lactation
#> 11    CTFS               Interval from calving to first service
#> 12    FSTC            Interval from first service to conception
#> 13    NUMS                                   Number of services
#> 14      CI                                     Calving interval
round(eigen(RG)$values, 3)
#>  [1]  4.732  2.760  1.822  1.466  1.387  0.850  0.629  0.526  0.420  0.100
#> [11]  0.038 -0.077 -0.146 -0.506
```

`RG` has three negative eigenvalues. Bend it, and say with `type = "R"`
that it is a correlation matrix, so that its diagonal stays 1:

``` r

fit <- bend(RG, method_jorjani(), type = "R")
summary(fit)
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
#> Distance from the input
#>   Frobenius norm  0.717, 11.4% of the input
#>   Spectral norm   0.53, the largest for a trait combination
```

The largest change is to the correlation between the calving interval
(`CI`) and the interval from first service to conception (`FSTC`). Most
of the problems of `RG` involve `CI`, because it is the sum of `FSTC`
and two other traits; see
[`?matrices_ren`](https://tstev.github.io/bendR/reference/matrices_ren.md).

## Change reliable elements less

Weight the bending with the standard errors, so that precise
correlations change less than imprecise ones. Look at the standard
errors first:

``` r

summary(RG_SE[upper.tri(RG_SE)])
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> 0.00000 0.03000 0.07000 0.07582 0.10000 0.26000
round(RG_SE["CI", ], 2)
#>     MAS     MET     KET   MY305   PY305   FY305    ASCS   ADSCC APROPER AFATPER 
#>    0.13    0.26    0.22    0.11    0.15    0.14    0.14    0.22    0.13    0.14 
#>    CTFS    FSTC    NUMS      CI 
#>    0.18    0.01    0.10    0.00
```

The correlations of `CI` are among the least precise, except the one
with `FSTC`, whose standard error is only 0.01. A few standard errors
are rounded to 0.00, and those correlations won’t change at all;
[`vignette("weighting")`](https://tstev.github.io/bendR/articles/weighting.md)
explains how to handle that. Compare the changes to the correlations of
`CI` without and with weights:

``` r

fit_w <- bend(
  RG,
  method = method_jorjani(),
  weights = weights_hadamard(se = RG_SE),
  type = "R"
)
#> 2 elements won't move, because their multiplier is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
changes <- rbind(
  unweighted = as.matrix(fit)["CI", ] - RG["CI", ],
  weighted = as.matrix(fit_w)["CI", ] - RG["CI", ]
)
round(changes, 2)
#>              MAS   MET   KET MY305 PY305 FY305  ASCS ADSCC APROPER AFATPER
#> unweighted -0.18 -0.01 -0.07 -0.11 -0.09 -0.12 -0.05  0.17    0.10    0.08
#> weighted   -0.43 -0.19 -0.36 -0.46 -0.42 -0.36 -0.07  0.24    0.32    0.29
#>             CTFS  FSTC  NUMS CI
#> unweighted -0.15 -0.20 -0.10  0
#> weighted   -0.54 -0.02  0.03  0
```

With weights, the precise correlation with `FSTC` barely moves, and the
imprecise correlations of `CI` take up the change. In total the matrix
changes more, from 11% to 33% relative to `RG`. Weighting puts the
change where the estimates are least reliable, but it doesn’t make it
smaller.

Give the standard errors to
[`summary()`](https://rdrr.io/r/base/summary.html) to see whether the
changes are within the estimation error:

``` r

in_se <- rbind(
  unweighted = unlist(summary(fit, se = RG_SE)$se[c("over_2", "max_change")]),
  weighted = unlist(summary(fit_w, se = RG_SE)$se[c("over_2", "max_change")])
)
round(in_se, 1)
#>            over_2 max_change
#> unweighted      7       19.7
#> weighted       15        4.1
```

`over_2` is the number of correlations that changed by more than 2
standard errors, and `max_change` the largest change in standard errors.
With weights more correlations pass 2 standard errors, but none is as
far off as the correlation of `CI` with `FSTC` is without weights.
`summary(fit, se = RG_SE)` prints these numbers with the other changes.

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives the
changes as a data frame, with one row per pair of traits. Use it to list
the correlations that changed most:

``` r

changes <- tidy(fit_w)
head(changes[order(-abs(changes$change)), ], 5)
#>      row col input     result     change filled
#> 88  CTFS  CI  0.66 0.12445373 -0.5355463     NA
#> 46 MY305  CI  0.73 0.27437250 -0.4556275     NA
#> 13   MAS  CI  0.64 0.20920364 -0.4307964     NA
#> 55 PY305  CI  0.55 0.12811333 -0.4218867     NA
#> 36   KET  CI  0.44 0.07749937 -0.3625006     NA
```

## Plot the result

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows where
bending changed the matrix; it needs the ggplot2 package. With
`type = "difference"` it shows the result minus the input, as a heat map
of the lower triangle:

``` r

plot(fit, type = "difference")
```

![Heat map of the change from bending RG without weights. The changes
are small and mostly in the row of CI, the largest a fall of the
correlation of CI with
FSTC.](bendR_files/figure-html/plot-difference-1.png)

``` r

plot(fit_w, type = "difference")
```

![Heat map of the change from bending RG with weights. The correlation
of CI with FSTC barely changes, and the other correlations of CI change
much more, down to
-0.54.](bendR_files/figure-html/plot-difference-2.png)

Each plot scales its colours to its own largest change, so compare the
legends too.

`type = "se"` shows the same changes against the standard errors:

``` r

plot(fit, type = "se", se = RG_SE)
```

![Scatter plot of the change of each correlation against its standard
error, after bending without weights. The changes depend little on the
standard error. 7 of 89 correlations are above the line of 2 standard
errors, all with a standard error of at most 0.04. The correlation of
FSTC with CI is far above it, with a change of 0.20 and a standard error
of 0.01.](bendR_files/figure-html/plot-se-1.png)

``` r

plot(fit_w, type = "se", se = RG_SE)
```

![The same plot after bending with weights. The changes grow with the
standard error, and the correlations with a small standard error change
little. 15 of 89 correlations are above the line of 2 standard
errors.](bendR_files/figure-html/plot-se-2.png)

Without weights, a few precise correlations change by many standard
errors. With weights, the changes grow with the standard errors, as
intended.

`type = "eigen"` shows the eigenvalues before and after bending. Bending
lifted the three negative eigenvalues just above 0 and left the others
almost as they were:

``` r

plot(fit, type = "eigen")
```

![Line chart of the 14 eigenvalues of RG before and after bending, from
the largest to the smallest. The three negative eigenvalues before
bending are just above 0 after it; the others barely
change.](bendR_files/figure-html/plot-eigen-1.png)

`plot(fit)` shows the input and the result side by side; see
[`?autoplot.bend`](https://tstev.github.io/bendR/reference/autoplot.bend.md)
for all the types.

[`plot_matrix()`](https://tstev.github.io/bendR/reference/plot_matrix.md)
draws any symmetric matrix, also one that was never bent. The diagonal
of a correlation matrix is always 1, so you can use it for something
else, such as the heritabilities that Ren et al. (2024) estimated for
the same traits:

``` r

x <- RG
diag(x) <- ren_traits$heritability
plot_matrix(x, diag_fill = "grey85")
```

![Heat map of the genetic correlations in RG, with the heritabilities in
grey tiles on the diagonal. The three yield traits are strongly
correlated with each other, and so are FSTC, NUMS and CI. The
heritabilities of the disease and reproduction traits are at most 0.09,
those of the milk traits 0.13 to
0.58.](bendR_files/figure-html/plot-matrix-1.png)

## Check the condition number

A matrix can be PD and still be nearly singular, which makes it unstable
to invert, for example in the mixed model equations. The *condition
number* $`\kappa = \lambda_{\max} / \lambda_{\min}`$, the largest
eigenvalue divided by the smallest, measures this. The smaller it is,
the better:

``` r

summary(fit)$condition
#>   before    after 
#>       NA 25338.53
summary(fit_w)$condition
#>   before    after 
#>       NA 11188422
```

Both results are PD, but their condition numbers are about 25,000 and
11,000,000.
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
raises the negative eigenvalues only to a small floor, `eps` (default
`1e-4`).

Ask for a limit with `max_condition`, and raise `eps` to match. The
examples here use 1000;
[`vignette("condition-number")`](https://tstev.github.io/bendR/articles/condition-number.md)
explains what a suitable limit depends on.

[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
floors the eigenvalues at `eps`, in the units of the matrix, so its
target has a condition number of about the largest eigenvalue divided by
`eps`. For a (co)variance matrix, choose `eps` around twice the largest
eigenvalue divided by `max_condition`. For a correlation matrix, choose
half that, because the method floors the eigenvalues of a correlation
matrix at `2 * eps`.

The largest eigenvalue of `RG` is about 4.7, so for this correlation
matrix `eps` is about 0.005:

``` r

fit_c <- bend(
  RG,
  method = method_jorjani(eps = 0.005),
  weights = weights_hadamard(se = RG_SE),
  type = "R",
  control = bend_control(max_condition = 1000)
)
#> 2 elements won't move, because their multiplier is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
summary(fit_c)$condition
#>   before    after 
#>       NA 998.2004
```

The condition number falls to 998, while the relative change from `RG`
only goes from 32.7% to 33.5%.
[`vignette("condition-number")`](https://tstev.github.io/bendR/articles/condition-number.md)
explains why the condition number matters.

## Choose a method

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) has no
default method, because the methods differ in what they change and in
what they can do:

| Method | Negative and small eigenvalues | Weights | Variances of a covariance matrix |
|----|----|----|----|
| [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md) | raised to `eps`, in the units of the matrix | yes | can change |
| [`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md) | raised to `eps` times the largest eigenvalue | yes | can change |
| [`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md) | negative ones replaced by small positive values | rarely converges | can change |
| [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md) | raised to `eps`, on the correlation scale | no | kept |
| [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md) | raised to `eps`, on the correlation scale | its own standard errors | can change, or kept with a standard error of 0 |

Two articles on the website tell you more. [How the bend methods
work](https://tstev.github.io/bendR/articles/bend-methods.html) follows
a small matrix through each method, and [How the bend methods compare in
a simulation](https://tstev.github.io/bendR/articles/simulation.html)
shows how close they came to a known true matrix.

The examples so far used
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md).
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
has a floor that follows the scale of the matrix. All traits share that
floor, so if you have a covariance matrix with very different variances,
bend its correlation matrix instead, as in
[`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md).
Here, an `eps` of `2e-3` gives a target with a condition number of 500,
half of `max_condition`:

``` r

fit_sc <- bend(
  RG,
  method = method_scaled_clip(eps = 2e-3),
  weights = weights_hadamard(se = RG_SE),
  type = "R",
  control = bend_control(max_condition = 1000)
)
#> 2 elements won't move, because their multiplier is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
summary(fit_sc)$condition
#>   before    after 
#>       NA 998.0888
```

Both methods give a condition number below 1000, but here
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
changes `RG` less, by 16% instead of 34%. Look at both for your own
matrix.

[`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md)
works well without weights but rarely converges with them, as on `V`:

``` r

fit_sw <- bend(
  V,
  method = method_schaeffer(),
  weights = weights_hadamard(n = W),
  type = "V"
)
#> Warning in bend(V, method = method_schaeffer(), weights = weights_hadamard(n = W), : Bending with `method_schaeffer()` and `weights_hadamard(n = W)` stalled at
#> iteration 967 before converging.
#> ✖ The result isn't positive-definite: its smallest eigenvalue is -5.105e-11.
#> ℹ The matrix no longer changes, so more iterations won't help. Try another bend
#>   method or other weights.
```

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) warns that
the iteration stalled before the matrix became PD; see
[`?method_schaeffer`](https://tstev.github.io/bendR/reference/method_schaeffer.md)
for why. To weight the bending, use
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
or
[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md).

[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
finds the nearest correlation matrix whose eigenvalues are at least
`eps`, nearest in the Frobenius norm. It iterates until the matrix no
longer changes, not just until it is PD, and can’t be weighted.

``` r

fit_h <- bend(RG, method = method_higham(), type = "R")
fit_h$iterations
#> [1] 28
```

Unweighted, it changes `RG` by 10.5%, against 11.4% for unweighted
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md).
A (co)variance matrix keeps its variances; see
[`?method_higham`](https://tstev.github.io/bendR/reference/method_higham.md).

[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
finds the nearest matrix as well, but counts each change in standard
errors. You give those to the method instead of to `weights`. Two of
them are rounded to 0.00, so they are floored at 0.005 here:

``` r

se <- pmax(RG_SE, 0.005)
fit_wn <- bend(RG, method = method_weighted_nearest(se = se), type = "R")
fit_wn$iterations
#> [1] 128
in_se <- rbind(
  higham = unlist(summary(fit_h, se = se)$se[c("over_2", "max_change")]),
  weighted_nearest = unlist(
    summary(fit_wn, se = se)$se[c("over_2", "max_change")]
  )
)
round(in_se, 1)
#>                  over_2 max_change
#> higham                9       14.9
#> weighted_nearest      2        3.3
```

It changes `RG` more than
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md),
by 14.8%, but fewer correlations change by more than 2 standard errors.

## Round the result

The bent matrix is often used with a limited number of digits, for
example in the parameter file of the software that estimates breeding
values. Rounding can undo the bend. The smallest eigenvalue of `fit` is
only 0.000173, and rounded to three decimals the matrix is no longer PD:

``` r

is_pd(round(as.matrix(fit), 3))
#> [1] FALSE
```

With `digits`,
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) checks the
matrix as it is rounded, and returns it rounded. A correlation matrix is
rounded to decimals and a (co)variance matrix to significant digits,
unless you choose with `rounding`:

``` r

fit_d <- bend(
  RG,
  method = method_scaled_clip(eps = 2e-3),
  weights = weights_hadamard(se = RG_SE),
  type = "R",
  control = bend_control(max_condition = 1000, digits = 3)
)
#> 2 elements won't move, because their multiplier is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
is_pd(as.matrix(fit_d))
#> [1] TRUE
```

Rounding never makes bending easier, so with fewer digits, raise `eps`;
“Rounding the result” in
[`?bend_control`](https://tstev.github.io/bendR/reference/bend_control.md)
has rules of thumb. Write the matrix with the same digits:

``` r

file <- tempfile()
write_matrix(fit_d, file)
head(readLines(file), 4)
#> [1] "1.000"                   "0.428 1.000"            
#> [3] "0.150 0.346 1.000"       "0.169 0.167 0.019 1.000"
```

[`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md)
writes the full lower triangle by default, or `form = "sparse"` for one
line per element, and it warns when the values as written are not
positive-definite.

## Fill missing elements

A matrix assembled from separate analyses can lack elements, when no
analysis estimated the correlation between two traits. Bending can’t
supply them, so
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) stops when
the matrix has `NA` unless you give a fill method.
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md)
uses what the known correlations say about the missing one. Remove one
correlation of `RG` to see how it works:

``` r

RG_gaps <- RG
RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA

fit_filled <- bend(RG_gaps, method_jorjani(), fill = fill_trio(), type = "R")
#> Filled 1 missing element with `fill_trio()`.
summary(fit_filled)$filled
#>   row   col    filled    result       lower     upper
#> 1 MAS MY305 0.2052588 0.2004593 -0.05794364 0.4684613
```

The known correlations only allow a value between `lower` and `upper`
for the missing one, and
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md)
starts from the middle of that interval. Bending then moves the filled
value like any other element. `fit_filled$input` is the matrix as given,
`fit_filled$filled` the matrix after filling, and `fit_filled$result`
the bent matrix.

A filled value is an assumption, not an estimate. Report which elements
were filled and how.

[`?fill_missing`](https://tstev.github.io/bendR/reference/fill_missing.md)
lists the fill methods and shows how to look at the filled values before
bending.

## Check how much your choices matter

Bending involves choices: whether to weight, how to fill, and which
method and floor to use.
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
bends once for every combination of the choices you give it, and shows
how much the result depends on each;
[`summary()`](https://rdrr.io/r/base/summary.html) then compares the
bends so that you can choose one. See
[`vignette("choices")`](https://tstev.github.io/bendR/articles/choices.md)
for the missing element, the weights and the bend method of `RG`.

## Summary

- [`bend()`](https://tstev.github.io/bendR/reference/bend.md) makes a
  covariance or correlation matrix PD, with the bend method you choose.
  Give `type = "R"` for a correlation matrix, and check the change with
  [`summary()`](https://rdrr.io/r/base/summary.html).
- Weight the bending with `weights_hadamard(se = )` or `n =` so that
  reliable elements change less. Look at the standard errors first; see
  [`vignette("weighting")`](https://tstev.github.io/bendR/articles/weighting.md).
- See where bending changed the matrix with
  `plot(fit, type = "difference")`, and the eigenvalues with
  `type = "eigen"`.
- Bound the condition number with `bend_control(max_condition = )`, and
  choose `eps` of the bend method to match.
- Set `bend_control(digits = )` to the number of digits you will write
  the matrix with, so that it is still PD as written.
- Write the result with
  [`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md),
  as its lower triangle or as lines of row, column and value, with the
  digits of the bend.
- Use
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
  or
  [`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
  with weights, or
  [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
  with its own standard errors, for weighted bending.
  [`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md)
  and
  [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
  are for unweighted bending only.
- Fill missing elements with `fill =`, such as
  [`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md),
  and report how they were filled.
- Check how much the result depends on your choices with
  [`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
  and compare the bends with
  [`summary()`](https://rdrr.io/r/base/summary.html); see
  [`vignette("choices")`](https://tstev.github.io/bendR/articles/choices.md).
- To keep the variances fixed, or to compare bending a covariance matrix
  with bending its correlation matrix, see
  [`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md).
- To bend or fill in another way, write your own bend, weight or fill
  method; see
  [`vignette("extending-bendR")`](https://tstev.github.io/bendR/articles/extending-bendR.md).

## References

Jorjani, H., L. Klei, and U. Emanuelson. 2003. “A Simple Method for
Weighted Bending of Genetic (Co)variance Matrices.” *Journal of Dairy
Science* 86 (2): 677–79.
<https://doi.org/10.3168/jds.S0022-0302(03)73646-7>.

Ren, Xiaoli, Haibo Lu, Yachun Wang, et al. 2024. “Phenotypic and Genetic
Analyses of Mastitis, Endometritis, and Ketosis on Milk Production and
Reproduction Traits in Chinese Holstein Cattle.” *Animals* 14 (16):
2372. <https://doi.org/10.3390/ani14162372>.
