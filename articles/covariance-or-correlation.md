# Covariance or correlation matrix?

A mixed model needs a covariance matrix, but its correlation matrix is
easier to interpret, because it has no units. You can bend a covariance
matrix that is not positive-definite directly, or bend its correlation
matrix and put the variances back afterwards. Which route suits you
depends on what must stay fixed, so bendR supports both and recommends
neither. This article shows what each route changes and how to compare
them with [`summary()`](https://rdrr.io/r/base/summary.html).
[`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md)
shows the basic use.

``` r

library(bendR)
```

## The two routes

The example is `V`, a small covariance matrix used to illustrate bending
(see
[`?matrices_jorjani`](https://tstev.github.io/bendR/reference/matrices_jorjani.md)).
The first route bends it as it is. The second removes the variances with
[`cov2cor()`](https://rdrr.io/r/stats/cor.html), bends the correlation
matrix, and puts the original variances back with
[`cor2cov()`](https://tstev.github.io/bendR/reference/cor2cov.md):

``` r

# 1. Bend the covariance matrix directly
fit_v <- bend(V, method_jorjani(), type = "V")

# 2. Bend its correlation matrix, then scale back with the original variances
fit_r <- bend(stats::cov2cor(V), method_jorjani(), type = "R")
V_r <- cor2cov(as.matrix(fit_r), diag(V))

c(direct = is_pd(as.matrix(fit_v)), via_correlation = is_pd(V_r))
#>          direct via_correlation 
#>            TRUE            TRUE
```

Both results are positive-definite. They are different matrices, though.

## What each route changes

The direct route is free to change the variances. The correlation route
cannot, because the correlation matrix has no variances to change:

``` r

round(
  data.frame(
    input = diag(V),
    direct = diag(as.matrix(fit_v)),
    via_correlation = diag(V_r)
  ),
  2
)
#>   input direct via_correlation
#> 1   100 103.17             100
#> 2   100 106.50             100
#> 3   100 102.31             100
#> 4   100 106.50             100
#> 5   100 103.17             100
```

On the direct route the variances moved by up to 6.5%. If the variances
feed heritability estimates or other ratios, this is the difference that
matters.

The correlations change by almost the same amount on both routes. The
statistics below are on the correlation scale, so they can be compared:

``` r

changes <- function(x) c(mean_absolute = x$aad, largest = x$max_change)
round(
  rbind(
    direct = changes(summary(fit_v)$correlation),
    via_correlation = changes(summary(fit_r)$deviation)
  ),
  4
)
#>                 mean_absolute largest
#> direct                 0.0510  0.1045
#> via_correlation        0.0511  0.1046
```

So here keeping the variances fixed costs almost nothing in the
correlations. That need not hold for every matrix, so it is worth
checking for yours.

## Keep the variances in one step

[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
takes the correlation route by itself. It bends a covariance matrix on
its correlation scale and keeps the variances, so you don’t have to
convert the matrix:

``` r

fit_h <- bend(V, method = method_higham(), type = "V")

round(diag(as.matrix(fit_h)), 2)
#> [1] 100 100 100 100 100
changes(summary(fit_h)$correlation)
#> mean_absolute       largest 
#>    0.04737324    0.08203949
```

The result differs from `V_r` above, because
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
looks for the nearest correlation matrix and
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
raises the eigenvalues.
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
can’t use weights. For weighted bending, take the correlation route in
two steps, or keep the variances with multipliers of 0 on the diagonal,
as shown in “Things to consider”.

[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
leaves the choice to you. The diagonal of its `se` has the standard
errors of the variances. With 0 there, it keeps the variances and bends
the correlations. With larger values, the variances can change too.

## When the variances differ greatly

Variances often differ by orders of magnitude, for example between
traits with a low and a high heritability. `RG` holds the genetic
correlations of 14 traits of Chinese Holstein cows and `ren_traits`
their heritabilities (see
[`?matrices_ren`](https://tstev.github.io/bendR/reference/matrices_ren.md)).
The paper reports no variances, but on the scale of phenotypic standard
deviations, where every trait has a phenotypic variance of 1, the
genetic variance of trait $`i`$ is its heritability $`h^2_i`$ and the
genetic covariance of traits $`i`$ and $`j`$ is
$`r_G \sqrt{h^2_i h^2_j}`$, where $`r_G`$ is their genetic correlation:

``` r

h2 <- setNames(ren_traits$heritability, ren_traits$trait)
G <- RG * sqrt(outer(h2, h2))
range(diag(G))
#> [1] 0.01 0.58
```

The genetic variances range from 0.01 for the fertility traits to 0.58
for protein percentage. `G` is derived, not published. Its
heritabilities come from single-trait models and its correlations from
separate two-trait models, which is also why it isn’t positive-definite.
The heritabilities are rounded to two decimals, so 0.01 can be anything
from 0.005 to 0.015, but that doesn’t affect the comparison. The two
routes now behave very differently:

``` r

direct <- bend(G, method_jorjani(), type = "V")
via <- bend(RG, method_jorjani(), type = "R")
G_via <- cor2cov(as.matrix(via), diag(G))

variance <- function(after, i) {
  before <- diag(G)[i]
  change <- 100 * (after[i] - before) / before
  sprintf("%.3f (%+.1f%%)", after[i], change)
}
traits <- c("CI", "NUMS", "FSTC", "MY305", "APROPER")

knitr::kable(
  data.frame(
    c(
      sprintf("Variance of %s (input %.2f)", traits, diag(G)[traits]),
      "Mean absolute change in the correlations",
      "Largest change in a correlation"
    ),
    c(
      variance(diag(as.matrix(direct)), traits),
      format(round(summary(direct)$correlation$aad, 3)),
      sprintf("%.2f", summary(direct)$correlation$max_change)
    ),
    c(
      variance(diag(G_via), traits),
      format(round(summary(via)$deviation$aad, 3)),
      sprintf("%.2f", summary(via)$deviation$max_change)
    )
  ),
  col.names = c("", "Direct route", "Via correlation")
)
```

|                                          | Direct route   | Via correlation |
|:-----------------------------------------|:---------------|:----------------|
| Variance of CI (input 0.01)              | 0.019 (+86.8%) | 0.010 (+0.0%)   |
| Variance of NUMS (input 0.01)            | 0.012 (+16.5%) | 0.010 (+0.0%)   |
| Variance of FSTC (input 0.02)            | 0.023 (+13.6%) | 0.020 (+0.0%)   |
| Variance of MY305 (input 0.35)           | 0.370 (+5.7%)  | 0.350 (+0.0%)   |
| Variance of APROPER (input 0.58)         | 0.582 (+0.4%)  | 0.580 (+0.0%)   |
| Mean absolute change in the correlations | 0.042          | 0.032           |
| Largest change in a correlation          | 0.39           | 0.20            |

On the direct route the change that is needed is small in absolute
terms, since the smallest eigenvalue is -0.041 against variances up to
0.58, but it falls on the traits with the small variances. The variance
of the calving interval (CI) changes by 87%, while that of protein
percentage changes by 0.4%. A correlation changes by up to 0.39, against
0.20 on the correlation route, which doesn’t depend on scale and keeps
every heritability exactly.

Plot the changes in the variances to see which traits they belong to:

``` r

plot(direct, type = "variances")
```

![Bar chart of the change in the variance of each of the 14 traits on
the direct route, as a percentage. The variance of CI rises by 87%, from
0.01 to 0.0187, those of NUMS and FSTC by 17% and 14%, and the others by
less than
6%.](covariance-or-correlation_files/figure-html/wide-variances-plot-1.png)

The distance is in the units of the matrix, so the large variances
dominate it:

``` r

low <- names(h2)[h2 <= 0.02]
share <- function(change) 100 * sum(change[low, ]^2) / sum(change^2)
round(c(
  direct = share(as.matrix(direct) - G),
  via_correlation = share(G_via - G)
))
#>          direct via_correlation 
#>              14               5
```

That is the percentage of the squared distance that lies in the rows and
columns of the 6 traits with a heritability of at most 0.02. On the
direct route their variances change the most, by up to 87%, yet they
account for only a small part of the distance. A distance in absolute
units therefore says little about what happens to the small variances,
and with variances like these it is not a guide to choosing a route.

## Things to consider

**What must stay fixed?** If the variances are inputs you want to keep,
the correlation route does that by construction, and so does
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
without weights. You can also keep them on the direct route, by giving
the diagonal a multiplier of 0 with `weights_hadamard(multipliers = )`.
Check `converged` when you do. Holding elements fixed needs more
iterations, and bending may not converge:

``` r

fit_f <- bend(
  V,
  method = method_jorjani(),
  weights = weights_hadamard(multipliers = 1 - diag(5), scale = FALSE),
  type = "V"
)
fit_f[c("converged", "iterations")]
#> $converged
#> [1] TRUE
#> 
#> $iterations
#> [1] 21
round(diag(as.matrix(fit_f)), 2)
#> [1] 100 100 100 100 100
```

Here it converged after 21 iterations, against 1 without the
multipliers, and the variances did not change.

**Units.** The condition number and the tolerances, such as `eps` and
`max_condition`, are in the units of the matrix. Take a well-conditioned
covariance matrix and change the units of one trait, say from kilograms
to grams:

``` r

condition_number <- function(x) {
  ev <- eigen(x, symmetric = TRUE, only.values = TRUE)$values
  max(ev) / min(ev)
}

V_ok <- as.matrix(bend(
  V,
  method = method_jorjani(eps = 0.8),
  control = bend_control(max_condition = 1000),
  type = "V"
))
D <- diag(c(1, 1, 1, 1, 1000))
V_grams <- D %*% V_ok %*% D

c(
  covariance = condition_number(V_ok),
  covariance_other_units = condition_number(V_grams),
  correlation = condition_number(stats::cov2cor(V_ok)),
  correlation_other_units = condition_number(stats::cov2cor(V_grams))
)
#>              covariance  covariance_other_units             correlation 
#>            4.993450e+02            1.291649e+08            5.040701e+02 
#> correlation_other_units 
#>            5.040701e+02
```

The condition number of the covariance matrix changes by a factor of
about 260,000, and that of the correlation matrix does not change at
all. The same applies to a default such as `eps = 1e-4`, which is a
different fraction of each matrix. The direct route above ended with a
condition number of about 4,000,000 and the correlation route with about
20,000.
[`vignette("condition-number")`](https://tstev.github.io/bendR/articles/condition-number.md)
explains how to choose these limits. On the correlation scale they mean
the same for every trait.

**Weights.** A weight method acts on the elements the route is allowed
to change. On the correlation route the diagonal is fixed, because it is
known exactly, so weights such as `weights_hadamard(n = )` apply to the
correlations only.

**Size of the change.** On the covariance scale, the correlation route
moves the covariances further from the input than the direct route does:

``` r

c(
  direct = summary(fit_v)$distance[["total"]],
  via_correlation = sqrt(sum((V_r - V)^2))
)
#>          direct via_correlation 
#>        18.78502        25.99088
```

That is expected, because the correlation route must keep the variances,
so it has less freedom. A smaller distance on the direct route is
therefore not a reason to prefer it.

## Reading summary() to compare the routes

[`summary()`](https://rdrr.io/r/base/summary.html) describes one route
at a time:

``` r

summary(fit_v)
#> <summary.bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 1 iteration
#>   Method   method_jorjani()
#>   Weights  weights_none()
#> 
#>                       before     after
#>   Smallest eigenvalue  -18.5    0.0001
#>   Condition number        NA 3,990,000
#> 
#> Absolute changes
#>                        mean   rms largest     at
#>   Correlations        0.051 0.058   0.104 [2, 4]
#>   (Co)variances        3.37  3.93     6.5 [2, 2]
#>   Variances, relative  4.3%  4.7%    6.5%    [2]
#> 
#> Distance from the input
#>   Frobenius norm  18.8, 4.6% of the input
#>   Spectral norm   18.5, the largest for a trait combination
summary(fit_r)
#> <summary.bend> 5x5 correlation matrix
#> ✔ Positive-definite after 1 iteration
#>   Method   method_jorjani()
#>   Weights  weights_none()
#> 
#>                       before   after
#>   Smallest eigenvalue -0.185 0.00019
#>   Condition number        NA  20,176
#> 
#> Absolute changes
#>                  mean    rms largest     at
#>   Correlations 0.0511 0.0581   0.105 [2, 4]
#> 
#> Distance from the input
#>   Frobenius norm  0.26, 6.3% of the input
#>   Spectral norm   0.186, the largest for a trait combination
```

The two summaries are on different scales, so compare like with like:

| Question | Where to look |
|----|----|
| Did the correlations change much? | `correlation` for the direct route and `deviation` for the correlation route. Both are on the correlation scale, so they are comparable. |
| Did the variances move? | `variances`, for the direct route. On the correlation route they are fixed. |
| How far is the covariance matrix from the input? | `distance` for the direct route. For the correlation route, compute `V_r - V` yourself, as above. |

Do not compare the `distance` of the two summaries. The one for the
correlation route is the distance between correlation matrices, and its
`relative` value is smaller than the relative change of the correlations
alone; see “Distance from the input” in
[`?summary.bend`](https://tstev.github.io/bendR/reference/summary.bend.md).

None of these numbers says how much change is acceptable. That depends
on what your analysis needs, so the summary shows you the cost of each
route and the choice stays with you.

## Summary

- Bend the covariance matrix directly, or bend its correlation matrix
  and scale back with
  [`cor2cov()`](https://tstev.github.io/bendR/reference/cor2cov.md).
  Both give a positive-definite matrix.
- The direct route may change the variances. The correlation route keeps
  them. You can also keep them on the direct route, with
  [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md),
  with
  [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
  and standard errors of 0 on the diagonal, or with multipliers of 0 on
  the diagonal.
- Tolerances and the condition number depend on the units of the matrix.
  The correlation scale is unit-free.
- Compare the routes on the correlation scale, check the variances
  separately, and do not compare `distance` across routes.
