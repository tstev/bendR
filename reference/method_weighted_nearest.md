# Nearest matrix weighted by standard errors

Finds the positive-definite matrix that is closest to the estimates,
with every change measured in standard errors. An element with a small
standard error changes less than one with a large standard error. The
idea comes from Henshall and Meyer (2002) ; see "Origin".

## Usage

``` r
method_weighted_nearest(se, eps = 1e-04, conv_tol = 1e-08)
```

## Arguments

- se:

  The standard errors, a symmetric matrix the size of the matrix being
  bent and on its scale. An element with a standard error of 0 keeps its
  value. See "Standard errors".

- eps:

  The floor for the eigenvalues of the result on the correlation scale,
  a number between 0 and 1. It must be above `bend_control(tol = )`.

- conv_tol:

  The convergence tolerance on the correlation scale, a number between 0
  and 1.

## Value

An object of class `bendR_method`.

## Details

Like
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md),
it doesn't stop at the first positive-definite matrix but runs until the
matrix no longer changes, because only then is it the closest one. If
all correlations have the same standard error, the two give the same
correlation matrix. The standard errors belong to the method, so use it
without `weights`.

## Standard errors

- For a correlation matrix, give the standard errors of the
  correlations. The diagonal isn't used.

- For a covariance matrix, give those of the covariances, with those of
  the variances on the diagonal. The variances can change as far as
  their standard errors allow. A diagonal of 0 keeps them.

- An element with a standard error of 0 keeps its value, and
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) says how
  many covariances or correlations that are. If such elements contradict
  each other, no positive-definite matrix has them all, and
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) doesn't
  converge.

- An element that was missing and has been filled has no estimate, so it
  can take any value. Its standard error isn't used and can be `NA`.

If `se` and the matrix both have row and column names, they are matched
by name, otherwise by position.

A standard error printed as 0.00 lies between 0 and 0.005. When standard
errors of 0 come from rounding, floor them at half the rounding unit,
for example `pmax(se, 0.005)` for two decimals, and report that choice.

## Covariance matrices

A correlation can also change because its variances do. This is
strongest for a precise covariance between traits with imprecise
variances.

The method works on the matrix divided by the standard deviations of the
estimates, so the units of the traits don't matter. The variances must
be positive.

If you have correlations and variances separately, combine them with
[`cor2cov()`](https://tstev.github.io/bendR/reference/cor2cov.md), and
multiply the standard errors of the correlations by the standard
deviations of the two traits, as in the examples. To keep the variances,
you can also bend the correlation matrix and convert the result.

## Algorithm

With \\a\\ the estimates and \\s\\ their standard errors, the result is
the matrix \\x\\ with the smallest

\$\$\sum\_{i \ge j} (x\_{ij} - a\_{ij})^2 / s\_{ij}^2\$\$

of all matrices with eigenvalues of at least `eps`, and with a unit
diagonal for a correlation matrix. If every element has a standard
error, there is only one such matrix.

The method finds it with the alternating direction method of multipliers
(Boyd et al. 2011) . Each iteration floors the eigenvalues at `eps`, and
then moves each element to a weighted mean of its estimate and its value
in the floored matrix. It also keeps track of the difference between the
two, so that they become equal.

Rounding with `bend_control(digits = )` or capping with
`bend_control(max_correlation = )` changes the matrix after the method
has calculated it, so the result is then no longer exactly the closest
matrix, and a capped matrix may not become positive-definite.

## Origin

Henshall and Meyer (2002) proposed to look for the positive-definite
matrix at the smallest distance from the estimates, weighted by their
standard errors. John Henshall's program FLBEND does this. It is part of
PDMATRIX, which is available from [Karin Meyer's
website](http://didgeridoo.une.edu.au/km/pdmatrix.php).

`method_weighted_nearest()` is a separate implementation of that idea
and doesn't use the code of FLBEND. The results differ, because:

- FLBEND always measures the distance on the variances and covariances.
  `method_weighted_nearest()` measures it on the scale of the matrix it
  is given.

- FLBEND searches at random, so its result depends on the seeds of the
  random numbers. `method_weighted_nearest()` always gives the same
  result.

- The floor `eps` and the treatment of fixed and missing elements are
  additions of bendR.

## References

Boyd S, Parikh N, Chu E, Peleato B, Eckstein J (2011). “Distributed
Optimization and Statistical Learning via the Alternating Direction
Method of Multipliers.” *Foundations and Trends in Machine Learning*,
**3**(1), 1–122.
[doi:10.1561/2200000016](https://doi.org/10.1561/2200000016) .  
  
Henshall JM, Meyer K (2002). “PDMATRIX – Programs to Make Matrices
Positive Definite.” In *Proceedings of the 7th World Congress on
Genetics Applied to Livestock Production*, volume 33, 753–754.
Communication No. 28-12,
<http://didgeridoo.une.edu.au/km/StuffToDownload/7WCGALP/pdmatrix.pdf>.

## See also

Other bend methods:
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md),
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md),
[`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md)

## Examples

``` r
# Two standard errors are 0 because they are rounded to two decimals
se <- pmax(RG_SE, 0.005)
fit <- bend(RG, method = method_weighted_nearest(se = se))
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
fit
#> <bend> 14x14 correlation matrix
#> ✔ Positive-definite after 128 iterations
#>   Method                      method_weighted_nearest(se = se)
#>   Weights                     weights_none()
#>   Smallest eigenvalue         -0.506 → 0.0001
#>   Condition number            46,714
#>   Largest correlation change  -0.230 → 0.171  [ADSCC, CI]
#> 
#>             MAS    MET     KET   MY305   PY305   FY305    ASCS   ADSCC APROPER
#> MAS      1.0000 0.4343  0.1432  0.1633  0.0451 -0.0763  0.7790  0.7565 -0.1369
#> MET      0.4343 1.0000  0.3491  0.1676  0.1493  0.0545  0.2021  0.1936  0.0060
#> KET      0.1432 0.3491  1.0000  0.0178  0.0129  0.0391  0.0884 -0.0405 -0.0164
#> MY305    0.1633 0.1676  0.0178  1.0000  0.9070  0.6809 -0.0477  0.1052 -0.3862
#> PY305    0.0451 0.1493  0.0129  0.9070  1.0000  0.8357 -0.0831  0.0800 -0.0777
#> FY305   -0.0763 0.0545  0.0391  0.6809  0.8357  1.0000 -0.1124  0.0220  0.0807
#> ASCS     0.7790 0.2021  0.0884 -0.0477 -0.0831 -0.1124  1.0000  0.9401  0.0273
#> ADSCC    0.7565 0.1936 -0.0405  0.1052  0.0800  0.0220  0.9401  1.0000 -0.0401
#> APROPER -0.1369 0.0060 -0.0164 -0.3862 -0.0777  0.0807  0.0273 -0.0401  1.0000
#> # 5 more traits: AFATPER, CTFS, FSTC, NUMS, CI
#> # `as.matrix()` gives the whole matrix
#> # `summary()` shows all changes, `plot()` draws them

# The change of each element in standard errors
summary(fit, se = se)
#> <summary.bend> 14x14 correlation matrix
#> ✔ Positive-definite after 128 iterations
#>   Method   method_weighted_nearest(se = se)
#>   Weights  weights_none()
#> 
#>                       before  after
#>   Smallest eigenvalue -0.506 0.0001
#>   Condition number        NA 46,714
#> 
#> Absolute changes
#>                  mean    rms largest          at
#>   Correlations 0.0349 0.0686   0.401 [ADSCC, CI]
#> 
#> Changes relative to the standard errors
#>   More than 1 SE    14 of 91 elements
#>   More than 2 SE    2 of 91 elements
#>   Root mean square  0.769 SE
#>   Largest           3.27 SE  [MY305, AFATPER]
#> 
#> Distance from the input
#>   Frobenius norm  0.925, 14.8% of the input
#>   Spectral norm   0.618, the largest for a trait combination

# A covariance matrix, with approximate standard errors from the numbers of
# records. The variances can change
se <- sqrt((outer(diag(V), diag(V)) + V^2) / W)
fit <- bend(V, method = method_weighted_nearest(se = se))
diag(fit$result)
#> [1] 100.1183 100.4608 100.4749 100.1816 100.1188

# Keep the variances
diag(se) <- 0
fit <- bend(V, method = method_weighted_nearest(se = se))
diag(fit$result)
#> [1] 100 100 100 100 100

# Correlations with separate variances: make a covariance matrix. The
# standard errors here are examples, 10% of each variance
variances <- seq(10, 140, by = 10)
sd <- sqrt(variances)
se <- pmax(RG_SE, 0.005) * outer(sd, sd)
diag(se) <- 0.1 * variances
fit <- bend(
  cor2cov(RG, variances),
  method = method_weighted_nearest(se = se)
)
diag(fit$result)
#>       MAS       MET       KET     MY305     PY305     FY305      ASCS     ADSCC 
#>  10.32204  20.01717  30.09310  46.57111  51.13070  63.66217  70.76947  80.98977 
#>   APROPER   AFATPER      CTFS      FSTC      NUMS        CI 
#>  93.38463 105.61102 110.74289 130.70765 133.06746 156.99411 
cov2cor(fit$result)[1:3, 1:3]
#>           MAS       MET       KET
#> MAS 1.0000000 0.4267610 0.1439575
#> MET 0.4267610 1.0000000 0.3457955
#> KET 0.1439575 0.3457955 1.0000000

# Keep one correlation as it is
se <- pmax(RG_SE, 0.005)
se[1, 2] <- se[2, 1] <- 0
fit <- bend(RG, method = method_weighted_nearest(se = se))
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> 1 element won't move, because its standard error is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
fit$result[1, 2] - RG[1, 2]
#> [1] 0
```
