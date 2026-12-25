# Fill missing elements with given values

Fills each missing element with a value you supply, either one number
for all of them or a matrix with a value for each, such as estimates of
the same correlations published for another population.

## Usage

``` r
fill_value(value = 0)
```

## Arguments

- value:

  A single number in \[-1, 1\], or a symmetric numeric matrix of
  correlations with the dimensions of the matrix that is filled.

## Value

An object of class `bendR_fill`.

## Details

The values are correlations, also when the matrix that is filled is a
(co)variance matrix, because
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) fills on the
correlation scale and scales the filled values with the standard
deviations of the traits. Convert the result of
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md)
with [`stats::cov2cor()`](https://rdrr.io/r/stats/cor.html) before you
edit one of its filled elements and supply it here.

A matrix of values is only used at the missing elements, so it may be
`NA` anywhere else. When it and the matrix that is filled both have row
and column names, they are matched by name, otherwise by position.

A supplied value can contradict the known correlations; wrap the method
in
[`fill_within_bounds()`](https://tstev.github.io/bendR/reference/fill_within_bounds.md)
to keep it within what they allow.

## See also

Other fill methods:
[`fill_mean()`](https://tstev.github.io/bendR/reference/fill_mean.md),
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`fill_none()`](https://tstev.github.io/bendR/reference/fill_none.md),
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md),
[`fill_within_bounds()`](https://tstev.github.io/bendR/reference/fill_within_bounds.md)

## Examples

``` r
RG_gaps <- RG
RG_gaps[1, 3] <- RG_gaps[3, 1] <- NA

# Missing correlations are 0
bend(RG_gaps, method_jorjani(), fill = fill_value(0), type = "R")
#> Filled 1 missing element with `fill_value(0)`.
#> <bend> 14x14 correlation matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_jorjani()
#>   Weights                     weights_none()
#>   Fill                        fill_value(0), 1 element filled
#>   Smallest eigenvalue         -0.516 → 0.000173
#>   Condition number            25,251
#>   Largest correlation change  0.970 → 0.774  [FSTC, CI]
#> 
#>           MAS    MET     KET   MY305   PY305   FY305    ASCS   ADSCC
#> MAS    1.0000 0.4131  0.0280  0.1583  0.0535 -0.0300  0.7569  0.6310
#> MET    0.4131 1.0000  0.3425  0.1764  0.1401  0.0353  0.1978  0.1916
#> KET    0.0280 0.3425  1.0000  0.0194  0.0236  0.0555  0.0902 -0.0633
#> MY305  0.1583 0.1764  0.0194  1.0000  0.8365  0.6334 -0.0463  0.0917
#> PY305  0.0535 0.1401  0.0236  0.8365  1.0000  0.8121 -0.0720  0.0584
#> FY305 -0.0300 0.0353  0.0555  0.6334  0.8121  1.0000 -0.1122 -0.0142
#> ASCS   0.7569 0.1978  0.0902 -0.0463 -0.0720 -0.1122  1.0000  0.8665
#> ADSCC  0.6310 0.1916 -0.0633  0.0917  0.0584 -0.0142  0.8665  1.0000
#> # 6 more traits: APROPER, AFATPER, CTFS, FSTC, NUMS, CI
#> # `as.matrix()` gives the whole matrix
#> # `summary()` shows all changes, `plot()` draws them

# A value for each missing element; here, the phenotypic correlation
prior <- RP
filled <- fill_missing(RG_gaps, fill = fill_value(prior), type = "R")
#> Filled 1 missing element with `fill_value(prior)`.
filled[1, 3]
#> [1] 0

# Change a filled value by hand, then bend with it
filled <- fill_missing(RG_gaps, fill = fill_mean(), type = "R")
#> Filled 1 missing element with `fill_mean()`.
filled[1, 3] <- filled[3, 1] <- 0.2
bend(RG_gaps, method_jorjani(), fill = fill_value(filled), type = "R")
#> Filled 1 missing element with `fill_value(filled)`.
#> <bend> 14x14 correlation matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_jorjani()
#>   Weights                     weights_none()
#>   Fill                        fill_value(filled), 1 element filled
#>   Smallest eigenvalue         -0.504 → 0.000173
#>   Condition number            25,374
#>   Largest correlation change  0.970 → 0.773  [FSTC, CI]
#> 
#>             MAS    MET     KET   MY305   PY305   FY305    ASCS   ADSCC APROPER
#> MAS      1.0000 0.4196  0.2076  0.1514  0.0573 -0.0312  0.7666  0.6365 -0.1526
#> MET      0.4196 1.0000  0.3472  0.1795  0.1390  0.0361  0.1972  0.1894  0.0118
#> KET      0.2076 0.3472  1.0000  0.0121  0.0263  0.0513  0.0915 -0.0525 -0.0206
#> MY305    0.1514 0.1795  0.0121  1.0000  0.8390  0.6339 -0.0412  0.0914 -0.3941
#> PY305    0.0573 0.1390  0.0263  0.8390  1.0000  0.8131 -0.0751  0.0591 -0.0737
#> FY305   -0.0312 0.0361  0.0513  0.6339  0.8131  1.0000 -0.1119 -0.0143  0.0809
#> ASCS     0.7666 0.1972  0.0915 -0.0412 -0.0751 -0.1119  1.0000  0.8640  0.0199
#> ADSCC    0.6365 0.1894 -0.0525  0.0914  0.0591 -0.0143  0.8640  1.0000 -0.0078
#> APROPER -0.1526 0.0118 -0.0206 -0.3941 -0.0737  0.0809  0.0199 -0.0078  1.0000
#> # 5 more traits: AFATPER, CTFS, FSTC, NUMS, CI
#> # `as.matrix()` gives the whole matrix
#> # `summary()` shows all changes, `plot()` draws them

# For a (co)variance matrix, edit correlations of its filled result
V_gaps <- V
V_gaps[1, 3] <- V_gaps[3, 1] <- NA
cors <- stats::cov2cor(fill_missing(V_gaps, fill = fill_mean(), type = "V"))
#> Filled 1 missing element with `fill_mean()`.
cors[1, 3] <- cors[3, 1] <- 0.2
bend(V_gaps, method_jorjani(), fill = fill_value(cors), type = "V")
#> Filled 1 missing element with `fill_value(cors)`.
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_jorjani()
#>   Weights                     weights_none()
#>   Fill                        fill_value(cors), 1 element filled
#>   Smallest eigenvalue         -34 → 0.0001
#>   Condition number            3,780,000
#>   Largest correlation change  0.950 → 0.755  [2, 3]
#>   Largest variance change     100 → 114  [2], +14.4%
#> 
#>       [,1]  [,2]  [,3]  [,4]  [,5]
#> [1,] 106.8  85.1  27.5  42.1  34.9
#> [2,]  85.1 114.4  84.1  76.8  47.4
#> [3,]  27.5  84.1 108.4  97.1  74.5
#> [4,]  42.1  76.8  97.1 101.2  93.1
#> [5,]  34.9  47.4  74.5  93.1 103.9
#> # `summary()` shows all changes, `plot()` draws them
```
