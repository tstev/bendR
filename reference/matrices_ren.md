# Genetic and phenotypic correlations of Chinese Holstein cows

Genetic and phenotypic correlation matrices that are not
positive-definite, with the standard error of each correlation, for 14
disease, milk production, milk quality and reproduction traits of 37,836
Chinese Holstein cows on 13 farms, from Ren et al. (2024) . Each
correlation was estimated in a separate two-trait animal model, which is
why the matrices aren't positive-definite.

## Usage

``` r
RG

RG_SE

RP

RP_SE

ren_traits
```

## Format

`RG` is a 14x14 genetic correlation matrix. It is not positive-definite.

`RG_SE` is a 14x14 matrix with the standard error of each element of
`RG`, and zeros on the diagonal.

`RP` is a 14x14 phenotypic correlation matrix. It is not
positive-definite.

`RP_SE` is a 14x14 matrix with the standard error of each element of
`RP`, and zeros on the diagonal. 30 of its 91 off-diagonal standard
errors are 0.00.

`ren_traits` is a data frame with one row per trait and the columns
`trait` (the row and column names of the matrices), `name`, `group`
(disease, milk production, milk quality or reproduction), `unit` (`NA`
for binary traits, scores and counts), `heritability` and
`heritability_SE`.

## Source

Ren X, Lu H, Wang Y, Yan L, Liu C, Chu C, Yang Z, Bao X, Yu M, Zhang Z,
Zhang S (2024). “Phenotypic and Genetic Analyses of Mastitis,
Endometritis, and Ketosis on Milk Production and Reproduction Traits in
Chinese Holstein Cattle.” *Animals*, **14**(16), 2372.
[doi:10.3390/ani14162372](https://doi.org/10.3390/ani14162372) .

The article is published under the [Creative Commons Attribution 4.0
licence](https://creativecommons.org/licenses/by/4.0/). The estimates
and standard errors in its Table 2 were split into separate matrices,
and the values were not changed.

## Details

The values are as published in Table 2 of the paper. Its standard errors
are rounded to two decimals, so some are 0.00. With
`weights_hadamard(se = RG_SE)`, an element with a standard error of 0
keeps its value, and one of 0.01 can have a true standard error between
0.005 and 0.015. See the section "Standard errors of 0" in
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md).

Most of the problems of `RG` involve the calving interval (`CI`). It is
the sum of the intervals from calving to first service (`CTFS`) and from
first service to conception (`FSTC`) and the gestation length, which
varies little, so its correlations are tied to those of `CTFS` and
`FSTC`.

## See also

Other example data:
[`matrices_jorjani`](https://tstev.github.io/bendR/reference/matrices_jorjani.md)

## Examples

``` r
is_pd(RG)
#> [1] FALSE
ren_traits[, c("trait", "name", "heritability")]
#>      trait                                                 name heritability
#> 1      MAS                                             Mastitis         0.09
#> 2      MET                                         Endometritis         0.01
#> 3      KET                                              Ketosis         0.02
#> 4    MY305                                     305-d milk yield         0.35
#> 5    PY305                                  305-d protein yield         0.29
#> 6    FY305                                      305-d fat yield         0.30
#> 7     ASCS              Average somatic cell score in lactation         0.26
#> 8    ADSCC Average differential somatic cell count in lactation         0.13
#> 9  APROPER              Average protein percentage in lactation         0.58
#> 10 AFATPER                  Average fat percentage in lactation         0.49
#> 11    CTFS               Interval from calving to first service         0.02
#> 12    FSTC            Interval from first service to conception         0.02
#> 13    NUMS                                   Number of services         0.01
#> 14      CI                                     Calving interval         0.01

# Weighted bending moves the less precise correlations of `CI` the most
fit <- bend(
  RG,
  method = method_jorjani(),
  weights = weights_hadamard(se = RG_SE),
  type = "R"
)
#> 2 elements won't move, because their multiplier is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
fit$iterations
#> [1] 2453
round(as.matrix(fit)["CI", ] - RG["CI", ], 2)
#>     MAS     MET     KET   MY305   PY305   FY305    ASCS   ADSCC APROPER AFATPER 
#>   -0.43   -0.19   -0.36   -0.46   -0.42   -0.36   -0.07    0.24    0.32    0.29 
#>    CTFS    FSTC    NUMS      CI 
#>   -0.54   -0.02    0.03    0.00 
```
