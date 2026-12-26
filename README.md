
<!-- README.md is generated from README.Rmd. Please edit that file -->

# bendR <a href="https://tstev.github.io/bendR/"><img src="man/figures/logo.png" align="right" height="138" alt="bendR website" /></a>

<!-- badges: start -->

[![R-CMD-check](https://github.com/tstev/bendR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/tstev/bendR/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

## Overview

bendR turns a covariance or correlation matrix that is not
positive-definite (PD) into one that is, and keeps it close to the
original. This is called bending.

In animal and plant breeding, genetic parameters often come from the
literature or from separate analyses with varying amounts of data.
Combined in one matrix, for example to estimate breeding values, they
may not fit together, and the matrix is not PD. With bendR you can:

- bend the matrix with one of several methods, or with your own;
- change reliable estimates less than unreliable ones, for example by
  weighting with their standard errors;
- fill missing elements;
- see what changed, and how much the result depends on your choices.

The [function reference](https://tstev.github.io/bendR/reference/) lists
all methods, and their help pages explain how each one works.

## Installation

You can install the released version of bendR from CRAN with:

``` r
install.packages("bendR")
```

Or install the development version from
[GitHub](https://github.com/tstev/bendR) with:

``` r
# install.packages("pak")
pak::pak("tstev/bendR")
```

## Usage

`V` is a small covariance matrix that is not PD, from the example of
Jorjani, Klei, and Emanuelson (2003). `bend()` returns a PD matrix close
to it. You choose the bend method, here the one of the same paper:

``` r
library(bendR)

fit <- bend(V, method_jorjani(), type = "V")
fit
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

`plot()` shows the input and the bent matrix side by side, as
correlations:

``` r
plot(fit)
```

<img src="man/figures/README-usage-plot-1.png" alt="Heat maps of the lower triangle of V and of the bent matrix, as correlations. Bending lowers the largest correlations, for example from 0.95 to 0.87 or 0.90." width="100%" />

## Learn more

- `vignette("bendR")` starts from this example and then works through a
  published genetic correlation matrix (Ren et al. 2024), covering
  weighting, the condition number, missing elements and writing the
  result.
- `vignette("choices")` shows how to check how much the bent matrix
  depends on your choices and how to compare the bends to choose one.
- `vignette("condition-number")` explains why a PD matrix can still be
  too close to singular.
- `vignette("covariance-or-correlation")` compares bending a covariance
  matrix with bending its correlation matrix.
- `vignette("weighting")` shows how to check and prepare standard errors
  for weighted bending.
- `vignette("extending-bendR")` shows how to write your own bend, weight
  or fill method.

## Citation

    To cite package 'bendR' in publications use:

      Stevens T (2027). _bendR: Bend Covariance and Correlation Matrices
      into Shape_. R package version 0.1.0,
      <https://tstev.github.io/bendR/>.

    A BibTeX entry for LaTeX users is

      @Manual{,
        title = {{bendR}: Bend Covariance and Correlation Matrices into Shape},
        author = {Tomas Stevens},
        year = {2027},
        note = {R package version 0.1.0},
        url = {https://tstev.github.io/bendR/},
      }

## References

<div id="refs" class="references csl-bib-body hanging-indent"
entry-spacing="0">

<div id="ref-jorjani2003" class="csl-entry">

Jorjani, H., L. Klei, and U. Emanuelson. 2003. “A Simple Method for
Weighted Bending of Genetic (Co)variance Matrices.” *Journal of Dairy
Science* 86 (2): 677–79.
<https://doi.org/10.3168/jds.S0022-0302(03)73646-7>.

</div>

<div id="ref-ren2024" class="csl-entry">

Ren, Xiaoli, Haibo Lu, Yachun Wang, Lei Yan, Changlei Liu, Chu Chu, Zhuo
Yang, et al. 2024. “Phenotypic and Genetic Analyses of Mastitis,
Endometritis, and Ketosis on Milk Production and Reproduction Traits in
Chinese Holstein Cattle.” *Animals* 14 (16): 2372.
<https://doi.org/10.3390/ani14162372>.

</div>

</div>
