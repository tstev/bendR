# bendR

## Overview

bendR makes symmetric matrices that are not positive-definite (PD) PD
again, changing them as little as possible (“bending”).

In animal breeding, genetic parameters come from the literature or from
separate analyses with varying amounts of data. Combined in one
covariance matrix, for example for breeding value estimation, they often
give a matrix that is not PD. bendR bends such matrices with unweighted
(Schaeffer 2014) or weighted (Jorjani, Klei, and Emanuelson 2003)
methods, fills missing elements, and shows how much the result depends
on these choices.

## Installation

You can install the development version of bendR from
[GitHub](https://github.com/tstev/bendR) with:

``` r

# install.packages("pak")
pak::pak("tstev/bendR")
```

## Usage

`V` is a small covariance matrix that is not PD, from the example of
Jorjani, Klei, and Emanuelson (2003).
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) returns a PD
matrix close to it:

``` r

library(bendR)

fit <- bend(V)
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

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the input
and the bent matrix side by side, on the correlation scale:

``` r

plot(fit)
```

![Heat maps of the lower triangle of V and of the bent matrix, on the
correlation scale. Bending lowers the largest correlations, for example
from 0.95 to 0.87 or 0.90.](reference/figures/README-usage-plot-1.png)

## Learn more

- [`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md)
  starts from this example and then works through a published genetic
  correlation matrix (Ren et al. 2024), covering weighting, the
  condition number, missing elements, writing the result and checking
  how much your choices matter.
- [`vignette("condition-number")`](https://tstev.github.io/bendR/articles/condition-number.md)
  explains why a PD matrix can still be too close to singular.
- [`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md)
  compares bending a covariance matrix with bending its correlation
  matrix.
- [`vignette("weighting")`](https://tstev.github.io/bendR/articles/weighting.md)
  shows how to check and prepare standard errors for weighted bending.
- [`vignette("extending-bendR")`](https://tstev.github.io/bendR/articles/extending-bendR.md)
  shows how to write your own bend, weight or fill method.

## Citation

``` R
To cite package 'bendR' in publications use:

  Stevens T (2026). _bendR: Bend Covariance and Correlation Matrices
  into Shape_. R package version 0.1.0,
  <https://tstev.github.io/bendR>.

A BibTeX entry for LaTeX users is

  @Manual{,
    title = {{bendR}: Bend Covariance and Correlation Matrices into Shape},
    author = {Tomas Stevens},
    year = {2026},
    note = {R package version 0.1.0},
    url = {https://tstev.github.io/bendR},
  }
```

## References

Jorjani, H., L. Klei, and U. Emanuelson. 2003. “A Simple Method for
Weighted Bending of Genetic (Co)variance Matrices.” *Journal of Dairy
Science* 86 (2): 677–79.
<https://doi.org/10.3168/jds.S0022-0302(03)73646-7>.

Ren, Xiaoli, Haibo Lu, Yachun Wang, Lei Yan, Changlei Liu, Chu Chu, Zhuo
Yang, et al. 2024. “Phenotypic and Genetic Analyses of Mastitis,
Endometritis, and Ketosis on Milk Production and Reproduction Traits in
Chinese Holstein Cattle.” *Animals* 14 (16): 2372.
<https://doi.org/10.3390/ani14162372>.

Schaeffer, L. R. 2014. “Making Covariance Matrices Positive Definite.”
<https://animalbiosciences.uoguelph.ca/~lrs/ELARES/PDforce.pdf>.
