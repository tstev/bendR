# How the bend methods compare in a simulation

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) has no
default method, so you choose one. For an estimated matrix you can see
how much each method changes it, but not which result is closest to the
true matrix, because you don’t know the true matrix. In a simulation you
do.

This article simulates estimated genetic correlation and covariance
matrices, bends them in different ways, and compares the results with
the true values. It shows what the choice of method, floor, weights and
units did in these matrices. It doesn’t pick a method for you, and “What
the simulation doesn’t show” says where the results may not apply.
[`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md)
explains how to use the methods.

## The simulated matrices

Each of the 400 matrices is made in the same steps:

1.  Draw the true parameters of 5 to 20 traits. The traits form groups
    with higher genetic correlations within a group. The heritabilities
    are between 0.05 and 0.6. In half of the matrices one trait is
    nearly the sum of two others, as the calving interval is in `RG`;
    see
    [`?matrices_ren`](https://tstev.github.io/bendR/reference/matrices_ren.md).
2.  Simulate records of half-sib families on 13 farms, with 20 to 80
    sires per farm and 20 to 60 daughters per sire. Each farm records
    only some of the traits.
3.  Estimate each pair of traits in an analysis of variance of its own,
    on the farms that recorded both traits. This gives a genetic
    correlation, two genetic variances and their standard errors.
4.  Put the estimates of all pairs in one matrix, and keep it only if it
    isn’t positive-definite. How often that happens depends on the
    number of traits, the heritabilities and the size of the data (Hill
    and Thompson 1978).

As in practice, the errors in such a matrix are related. Two
correlations that share a trait also share cows, so their errors aren’t
independent. The standard errors are estimates too.

The next table compares the simulated matrices with `RG`, the published
genetic correlations of Ren et al. (2024). The correlations and standard
errors are similar, but most simulated matrices have fewer negative
eigenvalues than `RG`, and the smallest is closer to 0:

|  | `RG` | Simulated, median | Simulated, middle 80% |
|:---|---:|---:|---:|
| Traits | 14 | 14 | 7 to 19 |
| Median absolute correlation | 0.19 | 0.19 | 0.13 to 0.39 |
| 90th percentile of the absolute correlations | 0.69 | 0.63 | 0.53 to 0.78 |
| Median standard error | 0.07 | 0.09 | 0.06 to 0.13 |
| Negative eigenvalues | 3 | 1 | 1 to 2 |
| Smallest eigenvalue | -0.51 | -0.10 | -0.46 to -0.01 |

The error of a matrix is the root mean square difference between its
correlations and the true correlations. The results below give the error
after bending as a percentage of the error before it. Below 100%,
bending brought the matrix closer to the truth. A percentage of matrices
has a standard error of at most 2.5 percentage points, unless the text
gives a smaller number of matrices. When bending didn’t converge, the
error is that of the last iteration.

## Correlation matrices

With their default settings, and without weights, the first four methods
end about equally close to the truth. The last four rows use the
standard errors, either as weights or, for
[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md),
in the method itself:

| Method | Weights | Converged | Error left | Got worse | Largest change | Condition number | Iterations |
|:---|:---|---:|---:|---:|---:|---:|---:|
| [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md) | none | 100% | 97.0% | 2.0% | 0.049 | 22,000 | 1 |
| [`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md) | none | 100% | 97.0% | 2.0% | 0.049 | 38,000 | 1 |
| [`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md) | none | 100% | 96.8% | 2.2% | 0.051 | 1,000 | 1 |
| [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md) | none | 100% | 97.5% | 0.0% | 0.042 | 43,000 | 15 |
| [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md) | standard errors | 100% | 95.7% | 3.5% | 0.060 | 280,000 | 27 |
| [`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md) | standard errors | 0% | 96.5% | 2.2% | 0.057 |  | 150 |
| [`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md) | standard errors | 100% | 96.5% | 2.2% | 0.057 | 15,000 | 15 |
| [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md) | standard errors | 100% | 96.7% | 2.2% | 0.053 | 43,000 | 29 |

“Error left”, “Largest change”, “Condition number” and “Iterations” are
medians. “Got worse” is the percentage of matrices further from the
truth after bending.

- **Bending removes little of the error.** Most of the error lies in the
  estimates themselves, and bending can’t remove that.
- **Weights help a little.** With
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
  the error left goes from 97.0% to 95.7%, but weighting also makes more
  matrices worse, 3.5% instead of 2.0%.
- **The matrix nearest to the estimates isn’t always closest to the
  truth.**
  [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
  and
  [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
  both find the matrix nearest to the estimates, without and with the
  standard errors. The standard errors bring the error left from 97.5%
  to 96.7%, and the matrices that got worse from 0.0% to 2.2%. Weighted
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
  changes the matrix more. It leaves less error in the typical matrix,
  but makes more matrices worse.
- **Weighted
  [`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md)
  doesn’t converge.** Its help page explains why.

## The floor and the condition number

A higher floor for the eigenvalues gives a lower condition number and a
larger change. The next figure varies the floor `eps` of four methods
from 0.00001 to 0.1.
[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
uses the standard errors, and the others have no weights.
[`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md)
has no floor to vary.

![Line charts of the error left and of the percentage of matrices that
got worse, against the condition number after bending, for four methods.
Both are nearly flat from a condition number of 100,000 down to a few
hundred. Below about 100 the percentage of matrices that got worse
rises, to about 10% for method_higham() and method_weighted_nearest(),
18% for method_jorjani() and 53% for method_scaled_clip(), which reaches
the lowest condition number.](simulation_files/figure-html/floors-1.png)

Take
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md).
From a condition number of 100,000 to one of 1,000, the error left
hardly moves, from 97.0% to 96.8%. At 34 the typical matrix is closer to
the truth, with 93.3% of the error left, but 11% of the matrices got
worse. At 11 that is 53%.

So in these matrices no single condition number separates good from bad
results. The risk of a worse matrix grows gradually below a few hundred.
The simulation says nothing about the numerical stability of later
calculations, which is the reason to ask for a low condition number.
[`vignette("condition-number")`](https://tstev.github.io/bendR/articles/condition-number.md)
discusses that side.

## Covariance matrices and units

A covariance matrix also has units. The next figure bends the same
covariance matrices in different units. On the left all traits have a
phenotypic variance of 1. To the right the units differ more and more,
up to a factor of a million between the variances. Changing the units
doesn’t change the true correlations, so ideally the result doesn’t
change either.

![Line charts of the percentage of matrices whose correlations got worse
against the largest factor between the variances, for eight ways to bend
a covariance matrix. The percentage stays at or near 0 for
method_higham(), for method_weighted_nearest() with and without kept
variances, and for method_jorjani() on the correlations. It rises to
about half for method_jorjani() and to nearly all matrices for
method_scaled_clip().](simulation_files/figure-html/units-1.png)

The first five panels bend the covariance matrix as it is. The last
three show ways to keep the variances with a method that can change
them. In
[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
the standard errors on the diagonal are 0.
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
has multipliers of 0 on the diagonal, or bends the correlation matrix.
[`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md)
shows these ways.

- **[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md),
  [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
  and the correlation route don’t depend on the units.**
  [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
  and the correlation route work on the correlations, and the variances
  stay as they were.
  [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
  counts every change in standard errors, which have the same units as
  the estimates.
- **Letting the variances change made little difference in
  [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md).**
  The variance that changed most did so by 3.5% in the median matrix.
  The error left in the correlations was 96.8%, against 97.4% with the
  variances kept, and 1.8% of the matrices got worse, against 0.2%.
- **The other methods share one floor or one correction between all
  traits.** What is small for a trait with a large variance can be large
  for a trait with a small one. With a factor of up to 10,000, the
  variance that changed most did so by 20% with
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
  and by 602% with
  [`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md),
  in the median matrix.
- **Fixing the variances with weights keeps them, but the result still
  depends on the units.** With
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
  and a factor of up to 10,000, the correlations got worse in 43% of the
  matrices, against 25% when the variances could change.
- **Bending can fail to converge when the units differ a lot.** Of the
  ways in the figure,
  [`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md)
  converged for 92% of the matrices with equal units and for 35% with a
  factor of up to a million. The others converged for at least 97%.
  [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
  and
  [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
  do reach their floor, which is on the correlation scale, but
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) compares
  the eigenvalues of the covariance matrix with `bend_control(tol = )`.
  In these units some of them are smaller than that. Weighted by the
  standard errors of the covariances, with a factor of up to 10,000,
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
  converged for 4 of 40 matrices and
  [`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
  for 15 of 40. With equal units, both converged for all 40.

## What the simulation doesn’t show

- **Your matrix.** The results summarise simulated matrices. The
  families are balanced, the records are normally distributed, and the
  estimates come from analysis of variance, not REML.
- **What happens later.** The matrices are compared on how close their
  correlations are to the truth, not on the breeding values or the
  response to selection they lead to.
- **Matrices that need no bending.** They were left out.
- **Every setting.** The weights are always the standard errors of the
  estimates. Apart from the floors in the first figure, the settings are
  the defaults. The units are spread evenly between their limits.

To see how much the choices matter for your own matrix, compare them
with
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md);
see “Check how much your choices matter” in
[`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md).

## Run it yourself

The script is
[`data-raw/simulation-bend-methods.R`](https://github.com/tstev/bendR/blob/main/data-raw/simulation-bend-methods.R)
in the GitHub repository. With 400 matrices it takes a few minutes on 6
cores. Every matrix has a seed of its own, so you get the same results
with another number of cores.

## References

Hill, W. G., and R. Thompson. 1978. “Probabilities of Non-Positive
Definite Between-Group or Genetic Covariance Matrices.” *Biometrics* 34
(3): 429–39. <https://doi.org/10.2307/2530605>.

Ren, Xiaoli, Haibo Lu, Yachun Wang, et al. 2024. “Phenotypic and Genetic
Analyses of Mastitis, Endometritis, and Ketosis on Milk Production and
Reproduction Traits in Chinese Holstein Cattle.” *Animals* 14 (16):
2372. <https://doi.org/10.3390/ani14162372>.
