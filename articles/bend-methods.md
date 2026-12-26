# How the bend methods work

This article explains in plain words what each bend method does to a
matrix. It follows one small correlation matrix through every method, so
that you can see where they differ. You need no more than a rough idea
of what an eigenvalue is.

The formulas are in the help page of each method, such as
[`?method_jorjani`](https://tstev.github.io/bendR/reference/method_jorjani.md).
How close the methods come to a known true matrix is in [How the bend
methods compare in a
simulation](https://tstev.github.io/bendR/articles/simulation.md), and
how to use them is in
[`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md).

``` r

library(bendR)
```

## A matrix that can’t be true

These are estimated correlations between three traits:

``` r

R <- matrix(
  c(
    1.0, 0.9, 0.2,
    0.9, 1.0, 0.8,
    0.2, 0.8, 1.0
  ),
  nrow = 3
)
```

Each of them is possible, but not all three together. Trait 2 is
strongly correlated with both trait 1 and trait 3, so traits 1 and 3
must resemble each other too. With the other two correlations as they
are, theirs has to lie between 0.46 and 0.98, as
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md)
shows. The estimate is 0.20.

This happens when correlations are estimated separately, each with its
own sampling error. You can see it in the eigenvalues:

``` r

e <- eigen(R)
e$values
#> [1]  2.3077556  0.8014589 -0.1092145
```

An eigenvalue is the variance of one particular combination of the
traits, and a variance can’t be negative. A matrix is positive-definite
when all its eigenvalues are positive.

## What the methods have in common

A matrix can be taken apart into its eigenvalues and eigenvectors, and
be put together again from them. All bend methods use this:

1.  Take the matrix apart.
2.  Replace the eigenvalues that are negative or too small.
3.  Put the matrix together again. The result is the *target*.

By hand, with a smallest eigenvalue of 0.0002, it looks like this:

``` r

target <- reconstruct(e, pmax(e$values, 0.0002))
round(target, 3)
#>       [,1]  [,2]  [,3]
#> [1,] 1.029 0.858 0.225
#> [2,] 0.858 1.059 0.765
#> [3,] 0.225 0.765 1.021
```

The negative eigenvalue is gone, but the diagonal is no longer 1, so
this isn’t a correlation matrix.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) divides each
row and column by the square root of its diagonal element, which sets
the diagonal back to 1:

``` r

by_hand <- cov2cor(target)
round(by_hand, 3)
#>       [,1]  [,2]  [,3]
#> [1,] 1.000 0.822 0.219
#> [2,] 0.822 1.000 0.736
#> [3,] 0.219 0.736 1.000
```

The two high correlations went down and the low one went up a little, so
the three now agree with each other. The matrix is positive-definite.

The methods differ in the value that replaces the negative eigenvalue,
in how they restore the diagonal, and in when they stop.

## Jorjani

[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
is the method of Jorjani et al. (2003). For a correlation matrix, each
iteration takes these steps:

1.  Raise every eigenvalue below `2 * eps` to `2 * eps`. By default that
    is 0.0002.
2.  Make all eigenvalues a little smaller, by the same factor, so that
    their sum is what it was.
3.  Put the matrix together again and set the diagonal back to 1.

It stops as soon as the matrix is positive-definite. Without weights
that takes one iteration here:

``` r

fit_jorjani <- bend(R, method = method_jorjani(), type = "R")
fit_jorjani$iterations
#> [1] 1
round(fit_jorjani$result, 3)
#>       [,1]  [,2]  [,3]
#> [1,] 1.000 0.822 0.219
#> [2,] 0.822 1.000 0.736
#> [3,] 0.219 0.736 1.000
```

That is the matrix we made by hand. Step 2 made no difference, because
making the whole matrix smaller is undone when the diagonal is set back
to 1. With weights it does make a difference; see “What weights change”.

## Scaled clip

[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
does the same without step 2, and has another lower limit for the
eigenvalues. The limit is a fraction `eps` of the largest eigenvalue of
the estimated matrix. By default that is one thousandth, so here 0.0023:

``` r

fit_clip <- bend(R, method = method_scaled_clip(), type = "R")
round(fit_clip$result, 3)
#>       [,1]  [,2]  [,3]
#> [1,] 1.000 0.821 0.220
#> [2,] 0.821 1.000 0.734
#> [3,] 0.220 0.734 1.000
```

The limit follows the scale of the matrix. With 100 times larger
numbers, it is 100 times larger as well, while that of
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
stays the same.

## Schaeffer

[`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md)
is the method of Schaeffer (2014). It has no lower limit. It only
replaces the negative eigenvalues, and calculates a small positive value
for each of them. That value depends on how negative they are and on the
smallest positive eigenvalue.

Here, −0.109 becomes 0.0017:

``` r

fit_schaeffer <- bend(R, method = method_schaeffer(), type = "R")
round(fit_schaeffer$result, 3)
#>       [,1]  [,2]  [,3]
#> [1,] 1.000 0.821 0.220
#> [2,] 0.821 1.000 0.735
#> [3,] 0.220 0.735 1.000
```

An eigenvalue that is positive but very small stays as it is. The other
methods raise it if it is below their limit.

## Higham

The three methods above make a positive-definite matrix, but not the one
closest to the estimates.
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
finds the closest one, with the algorithm of Higham (2002). Closest
means that the sum of the squared changes is as small as possible.

The result must meet two demands, all eigenvalues at least `eps` and a
diagonal of 1. Each iteration deals with them in turn:

1.  Undo the correction of the eigenvalues from the previous iteration.
2.  Raise every eigenvalue below `eps` to `eps`, and remember this
    correction for the next iteration.
3.  Write 1 on the diagonal and leave the other elements alone.

Step 3 disturbs the eigenvalues again, so the steps are repeated. Step 1
makes sure that the changes don’t pile up. Without it the iterations
would also end at a valid matrix, but not at the closest one.

``` r

fit_higham <- bend(R, method = method_higham(), type = "R")
fit_higham$iterations
#> [1] 19
```

These are the correlations on the way:

| Iteration |   r₁₂ |   r₁₃ |   r₂₃ | Smallest eigenvalue |
|----------:|------:|------:|------:|--------------------:|
|         0 | 0.900 | 0.200 | 0.800 |            −0.10921 |
|         1 | 0.858 | 0.225 | 0.765 |            −0.04385 |
|         2 | 0.842 | 0.234 | 0.751 |            −0.01799 |
|         3 | 0.835 | 0.238 | 0.745 |            −0.00743 |
|         5 | 0.830 | 0.240 | 0.742 |            −0.00122 |
|        10 | 0.830 | 0.241 | 0.741 |             0.00008 |
|        19 | 0.830 | 0.241 | 0.741 |             0.00010 |

After 10 iterations the matrix is positive-definite, but the method goes
on until the matrix no longer changes, because only then is it the
closest one. Its sum of squared changes is 0.0100, against 0.0106 to
0.0110 for the other three.

## What weights change

So far every estimate counted the same. Suppose that these are the
standard errors:

``` r

SE <- matrix(
  c(
    0.00, 0.02, 0.20,
    0.02, 0.00, 0.10,
    0.20, 0.10, 0.00
  ),
  nrow = 3
)
```

The correlation of 0.9 is precise and that of 0.2 is not.
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)
turns each standard error into the part of the way that an element moves
towards the target (Jorjani et al. 2003). The least precise correlation,
r₁₃, moves all the way, r₂₃ a quarter of the way, and r₁₂ only one
hundredth.

``` r

fit_weighted <- bend(
  R,
  method = method_jorjani(),
  weights = weights_hadamard(se = SE),
  type = "R"
)
fit_weighted$iterations
#> [1] 51
```

One iteration is no longer enough. After each one, the method calculates
a new target from the current matrix, and the elements move part of the
way again:

![Line chart of the three correlations over the iterations of weighted
Jorjani. The correlation between traits 1 and 2 stays at about 0.9. That
between traits 1 and 3 rises from 0.2 to 0.3, and that between traits 2
and 3 falls from 0.8 to 0.7. Most of the change is in the first 20
iterations.](bend-methods_files/figure-html/weighted-plot-1.png)

| Iteration |   r₁₂ |   r₁₃ |   r₂₃ | Smallest eigenvalue |
|----------:|------:|------:|------:|--------------------:|
|         0 | 0.900 | 0.200 | 0.800 |            −0.10921 |
|         1 | 0.899 | 0.217 | 0.784 |            −0.09122 |
|         2 | 0.899 | 0.230 | 0.772 |            −0.07684 |
|         3 | 0.898 | 0.241 | 0.761 |            −0.06521 |
|         5 | 0.897 | 0.257 | 0.745 |            −0.04780 |
|        10 | 0.896 | 0.279 | 0.720 |            −0.02358 |
|        20 | 0.895 | 0.295 | 0.702 |            −0.00656 |
|        51 | 0.895 | 0.300 | 0.695 |             0.00002 |

The method stops at the first matrix that is positive-definite. It
doesn’t look for the closest matrix, and where it ends depends on the
steps it took.

These are the results of the three methods that can be combined with
weights:

| Method | r₁₂ | r₁₃ | r₂₃ | Iterations | Positive-definite |
|:---|---:|---:|---:|---:|:---|
| [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md) | 0.895 | 0.300 | 0.695 | 51 | yes |
| [`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md) | 0.897 | 0.368 | 0.741 | 29 | yes |
| [`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md) | 0.897 | 0.368 | 0.741 | 222 | no |

- [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
  ends at another matrix than the other two because of its step 2.
  Making the eigenvalues smaller pulls the target of every correlation
  towards 0, and with weights that isn’t undone. Without step 2 it ends
  at 0.897, 0.368 and 0.741.
- [`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md)
  comes very close to a positive-definite matrix but doesn’t reach it.
  The less negative an eigenvalue is, the smaller the value that
  replaces it, so the steps become too small to get past 0.
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) warns when
  this happens.
- [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
  can’t be combined with these weights. Its correction in step 1 is only
  right when every element moves all the way. The next section describes
  a method that finds the closest matrix with standard errors.

## Weighted nearest matrix

[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
also uses the standard errors, but in another way. Of all
positive-definite matrices, it finds the one closest to the estimates,
where a change counts in standard errors:

> distance = the sum of ((new value - estimate) / standard error)²

Moving a correlation with a standard error of 0.02 by 0.04 counts as
much as moving one with a standard error of 0.20 by 0.40. If all
standard errors are the same, the result is that of
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md).

The idea comes from Henshall and Meyer (2002). Their program FLBEND,
part of [PDMATRIX](http://didgeridoo.une.edu.au/km/pdmatrix.php),
searches for the matrix at random.
[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
was written for bendR and uses an algorithm described by Boyd et al.
(2011), which always gives the same result.

It works with two matrices. The first stays close to the estimates, and
the second has no eigenvalue below `eps`. Each iteration pulls them
together:

1.  Calculate the first matrix. Every element is an average of its
    estimate and its value in the second matrix, corrected as in step 3.
    The smaller the standard error, the more the estimate counts.
2.  Calculate the second matrix from the first, by raising every
    eigenvalue below `eps` to `eps`.
3.  Remember how far the two are still apart, and use that as a
    correction in the next iteration.

It stops when the two are the same. The matrix is then close to the
estimates and positive-definite at once.

``` r

fit_nearest <- bend(R, method = method_weighted_nearest(se = SE), type = "R")
fit_nearest$iterations
#> [1] 38
```

| Iteration |   r₁₂ |   r₁₃ |   r₂₃ | Smallest eigenvalue |
|----------:|------:|------:|------:|--------------------:|
|         0 | 0.900 | 0.200 | 0.800 |            −0.10921 |
|         1 | 0.894 | 0.244 | 0.754 |            −0.05705 |
|         2 | 0.893 | 0.302 | 0.713 |            −0.00744 |
|         3 | 0.893 | 0.342 | 0.703 |             0.01280 |
|         5 | 0.895 | 0.375 | 0.719 |             0.01597 |
|        10 | 0.897 | 0.368 | 0.744 |            −0.00114 |
|        20 | 0.896 | 0.368 | 0.742 |             0.00010 |
|        38 | 0.896 | 0.368 | 0.742 |             0.00010 |

As with
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md),
the method goes on after the first positive-definite matrix, because
that isn’t the closest one yet. At the end, no correlation has moved by
more than 0.84 standard errors.

These are the distances of the results so far that used the standard
errors, and of
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md),
which didn’t:

| Method | r₁₂ | r₁₃ | r₂₃ | Distance |
|:---|---:|---:|---:|---:|
| [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md) | 0.896 | 0.368 | 0.742 | 1.076 |
| [`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md) with weights | 0.897 | 0.368 | 0.741 | 1.079 |
| [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md) with weights | 0.895 | 0.300 | 0.695 | 1.428 |
| [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md) | 0.830 | 0.241 | 0.741 | 12.789 |

The weighted
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
comes very close here, although it doesn’t look for the smallest
distance.
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
moves the precise correlation by 3.5 standard errors.

The standard errors are an argument of the method itself, so it is used
without `weights`. An element with a standard error of 0 doesn’t move at
all, and [`bend()`](https://tstev.github.io/bendR/reference/bend.md)
says so.
[`?method_weighted_nearest`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
has the details.

## Covariance matrices

A covariance matrix has no diagonal of 1 to go back to, so
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
and
[`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md)
leave the diagonal as it comes out, and the variances can change.
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
also skips its step 2 and uses `eps` instead of `2 * eps`.
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
works on the correlations and keeps the variances. In
[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
the variances have standard errors too, on the diagonal of `se`. They
can change as far as those allow, and a 0 keeps them.
[`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md)
shows what the choice between covariances and correlations means for
your matrix.

## Side by side

| Method | Negative eigenvalue becomes | Small positive eigenvalue | Stops when the matrix | Weights |
|----|----|----|----|----|
| [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md) | `eps`, or `2 * eps` for correlations | raised to the same value | is positive-definite | yes |
| [`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md) | `eps` times the largest eigenvalue | raised to the same value | is positive-definite | yes |
| [`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md) | a small value, calculated from the eigenvalues | kept | is positive-definite | rarely gets there |
| [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md) | `eps`, on the correlation scale | raised to the same value | no longer changes | no |
| [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md) | `eps`, on the correlation scale | raised to the same value | no longer changes | its own standard errors |

With
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md)
you can ask for more, such as a condition number below a limit. The
matrix then has to meet that too before a method stops.

To write a method of your own, see
[`vignette("extending-bendR")`](https://tstev.github.io/bendR/articles/extending-bendR.md).

## References

Boyd, Stephen, Neal Parikh, Eric Chu, Borja Peleato, and Jonathan
Eckstein. 2011. “Distributed Optimization and Statistical Learning via
the Alternating Direction Method of Multipliers.” *Foundations and
Trends in Machine Learning* 3 (1): 1–122.
<https://doi.org/10.1561/2200000016>.

Henshall, John M., and Karin Meyer. 2002. “PDMATRIX – Programs to Make
Matrices Positive Definite.” *Proceedings of the 7th World Congress on
Genetics Applied to Livestock Production* (Montpellier, France) 33:
753–54.
<http://didgeridoo.une.edu.au/km/StuffToDownload/7WCGALP/pdmatrix.pdf>.

Higham, Nicholas J. 2002. “Computing the Nearest Correlation Matrix—a
Problem from Finance.” *IMA Journal of Numerical Analysis* 22 (3):
329–43. <https://doi.org/10.1093/imanum/22.3.329>.

Jorjani, H., L. Klei, and U. Emanuelson. 2003. “A Simple Method for
Weighted Bending of Genetic (Co)variance Matrices.” *Journal of Dairy
Science* 86 (2): 677–79.
<https://doi.org/10.3168/jds.S0022-0302(03)73646-7>.

Schaeffer, L. R. 2014. *Making Covariance Matrices Positive Definite*.
[Https://animalbiosciences.uoguelph.ca/~lrs/ELARES/PDforce.pdf](https://animalbiosciences.uoguelph.ca/~lrs/ELARES/PDforce.pdf).
