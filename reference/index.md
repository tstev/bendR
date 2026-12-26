# Package index

## Bending

Make a matrix positive-definite, see how much it changed, and check how
much the result depends on the choices you made.

- [`bend()`](https://tstev.github.io/bendR/reference/bend.md) : Bend a
  matrix to positive-definiteness

- [`bend-result`](https://tstev.github.io/bendR/reference/bend-result.md)
  :

  The result of
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md)

- [`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md)
  :

  Iteration settings for
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md)

- [`summary(`*`<bend>`*`)`](https://tstev.github.io/bendR/reference/summary.bend.md)
  [`print(`*`<summary.bend>`*`)`](https://tstev.github.io/bendR/reference/summary.bend.md)
  : Summarise a bend result

- [`autoplot(`*`<bend>`*`)`](https://tstev.github.io/bendR/reference/autoplot.bend.md)
  [`plot(`*`<bend>`*`)`](https://tstev.github.io/bendR/reference/autoplot.bend.md)
  : Plot a bend result

- [`tidy(`*`<bend>`*`)`](https://tstev.github.io/bendR/reference/tidy.bend.md)
  [`tidy(`*`<bend_sensitivity>`*`)`](https://tstev.github.io/bendR/reference/tidy.bend.md)
  : The data behind a bend result

- [`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
  : How much a bent matrix depends on the choices made

- [`summary(`*`<bend_sensitivity>`*`)`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md)
  [`print(`*`<summary.bend_sensitivity>`*`)`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md)
  :

  Compare the bends of
  [`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)

- [`autoplot(`*`<bend_sensitivity>`*`)`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md)
  [`plot(`*`<bend_sensitivity>`*`)`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md)
  : Plot how much the bent correlations depend on the choices

## Bend methods

How a target is proposed in each iteration.

- [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
  : Jorjani's bending method
- [`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md)
  : Schaeffer's bending method
- [`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
  : Scaled clip: a floor relative to the largest eigenvalue
- [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
  : Higham's nearest correlation matrix
- [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
  : Nearest matrix weighted by standard errors

## Weight methods

How far each element moves towards the target.

- [`weights_none()`](https://tstev.github.io/bendR/reference/weights_none.md)
  : No weighting
- [`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)
  : Hadamard weighting

## Missing elements

Fill the missing elements of a matrix before bending, and see what the
known correlations allow for them.

- [`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md)
  : Fill the missing elements of a matrix
- [`fill_none()`](https://tstev.github.io/bendR/reference/fill_none.md)
  : No filling
- [`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md)
  [`fill_lower()`](https://tstev.github.io/bendR/reference/fill_trio.md)
  [`fill_middle()`](https://tstev.github.io/bendR/reference/fill_trio.md)
  [`fill_upper()`](https://tstev.github.io/bendR/reference/fill_trio.md)
  : Fill missing elements from the bounds of their trios
- [`fill_mean()`](https://tstev.github.io/bendR/reference/fill_mean.md)
  : Fill missing elements with the mean of the known correlations
- [`fill_value()`](https://tstev.github.io/bendR/reference/fill_value.md)
  : Fill missing elements with given values
- [`fill_within_bounds()`](https://tstev.github.io/bendR/reference/fill_within_bounds.md)
  : Keep a fill within the bounds of the known correlations
- [`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md)
  : Bounds on missing correlations

## Writing results

Write a bent matrix to disk for other software.

- [`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md)
  : Write a matrix to a file as its lower triangle

## Matrix tools

- [`is_pd()`](https://tstev.github.io/bendR/reference/is_pd.md)
  [`is_pd2()`](https://tstev.github.io/bendR/reference/is_pd.md) : Check
  whether a matrix is positive-definite
- [`cor2cov()`](https://tstev.github.io/bendR/reference/cor2cov.md) :
  Convert a correlation matrix to a covariance matrix
- [`tidy_matrix()`](https://tstev.github.io/bendR/reference/tidy_matrix.md)
  : A symmetric matrix as a data frame
- [`plot_matrix()`](https://tstev.github.io/bendR/reference/plot_matrix.md)
  : Plot a symmetric matrix

## Extending bendR

Write your own bend, weight or fill method, or handle the messages and
warnings of bendR in code.

- [`bendR-extending`](https://tstev.github.io/bendR/reference/bendR-extending.md)
  : Writing bend, weight and fill methods
- [`new_bend_method()`](https://tstev.github.io/bendR/reference/new_bend_method.md)
  : Create a bend method
- [`new_weight_method()`](https://tstev.github.io/bendR/reference/new_weight_method.md)
  : Create a weight method
- [`new_fill_method()`](https://tstev.github.io/bendR/reference/new_fill_method.md)
  : Create a fill method
- [`reconstruct()`](https://tstev.github.io/bendR/reference/reconstruct.md)
  : Reconstruct a matrix from eigenvalues
- [`bendR-conditions`](https://tstev.github.io/bendR/reference/bendR-conditions.md)
  : Messages, warnings and errors of bendR

## Example data

- [`V`](https://tstev.github.io/bendR/reference/matrices_jorjani.md)
  [`W`](https://tstev.github.io/bendR/reference/matrices_jorjani.md) :
  Illustrative covariance and weight matrices
- [`RG`](https://tstev.github.io/bendR/reference/matrices_ren.md)
  [`RG_SE`](https://tstev.github.io/bendR/reference/matrices_ren.md)
  [`RP`](https://tstev.github.io/bendR/reference/matrices_ren.md)
  [`RP_SE`](https://tstev.github.io/bendR/reference/matrices_ren.md)
  [`ren_traits`](https://tstev.github.io/bendR/reference/matrices_ren.md)
  : Genetic and phenotypic correlations of Chinese Holstein cows

## Package

- [`bendR`](https://tstev.github.io/bendR/reference/bendR-package.md)
  [`bendR-package`](https://tstev.github.io/bendR/reference/bendR-package.md)
  : bendR: Bend Covariance and Correlation Matrices into Shape
