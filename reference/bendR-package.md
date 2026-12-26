# bendR: Bend Covariance and Correlation Matrices into Shape

Turns covariance and correlation matrices that are not positive-definite
into ones that are, while keeping them close to the original. This is
known as bending. Such matrices often arise when their elements are
estimated in separate analyses, as is common in genetic evaluations in
animal and plant breeding. The methods include those of Jorjani et al.
(2003)
[doi:10.3168/jds.S0022-0302(03)73646-7](https://doi.org/10.3168/jds.S0022-0302%2803%2973646-7)
and Higham (2002)
[doi:10.1093/imanum/22.3.329](https://doi.org/10.1093/imanum/22.3.329) .
Elements can be weighted by their precision, and missing elements can be
filled before bending.

## Glossary

- **Positive-definite**: a symmetric matrix whose eigenvalues are all
  positive, or, in bendR, all above a small tolerance; see
  [`is_pd()`](https://tstev.github.io/bendR/reference/is_pd.md).

- **Bending**: changing a matrix that isn't positive-definite as little
  as possible to make it positive-definite; see
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md).

- **Type**: `"V"` for a (co)variance matrix or `"R"` for a correlation
  matrix, which keeps its unit diagonal.

- **Iteration**: one round of bending, in which the bend method proposes
  a target and the weight method moves the matrix towards it. A
  correlation matrix is then rescaled to a unit diagonal.
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) repeats it
  until the matrix has converged.

- **Bend method**: how a target is proposed, such as
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md).

- **Target**: the positive-definite matrix that a bend method proposes
  in an iteration.

- **Weight method**: how far each element moves towards the target, such
  as
  [`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md).

- **Multiplier**: the fraction of the way an element moves towards the
  target in an iteration, from 0 (keep it) to 1 (move it fully).

- **Converged**: positive-definite and, with
  `bend_control(max_condition = )`, a condition number of at most that
  limit.

- **Condition number**: the largest eigenvalue divided by the smallest;
  see
  [`vignette("condition-number")`](https://tstev.github.io/bendR/articles/condition-number.md).

- **State**: what a method computes once, or carries from one iteration
  to the next; only needed to write your own methods, see
  [bendR-extending](https://tstev.github.io/bendR/reference/bendR-extending.md).

## See also

Useful links:

- <https://tstev.github.io/bendR/>

- <https://github.com/tstev/bendR>

- Report bugs at <https://github.com/tstev/bendR/issues>

## Author

**Maintainer**: Tomas Stevens <tomas@stevens.co.nl> \[copyright holder\]

Authors:

- Tomas Stevens <tomas@stevens.co.nl> \[copyright holder\]
