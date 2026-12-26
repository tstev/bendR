# Create a bend method

Use `new_bend_method()` to add your own way of making a matrix
positive-definite. In each iteration,
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) calls
[`step()`](https://rdrr.io/r/stats/step.html) to propose a *target* from
the current matrix, usually a positive-definite one, and moves the
matrix towards it with the weight method. A correlation matrix is then
rescaled to a unit diagonal by
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) itself, so
one method works for both matrix types. The built-in methods,
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md),
[`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md),
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
and
[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md),
are built the same way.

## Usage

``` r
new_bend_method(
  step,
  init = NULL,
  supports = NULL,
  weights = "any",
  fixed = NULL,
  call = rlang::caller_call()
)
```

## Arguments

- step:

  A function proposing the target. It has the argument `mat`, the
  current matrix, and can have `type` and `state`. It returns the target
  matrix, or, if it has `state`, `list(target = , state = )` with the
  state for the next call. The list can also have `done`, `TRUE` or
  `FALSE`. With `FALSE`,
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) goes on
  even when the matrix is positive-definite, for example to run the
  method to convergence.

- init:

  `NULL`, or a function computing the state of the first call of
  [`step()`](https://rdrr.io/r/stats/step.html). It is called once,
  before the first iteration, and can have `mat`, the input matrix,
  `type`, and `missing`, a logical matrix that is `TRUE` at the elements
  of `mat` that were missing and have been filled.

- supports:

  Matrix types the method supports: `"V"` (covariance), `"R"`
  (correlation) or both. If `NULL` (the default), both. This declares
  what the method can bend, unlike the `type` argument of
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md), which is
  the type of one matrix.

- weights:

  The weight methods the method works with, `"any"` (the default) or
  `"none"`. With `"none"`,
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) stops with
  an error unless the weights move every element fully to the target, as
  [`weights_none()`](https://tstev.github.io/bendR/reference/weights_none.md)
  does. Use it for a method that weights the change itself, as
  [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)
  does, or whose algorithm needs full steps, as
  [`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
  does.

- fixed:

  `NULL`, or a function returning the off-diagonal elements that
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) keeps
  fixed, as a logical vector or matrix. It has the argument `state`, the
  result of `init()`. A self-weighting method, which carries the
  standard errors itself, uses it to say which elements have a standard
  error of 0; see
  [`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md).

- call:

  The call shown in messages about the method and stored in the result
  of [`bend()`](https://tstev.github.io/bendR/reference/bend.md). The
  default, the call that created the method, such as
  `method_clip(floor = 0.001)`, rarely needs changing.

## Value

An object of class `bendR_method`.

## Details

[bendR-extending](https://tstev.github.io/bendR/reference/bendR-extending.md)
has the full contract for [`step()`](https://rdrr.io/r/stats/step.html)
and `init()`, and
[`vignette("extending-bendR")`](https://tstev.github.io/bendR/articles/extending-bendR.md)
writes methods step by step.

## See also

Other extending bendR:
[`bendR-conditions`](https://tstev.github.io/bendR/reference/bendR-conditions.md),
[`bendR-extending`](https://tstev.github.io/bendR/reference/bendR-extending.md),
[`new_fill_method()`](https://tstev.github.io/bendR/reference/new_fill_method.md),
[`new_weight_method()`](https://tstev.github.io/bendR/reference/new_weight_method.md),
[`reconstruct()`](https://tstev.github.io/bendR/reference/reconstruct.md)

## Examples

``` r
# The smallest possible method, for (co)variance matrices: floor the
# eigenvalues. Force the arguments, so that each method keeps its own value
method_floor <- function(floor = 1e-6) {
  force(floor)
  new_bend_method(
    step = function(mat) {
      eig <- eigen(mat, symmetric = TRUE)
      reconstruct(eig, pmax(eig$values, floor))
    },
    supports = "V"
  )
}

bend(V, method = method_floor(), type = "V")
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_floor()
#>   Weights                     weights_none()
#>   Smallest eigenvalue         -18.5 → 1.00e-06
#>   Condition number            399,000,000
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

# The same method for correlation matrices too. Without `supports` it
# supports both types, and bend() rescales a correlation matrix to a unit
# diagonal after each update
method_clip <- function(floor = 1e-6) {
  force(floor)
  new_bend_method(
    step = function(mat) {
      eig <- eigen(mat, symmetric = TRUE)
      reconstruct(eig, pmax(eig$values, floor))
    }
  )
}

bend(RG, method = method_clip(), type = "R")
#> <bend> 14x14 correlation matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_clip()
#>   Weights                     weights_none()
#>   Smallest eigenvalue         -0.506 → 8.66e-07
#>   Condition number            5,070,000
#>   Largest correlation change  0.970 → 0.773  [FSTC, CI]
#> 
#>           MAS    MET     KET   MY305   PY305   FY305    ASCS   ADSCC
#> MAS    1.0000 0.4182  0.1529  0.1531  0.0564 -0.0310  0.7646  0.6356
#> MET    0.4182 1.0000  0.3461  0.1787  0.1393  0.0359  0.1973  0.1900
#> KET    0.1529 0.3461  1.0000  0.0140  0.0256  0.0526  0.0915 -0.0558
#> MY305  0.1531 0.1787  0.0140  1.0000  0.8382  0.6338 -0.0424  0.0914
#> PY305  0.0564 0.1393  0.0256  0.8382  1.0000  0.8127 -0.0744  0.0590
#> FY305 -0.0310 0.0359  0.0526  0.6338  0.8127  1.0000 -0.1119 -0.0143
#> ASCS   0.7646 0.1973  0.0915 -0.0424 -0.0744 -0.1119  1.0000  0.8648
#> ADSCC  0.6356 0.1900 -0.0558  0.0914  0.0590 -0.0143  0.8648  1.0000
#> # 6 more traits: APROPER, AFATPER, CTFS, FSTC, NUMS, CI
#> # `as.matrix()` gives the whole matrix
#> # `summary()` shows all changes, `plot()` draws them

# `init()` and a `state` argument let a method remember the input; see
# vignette("extending-bendR") for examples
# method_higham() has a state that changes in every iteration, and its
# `step()` returns `done = FALSE` until the matrix no longer changes
```
