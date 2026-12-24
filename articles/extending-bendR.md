# Extending bendR

bendR bends a matrix with a *bend method*, which proposes a
positive-definite *target* in each iteration, and a *weight method*,
which decides how far each element moves towards it. A *fill method*
supplies values for missing elements before bending starts. Any bend
method works with any weight method and any fill method, and
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) does the
rest. It checks the input and the results of your functions, counts
iterations and decides when to stop. The built-in methods, such as
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
and
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md),
are built with the functions used here, so you can write your own the
same way. This article assumes you have read
[`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md)
and can write R functions that return functions. `?bendR-extending` is
the reference for everything it shows. New features of this interface
come as optional arguments and optional results, so the methods you
write keep working with later versions of bendR.

``` r

library(bendR)
```

## Your first bend method

The simplest idea is to floor the eigenvalues. Replace every eigenvalue
below a floor with the floor, and rebuild the matrix.
[`new_bend_method()`](https://tstev.github.io/bendR/reference/new_bend_method.md)
takes a [`step()`](https://rdrr.io/r/stats/step.html) function that does
this and returns the target:

``` r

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

fit <- bend(V, method = method_floor())
fit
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
```

- [`step()`](https://rdrr.io/r/stats/step.html) receives the current
  matrix as `mat` and returns the target. It gets only the arguments it
  asks for. It could also ask for `type`, `"V"` or `"R"`, and for
  `state`, used below.
  [`reconstruct()`](https://tstev.github.io/bendR/reference/reconstruct.md)
  rebuilds a matrix from an eigen-decomposition and new eigenvalues.
- `supports = "V"` says the method is for (co)variance matrices only.
  With a correlation matrix,
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) stops with
  an error that names the method.
- `force(floor)` fixes the value when the method is created, not when
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) first uses
  it, so that methods created in a loop each keep their own value.

Checking the arguments forces them too, and reports a mistake where it
is made, not in the middle of
[`bend()`](https://tstev.github.io/bendR/reference/bend.md):

``` r

method_checked <- function(floor = 1e-6) {
  if (!is.numeric(floor) || length(floor) != 1 || floor <= 0) {
    stop("`floor` must be a single positive number.", call. = FALSE)
  }
  method_floor(floor)
}

method_checked(-1)
#> Error:
#> ! `floor` must be a single positive number.
```

## Correlation matrices

A correlation matrix must keep its unit diagonal. After each update,
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) rescales it
to a unit diagonal, as
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
does, so your method doesn’t have to. Rescaling keeps a
positive-definite matrix positive-definite, and a matrix whose diagonal
is already 1 is left as it is. The same floor therefore works for
correlation matrices once you drop `supports = "V"`:

``` r

method_clip <- function(floor = 1e-6) {
  force(floor)
  new_bend_method(
    step = function(mat) {
      eig <- eigen(mat, symmetric = TRUE)
      reconstruct(eig, pmax(eig$values, floor))
    }
  )
}

fit_r <- bend(RG, method = method_clip(), type = "R")
range(diag(as.matrix(fit_r)))
#> [1] 1 1
```

## Carrying state

A floor in the units of the matrix is hard to choose. A floor relative
to the largest eigenvalue $`\lambda_{\max}`$ is easier. It is
$`\epsilon \, \lambda_{\max}`$, with $`\epsilon`$ the argument `eps`.
With `eps = 1e-3` the condition number of the target is at most 1000,
for any matrix. The largest eigenvalue of the input is needed in every
iteration, but [`step()`](https://rdrr.io/r/stats/step.html) only sees
the current matrix, so `init()` computes it once, before the first
iteration, and every [`step()`](https://rdrr.io/r/stats/step.html)
passes it on as `state`. The built-in
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
works this way. Written as a method of your own, it is:

``` r

method_relative_floor <- function(eps = 1e-3) {
  if (!is.numeric(eps) || length(eps) != 1 || eps <= 0) {
    stop("`eps` must be a single positive number.", call. = FALSE)
  }

  new_bend_method(
    init = function(mat) {
      lambda_max <- max(eigen(mat, symmetric = TRUE, only.values = TRUE)$values)
      if (lambda_max <= 0) {
        stop("The largest eigenvalue of `mat` must be positive.", call. = FALSE)
      }
      eps * lambda_max
    },
    step = function(mat, state) {
      eig <- eigen(mat, symmetric = TRUE)
      target <- reconstruct(eig, pmax(eig$values, state))
      list(target = target, state = state)
    }
  )
}

fit_scaled <- bend(V, method = method_relative_floor())
summary(fit_scaled)$condition
#> before  after 
#>     NA   1000
```

A [`step()`](https://rdrr.io/r/stats/step.html) with a `state` argument
returns `list(target = , state = )`, and the next call gets exactly that
state, so a value that every call needs must be returned by every call.
An error in `init()`, here when the largest eigenvalue isn’t positive,
is reported by
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) with the
call that created the method. Compare the condition number with that of
`method_floor()`:

``` r

summary(fit)$condition
#>    before     after 
#>        NA 399476000
```

With a weight method the matrix moves only part of the way to the
target, and [`bend()`](https://tstev.github.io/bendR/reference/bend.md)
stops as soon as it is positive-definite, so a weighted result can have
a much larger condition number than its target. Ask for the bound with
`bend_control(max_condition = )`.

### A state that changes

The state can also change in every iteration. Higham’s method for the
nearest correlation matrix alternates between flooring the eigenvalues
and setting the diagonal to 1. Dykstra’s correction, the change the
floor made in the last iteration, is undone before the next floor. It
can’t be recomputed from the matrix, so it is the state, and every
[`step()`](https://rdrr.io/r/stats/step.html) returns a new one.

Such an algorithm has converged only when the matrix no longer changes,
which is often many iterations after it is first positive-definite. A
[`step()`](https://rdrr.io/r/stats/step.html) says so with `done` in its
result, besides `target` and `state`.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) goes on
while `done` is `FALSE`, even when the matrix is positive-definite. A
[`step()`](https://rdrr.io/r/stats/step.html) without `done` is done in
every iteration. The algorithm also needs full steps, so the method
declares `weights = "none"`.

``` r

method_higham <- function(eps = 1e-4, tol = 1e-8) {
  force(eps)
  force(tol)
  new_bend_method(
    supports = "R",
    weights = "none",
    init = \(mat) 0 * mat,
    step = function(mat, state) {
      r <- mat - state
      eig <- eigen(r, symmetric = TRUE)
      x <- reconstruct(eig, pmax(eig$values, eps))
      correction <- x - r
      diag(x) <- 1
      done <- max(abs(x - mat)) <= tol
      list(target = x, state = correction, done = done)
    }
  )
}

fit_higham <- bend(RG, method = method_higham(), type = "R")
fit_higham$iterations
#> [1] 28
first_pd <- min(fit_higham$trace$iteration[fit_higham$trace$min_eigenvalue > 0])
first_pd
#> [1] 13
```

Here [`step()`](https://rdrr.io/r/stats/step.html) sets the diagonal to
1 itself, because the method needs a projection, and the rescaling that
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) does isn’t
one. A target with a unit diagonal is left as it is by that rescaling.
The matrix is positive-definite after 13 iterations, and the method has
converged after 28.

## Your first weight method

The simplest weight method gives every element the same *multiplier*,
the fraction of the way it moves towards the target (see “How the
multipliers work” in
[`?weights_hadamard`](https://tstev.github.io/bendR/reference/weights_hadamard.md)).
`init()` returns it once, before the first iteration:

``` r

weights_half <- function() {
  new_weight_method(init = \() 0.5)
}

bend(V, method = method_relative_floor(), weights = weights_half())
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 6 iterations
#>   Method                      method_relative_floor()
#>   Weights                     weights_half()
#>   Smallest eigenvalue         -18.5 → 0.104
#>   Condition number            3,848
#>   Largest correlation change  0.800 → 0.695  [2, 4]
#>   Largest variance change     100 → 107  [2], +6.6%
#> 
#>       [,1]  [,2]  [,3]  [,4]  [,5]
#> [1,] 103.2  90.8  79.4  44.6  37.1
#> [2,]  90.8 106.6  94.1  74.1  44.6
#> [3,]  79.4  94.1 102.6  94.1  79.4
#> [4,]  44.6  74.1  94.1 106.6  90.8
#> [5,]  37.1  44.6  79.4  90.8 103.2
#> # `summary()` shows all changes, `plot()` draws them
```

`init()` can instead return a matrix of multipliers between 0 and 1, as
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)
does from record counts or standard errors.

For full control, give
[`new_weight_method()`](https://tstev.github.io/bendR/reference/new_weight_method.md)
an [`update()`](https://rdrr.io/r/stats/update.html) function, which
computes the next matrix itself from the current matrix `mat`, the
`target` and the `state`, the result of `init()`. Unlike the state of a
bend method, it is the same in every iteration. This weight method
limits how much any element can change in one iteration:

``` r

weights_capped <- function(fraction = 0.05) {
  force(fraction)
  new_weight_method(
    init = function(mat) fraction * max(abs(mat)),
    update = function(mat, target, state) {
      mat + pmax(pmin(target - mat, state), -state)
    }
  )
}

fit_capped <- bend(
  V,
  method = method_relative_floor(),
  weights = weights_capped()
)
fit_capped$iterations
#> [1] 2
```

With a custom [`update()`](https://rdrr.io/r/stats/update.html),
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) doesn’t know
the multipliers, so the `weighted_distance` column of the trace is `NA`.

A bend method can also weight the change itself. It takes its weight
data as arguments of its constructor, returns the weighted next matrix
as its target, and is used with the default `weights = weights_none()`.
Combined with another weight method, the change would be weighted twice,
so declare it with `new_bend_method(weights = "none")`.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) then stops
with an error for weights that move some elements only part of the way.

## Your first fill method

A matrix can lack elements, such as a correlation that no analysis
estimated. [`bend()`](https://tstev.github.io/bendR/reference/bend.md)
doesn’t accept `NA` unless you give it a *fill method*, which proposes a
value for each missing element once, before bending. A fill method has
one function, `fill()`. It gets the matrix as correlations, with `NA` at
the missing elements, and returns it with those elements filled:

``` r

fill_zero <- function() {
  new_fill_method(
    fill = function(mat) {
      mat[is.na(mat)] <- 0
      mat
    }
  )
}

V_gaps <- V
V_gaps[1, 3] <- V_gaps[3, 1] <- NA

fit_zero <- bend(V_gaps, method = method_scaled_clip(), fill = fill_zero())
#> Filled 1 missing element with `fill_zero()`.
fit_zero$filled[1, 3]
#> [1] 0
```

`fill()` always works with correlations.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) converts a
(co)variance matrix and scales the filled values back, so the same
method serves both matrix types. It must leave the known elements as
they are, and fill with values between -1 and 1;
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) checks both.

`fill()` can also have the argument `missing`, a logical matrix that is
`TRUE` at the missing elements. This method fills with a quantile of the
known correlations:

``` r

fill_quantile <- function(prob = 0.5) {
  force(prob)
  new_fill_method(
    fill = function(mat, missing) {
      known <- !missing & row(mat) != col(mat)
      mat[missing] <- quantile(mat[known], prob)
      mat
    }
  )
}

filled <- fill_missing(V_gaps, fill = fill_quantile(0.25))
#> Filled 1 missing element with `fill_quantile(0.25)`.
filled[1, 3]
#> [1] 40
```

[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md)
runs a fill method without bending, to look at what it does. The same
logical matrix reaches the other methods. `init()` of a bend or a weight
method can have a `missing` argument, to treat the filled elements
differently.
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)
uses it to let them move fully to the target.

A filled value is an assumption, not an estimate.
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md)
shows the interval that the known correlations leave for a missing one,
which the built-in
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md)
uses. A method of your own doesn’t have to look at those bounds. Wrap it
in
[`fill_within_bounds()`](https://tstev.github.io/bendR/reference/fill_within_bounds.md),
which moves a fill that contradicts the known correlations to the
nearest value they allow:

``` r

filled <- fill_missing(V_gaps, fill = fill_within_bounds(fill_quantile(0.25)))
#> Filled 1 missing element with `fill_within_bounds(fill_quantile(0.25))`.
filled[1, 3]
#> [1] 66.61818
```

## Compare your method

Does your method give a different result from the built-in ones, and
where?
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
takes the arguments of
[`bend()`](https://tstev.github.io/bendR/reference/bend.md), each of
which can be a list, bends once for every combination, and shows how
much the bent correlations differ. Your methods go into those lists like
any other:

``` r

bend_sensitivity(
  V_gaps,
  method = list(jorjani = method_jorjani(), scaled = method_scaled_clip()),
  fill = list(trio = fill_trio(), zero = fill_zero())
)
#> Filled 1 missing element with each of 2 fill methods.
#> <bend_sensitivity> 5x5 (co)variance matrix
#> ✔ 4 of 4 bends converged
#>   Varied        method (2), fill (2)
#>   Median range  0.0425
#> 
#> Range of the filled correlations
#>            all  method  fill
#>   [1, 3] 0.626 0.00162 0.626
#> 
#> Range of the known correlations, largest first
#>             all   method   fill
#>   [2, 3] 0.2014 0.003105 0.1995
#>   [1, 2] 0.1419 0.001728 0.1402
#>   [3, 5] 0.0987 0.001851 0.0978
#>   [4, 5] 0.0448 0.001797 0.0430
#>   [1, 5] 0.0425 0.000821 0.0418
#> # 4 more in `$range`
#> 
#> Range of the variances, relative to the reference, largest first
#>         all method  fill
#>   [3] 12.1%   0.3% 11.9%
#>   [2]  9.2%   0.2%  9.1%
#>   [1]  7.1%   0.1%  7.0%
#>   [4]  4.1%   0.2%  4.0%
#>   [5]  0.8%   0.1%  0.7%
```

The first entry of a list is the reference. The columns `method` and
`fill` give the range over that list alone, with the other at its
reference, so they say whether a correlation depends more on the bend
method or on the fill.

A small range says that the choice doesn’t matter for that correlation.
A large range doesn’t say which choice is right. It says to report the
choice, or to find better information.

## Test your method

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) checks the
results of your functions every time it calls them, so a method that
breaks the contract fails on the first call, with an error that names
it. What is left to test is whether the method does what you want, on a
matrix that needs bending, because
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) returns a
positive-definite matrix unchanged without calling your method. In the
tests of your own package, with testthat:

``` r

test_that("method_floor() bends V", {
  fit <- bend(V, method = method_floor())

  expect_true(fit$converged)
  expect_true(is_pd(as.matrix(fit)))
})

test_that("method_clip() keeps the unit diagonal of RG", {
  fit <- bend(RG, method = method_clip(), type = "R")

  expect_true(fit$converged)
  expect_equal(diag(as.matrix(fit)), rep(1, nrow(RG)))
})
```
