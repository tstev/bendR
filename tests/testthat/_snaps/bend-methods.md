# a step() with `state` must return it

    Code
      bend(V, method = method_no_state())
    Condition <rlang_error>
      Error in `method_no_state()`:
      ! `step()` of the bend method must return `list(target = , state = )`, because it has a `state` argument.
      x It returned a double matrix.
      i Return the state for the next call as `state`, or remove the `state` argument and return the target matrix.

# `done` of a step() must be TRUE or FALSE

    Code
      bend(V, method = method_bad_done())
    Condition <rlang_error>
      Error in `method_bad_done()`:
      ! `step()` of the bend method must return the target matrix or `list(target = , state = )`.
      x Its `done` must be `TRUE` or `FALSE`, not `NA`.
      i Return `done = FALSE` until the bend method has converged, and `done = TRUE` from then on.

# bend() warns when it stops before the method is done

    Code
      fit <- bend(V, method = method_done_after(5L), control = bend_control(max_iter = 3,
        trace = FALSE))
    Condition <bendR_warning_max_iter>
      Warning in `bend()`:
      Bending with `method_done_after(5L)` and `weights_none()` didn't converge in 3 iterations.
      x The result is positive-definite, but the bend method hasn't reached its own convergence criterion.
      i Increase `max_iter` in `bend_control()`.

---

    Code
      fit <- bend(V, method = method_done_after(Inf, growth = 1), control = no_trace)
    Condition <bendR_warning_stalled>
      Warning in `bend()`:
      Bending with `method_done_after(Inf, growth = 1)` and `weights_none()` stalled at iteration 2 before converging.
      x The result is positive-definite, but the bend method hasn't reached its own convergence criterion.
      i The matrix no longer changes, so the convergence criterion of the bend method may be stricter than rounding errors allow. Loosen its tolerance, e.g. with a larger `conv_tol`.

# a method with `weights = "none"` only takes full steps

    Code
      bend(V, method = method_full(), weights = weights_own())
    Condition <rlang_error>
      Error in `bend()`:
      ! `method_full()` only works with `weights = weights_none()`.
      x `weights_own()` updates the matrix in its own way.
      i Leave out `weights`, or use a bend method that works with them, such as `method_jorjani()`.

# bend method constructors check their input

    Code
      new_bend_method(step = "not a function")
    Condition <rlang_error>
      Error in `new_bend_method()`:
      ! `step` must be a function, not the string "not a function".
    Code
      new_bend_method(step = function(mat) NULL, supports = "C")
    Condition <rlang_error>
      Error in `new_bend_method()`:
      ! `supports` must be one of "V" or "R", not "C".
    Code
      new_bend_method(step = function(mat) NULL, weights = "some")
    Condition <rlang_error>
      Error in `new_bend_method()`:
      ! `weights` must be one of "any" or "none", not "some".
      i Did you mean "none"?

# bend methods only support the declared types

    Code
      new_bend_method(step = function(mat) NULL, supports = character())
    Condition <rlang_error>
      Error in `new_bend_method()`:
      ! `supports` must contain "V", "R" or both.
    Code
      new_bend_method(step = function(mat) NULL, supports = 1)
    Condition <rlang_error>
      Error in `new_bend_method()`:
      ! `supports` must be a character vector, not the number 1.

# user-supplied functions are checked when methods are created

    Code
      new_bend_method(step = function(x) x)
    Condition <rlang_error>
      Error in `new_bend_method()`:
      ! `step` must be a function that `bend()` can call.
      x It lacks the argument `mat`.
      x It requires the argument `x`, which `bend()` doesn't supply.
      i It must have `mat` and can have `type` and `state`.
    Code
      new_bend_method(step = function(mat, type, state, extra) mat)
    Condition <rlang_error>
      Error in `new_bend_method()`:
      ! `step` must be a function that `bend()` can call.
      x It requires the argument `extra`, which `bend()` doesn't supply.
      i It must have `mat` and can have `type` and `state`.
    Code
      new_bend_method(step = function(...) NULL, init = function(x) NULL)
    Condition <rlang_error>
      Error in `new_bend_method()`:
      ! `init` must be a function that `bend()` can call.
      x It requires the argument `x`, which `bend()` doesn't supply.
      i It can have `mat`, `type`, and `missing`.
    Code
      new_bend_method(step = function(mat) NULL, fixed = function(x) x)
    Condition <rlang_error>
      Error in `new_bend_method()`:
      ! `fixed` must be a function that `bend()` can call.
      x It lacks the argument `state`.
      x It requires the argument `x`, which `bend()` doesn't supply.
      i It must have `state`.

