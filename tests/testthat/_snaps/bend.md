# multipliers are matched to the matrix by name

    Code
      bend_with(other)
    Condition <bendR_error_input>
      Error in `weights_hadamard()`:
      ! The matrix of multipliers of `weights_hadamard(n = n)` must have the same row and column names as `mat`, in any order.
      x Names in only one of them: "x1", "x2", "x3", "x4", "x5", "t1", "t2", "t3", "t4", and "t5".
      i Remove the names of one of them to match by position.

# non-convergence is reported

    Code
      fit <- bend(V, method = method_jorjani(), weights = weights_hadamard(n = W),
      control = bend_control(max_iter = 2, trace = FALSE))
    Condition <bendR_warning_max_iter>
      Warning in `bend()`:
      Bending with `method_jorjani()` and `weights_hadamard(n = W)` didn't converge in 2 iterations.
      x The result isn't positive-definite: its smallest eigenvalue is -10.98.
      i Increase `max_iter` in `bend_control()`.

# the warning points to an outlying weight that dominates

    Code
      fit <- bend(RG, method = method_jorjani(), weights = weights_hadamard(se = se),
      control = bend_control(max_iter = 20, trace = FALSE))
    Condition <bendR_warning_max_iter>
      Warning in `bend()`:
      Bending with `method_jorjani()` and `weights_hadamard(se = se)` didn't converge in 20 iterations.
      x The result isn't positive-definite: its smallest eigenvalue is -0.5066.
      i Increase `max_iter` in `bend_control()`.
      i 2 elements are kept fixed, which can make a positive-definite result impossible.
      i The median multiplier is 8.4e-06 times the largest, so most elements barely move. One very large weight may dominate the scaling; see `weights_hadamard()`.

# a method that stops changing the matrix stays above max_condition

    Code
      schaeffer <- bend(V, method = method_schaeffer(), control = bend_control(
        max_condition = 100, trace = FALSE))
    Condition <bendR_warning_stalled>
      Warning in `bend()`:
      Bending with `method_schaeffer()` and `weights_none()` stalled at iteration 2 before converging.
      x The condition number of the result, 5,161, is above `max_condition = 100`.
      i The bend method doesn't lower the condition number any further. Use a bend method with a higher floor for the eigenvalues, e.g. a larger `eps`, or a larger `max_condition`.

# digits are significant digits for a (co)variance matrix

    Code
      bend(V, method_jorjani(), control = bend_control(digits = 0))
    Condition <rlang_error>
      Error in `bend()`:
      ! `digits` must be at least 1 to round to significant digits, not 0.
      i Use `rounding = "decimals"` to round to 0 decimals.

# digits needs a bend method with a floor that fits

    Code
      fit_decimals <- bend(V, method_jorjani(), control = decimals)
    Condition <bendR_warning_stalled>
      Warning in `bend()`:
      Bending with `method_jorjani()` and `weights_none()` stalled at iteration 2 before converging.
      x The matrix is positive-definite, but not when rounded to 2 decimals: its smallest eigenvalue is then -0.001936, and 1e-04 before rounding.
      i Increase `digits` in `bend_control()`, or use a bend method with a higher floor for the eigenvalues: about 0.01 or more for 2 decimals.
    Code
      fit_significant <- bend(V, method = method_jorjani(), control = bend_control(
        digits = 4, trace = FALSE))
    Condition <bendR_warning_stalled>
      Warning in `bend()`:
      Bending with `method_jorjani()` and `weights_none()` stalled at iteration 2 before converging.
      x The matrix is positive-definite, but not when rounded to 4 significant digits: its smallest eigenvalue is then -0.007024, and 1e-04 before rounding.
      i Increase `digits` in `bend_control()`, or use a bend method with a higher floor for the eigenvalues: about 0.4 or more for 4 significant digits, 0.001 times the largest eigenvalue, as with `method_scaled_clip(eps = 0.001)`.

# max_correlation can't cap fixed elements

    Code
      bend(V, method_jorjani(), weights = weights_hadamard(multipliers = fixed),
      control = control)
    Condition <rlang_error>
      Error in `bend()`:
      ! Can't cap elements that bending keeps fixed at `max_correlation = 0.8`.
      x Element [1, 2] has a multiplier of 0 and an absolute correlation above 0.8 in the input.
      i Increase `max_correlation` in `bend_control()`, or give this element a positive multiplier.
    Code
      bend(named, method = method_jorjani(), weights = weights_hadamard(multipliers = 0 *
        W, scale = FALSE), control = control)
    Condition <rlang_error>
      Error in `bend()`:
      ! Can't cap elements that bending keeps fixed at `max_correlation = 0.8`.
      x Elements [t1, t2], [t2, t3], [t3, t4], and [t4, t5] have a multiplier of 0 and an absolute correlation above 0.8 in the input.
      i Increase `max_correlation` in `bend_control()`, or give these elements a positive multiplier.
    Code
      bend(-V, method_jorjani(), control = control)
    Condition <bendR_error_input>
      Error in `bend()`:
      ! Can't cap correlations with `max_correlation` when a variance isn't positive.
      x The variances of traits 1, 2, 3, 4, and 5 aren't positive.

# fixed elements can't go over the limit during bending

    Code
      bend(v, method = method_keep_total, weights = weights, type = "V", control = bend_control(
        max_correlation = 0.8))
    Condition <rlang_error>
      Error in `bend()`:
      ! Can't cap elements that bending keeps fixed at `max_correlation = 0.8`.
      x Element [1, 2] has a multiplier of 0, and its absolute correlation went above 0.8 after iteration 1 because bending changed the variances.
      i Increase `max_correlation` in `bend_control()`, or give this element a positive multiplier.

# the symmetry check ignores attributes other than the names

    Code
      bend(other_names, method_jorjani())
    Condition <rlang_error>
      Error in `bend()`:
      ! `mat` must be a symmetric matrix.
      x Its row and column names differ.

# helpful errors for invalid input

    Code
      bend(V[, 1:2], method_jorjani())
    Condition <rlang_error>
      Error in `bend()`:
      ! `mat` must be a square matrix, not a 5x2 matrix.
    Code
      bend(non_symmetric_matrix(), method_jorjani())
    Condition <rlang_error>
      Error in `bend()`:
      ! `mat` must be a symmetric matrix.
      x `mat[2, 3]` and `mat[3, 2]` differ by 2.38.
      i If that is rounding error, use `(mat + t(mat)) / 2`.
    Code
      bend(V + upper.tri(V) * 1e-10, method_jorjani())
    Condition <rlang_error>
      Error in `bend()`:
      ! `mat` must be a symmetric matrix.
      x `mat[1, 2]` and `mat[2, 1]` differ by 1e-10.
      i If that is rounding error, use `(mat + t(mat)) / 2`.
    Code
      bend(V, method = "jorjani")
    Condition <rlang_error>
      Error in `bend()`:
      ! `method` must be a bend method, not the string "jorjani".
      i Use a call such as `method_jorjani()`.
    Code
      bend(V, method_jorjani(), weights = W)
    Condition <rlang_error>
      Error in `bend()`:
      ! `weights` must be a weight method, not a double matrix.
      i Use a call such as `weights_hadamard(n = n)`.
    Code
      bend(V, method_jorjani(), control = list(max_iter = 10))
    Condition <rlang_error>
      Error in `bend()`:
      ! `control` must be a `bend_control()` object, not a list.
    Code
      bend(RG, method = method_only_v())
    Condition <rlang_error>
      Error in `bend()`:
      ! `method_only_v()` doesn't support matrix type "R".
      i Supported types: "V".
    Code
      bend(V, method_jorjani(), type = "R")
    Condition <rlang_error>
      Error in `bend()`:
      ! `mat` must be a correlation matrix.
      x Its diagonal must be 1, but is 100 for trait 1.
      i Use `type = "V"` for a (co)variance matrix.
    Code
      bend(replace(V, c(1, 2), NaN), method_jorjani())
    Condition <rlang_error>
      Error in `bend()`:
      ! `mat` can't contain NaN values.
      x NaN at [1, 1] and [2, 1].
      i NaN usually means a failed calculation. Use NA for a missing element.
    Code
      bend(V, method_jorjani(), bogus = 1)
    Condition <rlib_error_dots_nonempty>
      Error in `bend()`:
      ! `...` must be empty.
      x Problematic argument:
      * bogus = 1

# type = "R" bends correlations outside [-1, 1] into range

    Code
      fit <- bend(out_of_range, method_jorjani(), type = "R", control = no_trace)
    Condition <bendR_warning_out_of_range>
      Warning in `bend()`:
      `mat` has 1 correlation outside [-1, 1]: [MAS, MET] = 1.05.
      i Bending brings it into range.
      i Check that it isn't an error in the input.

# type is a single string or NULL

    Code
      bend(V, method_jorjani(), type = c("V", "R"))
    Condition <rlang_error>
      Error in `bend()`:
      ! `type` must be a single string or `NULL`, not a character vector.
    Code
      bend(V, method_jorjani(), type = c("R", "V"))
    Condition <rlang_error>
      Error in `bend()`:
      ! `type` must be a single string or `NULL`, not a character vector.
    Code
      bend(V, method_jorjani(), type = "C")
    Condition <rlang_error>
      Error in `bend()`:
      ! `type` must be one of "R" or "V", not "C".
    Code
      bend(V, method_jorjani(), type = "auto")
    Condition <rlang_error>
      Error in `bend()`:
      ! `type` must be one of "R" or "V", not "auto".

# results of user-supplied functions are checked

    Code
      bend(V, method = step_returning(list(target = V)))
    Condition <rlang_error>
      Error in `step_returning()`:
      ! `step()` of the bend method must return the target matrix or `list(target = , state = )`.
      x It lacks `state`.
      i Use `state = NULL` when the next call needs nothing from this one.
    Code
      bend(V, method = step_returning(list(target = V, states = NULL)))
    Condition <rlang_error>
      Error in `step_returning()`:
      ! `step()` of the bend method must return the target matrix or `list(target = , state = )`.
      x It lacks `state`.
      x It also has `states`.
      i Use `state = NULL` when the next call needs nothing from this one.
    Code
      bend(V, method = step_returning(list(target = V[1:2, 1:2], state = NULL)))
    Condition <rlang_error>
      Error in `step_returning()`:
      ! The target returned by `step()` of the bend method must be a 5x5 matrix, not a 2x2 matrix.
    Code
      bend(V, method = step_returning(list(target = V * NA, state = NULL)))
    Condition <rlang_error>
      Error in `step_returning()`:
      ! The target returned by `step()` of the bend method must contain only finite values.
    Code
      bend(V, method = step_returning(list(target = "V", state = NULL)))
    Condition <rlang_error>
      Error in `step_returning()`:
      ! The target returned by `step()` of the bend method must be a numeric matrix, not the string "V".
    Code
      bend(V, method = step_returning(V[1:2, 1:2]))
    Condition <rlang_error>
      Error in `step_returning()`:
      ! The target returned by `step()` of the bend method must be a 5x5 matrix, not a 2x2 matrix.
    Code
      bend(V, method_jorjani(), weights = weights_returning(init = W[1:2, 1:2]))
    Condition <rlang_error>
      Error in `weights_returning()`:
      ! `init()` of the weight method must return a single number or a 5x5 matrix of finite, non-negative multipliers.
      x It returned a 2x2 matrix.
    Code
      bend(V, method_jorjani(), weights = weights_returning(init = -1))
    Condition <rlang_error>
      Error in `weights_returning()`:
      ! `init()` of the weight method must return a single number or a 5x5 matrix of finite, non-negative multipliers.
      x It returned the number -1.
    Code
      bend(V, method_jorjani(), weights = weights_returning(update = function(mat,
        target) mat[1, ]))
    Condition <rlang_error>
      Error in `weights_returning()`:
      ! The matrix returned by `update()` of the weight method must be a numeric matrix, not a double vector.

# the result of step() is checked at every call

    Code
      bend(V, method = method_drops_state(), weights = weights_hadamard(n = W))
    Condition <rlang_error>
      Error in `method_drops_state()`:
      ! `step()` of the bend method must return `list(target = , state = )`, because it has a `state` argument.
      x It returned a double matrix.
      i Return the state for the next call as `state`, or remove the `state` argument and return the target matrix.

# bend() refuses updates that could diverge

    Code
      bend(V, method_jorjani(), weights = weights_hadamard(se = se, scale = FALSE))
    Condition <rlang_error>
      Error in `weights_hadamard()`:
      ! The multipliers of `weights_hadamard(se = se, scale = FALSE)` must be at most 1.
      x The largest is 4. A multiplier above 1 moves an element past the target, so bending can diverge.
      i Divide them by their largest value, e.g. with `scale = TRUE` in `weights_hadamard()`.
    Code
      bend(V, method_jorjani(), weights = weights_hadamard(multipliers = over, scale = FALSE))
    Condition <rlang_error>
      Error in `weights_hadamard()`:
      ! The multipliers of `weights_hadamard(...)` must be at most 1.
      x The largest is 1.1. A multiplier above 1 moves an element past the target, so bending can diverge.
      i Divide them by their largest value, e.g. with `scale = TRUE` in `weights_hadamard()`.
    Code
      bend(RG, method = method_negative(), type = "R")
    Condition <rlang_error>
      Error in `method_negative()`:
      ! Can't rescale the correlation matrix to a unit diagonal after iteration 1.
      x The smallest element of its diagonal is -1.
      i The targets of a bend method for correlation matrices must have a positive diagonal.

# errors inside user-supplied functions name the method

    Code
      bend(V, method = method_broken())
    Condition <rlang_error>
      Error in `method_broken()`:
      ! Can't compute the target of the bend method.
      Caused by error in `step()`:
      ! something went wrong

# a stack overflow inside a user-supplied function names the method

    Code
      bend(V, method = method_recursive())
    Condition <rlang_error>
      Error in `method_recursive()`:
      ! Can't compute the target of the bend method.
      Caused by error:
      ! <base R>

# bend() guesses a correlation matrix from its diagonal

    Code
      fit <- bend(RG, method_jorjani(), control = no_trace)
    Message <bendR_message_type>
      Treating `mat` as a correlation matrix, because its diagonal is 1.
      i Set `type = "R"` to confirm this, or `type = "V"` for a (co)variance matrix.

---

    Code
      fit <- bend(out_of_range, method_jorjani(), control = no_trace)
    Message <bendR_message_type>
      Treating `mat` as a correlation matrix, because its diagonal is 1.
      i Set `type = "R"` to confirm this, or `type = "V"` for a (co)variance matrix.
    Condition <bendR_warning_out_of_range>
      Warning in `bend()`:
      `mat` has 1 correlation outside [-1, 1]: [MAS, MET] = 1.05.
      i Bending brings it into range.
      i Check that it isn't an error in the input.

# bend() says when elements won't move

    Code
      fit <- bend(RP, method_jorjani(), weights = weights_hadamard(se = RP_SE), type = "R")
    Message <bendR_message_fixed>
      30 elements won't move, because their multiplier is 0.
      i The other elements take all the change.
      i If the 0 comes from rounding, use a small value instead, e.g. `pmax(se, 0.005)` for standard errors rounded to two decimals.
    Code
      fit <- bend(V, method_jorjani(), weights = weights)
    Message <bendR_message_fixed>
      1 element won't move, because its multiplier is 0.
      i The other elements take all the change.
      i If the 0 comes from rounding, use a small value instead, e.g. `pmax(se, 0.005)` for standard errors rounded to two decimals.

# bend() and bend_sensitivity() ask for a method, as there is no default

    Code
      bend(V)
    Condition <rlang_error>
      Error in `bend()`:
      ! `method` must be supplied.
      i Choose `method_higham()`, `method_jorjani()`, `method_scaled_clip()`, `method_schaeffer()`, or `method_weighted_nearest()`.
      i `vignette("bendR")` compares them.
    Code
      bend_sensitivity(V, weights = list(weights_none(), weights_hadamard(n = W)))
    Condition <rlang_error>
      Error in `bend_sensitivity()`:
      ! `method` must be supplied.
      i Choose `method_higham()`, `method_jorjani()`, `method_scaled_clip()`, `method_schaeffer()`, or `method_weighted_nearest()`.
      i `vignette("bendR")` compares them.

