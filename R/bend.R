#' Bend a matrix to positive-definiteness
#'
#' Turns a symmetric (co)variance or correlation matrix that isn't
#' positive-definite into one that is, changing it as little as possible.
#' Give `weights`, such as [weights_hadamard()], to let less reliable elements
#' change more. Use [summary.bend()] or [plot()][autoplot.bend()] to see how
#' much the matrix changed.
#'
#' [bend()] repeats a bend method until the matrix is positive-definite, or
#' until it reaches the maximum number of iterations. [bend_control()] sets
#' the limits, and can also ask for a well-conditioned result. A method such
#' as [method_higham()] can ask to go on until it has converged. Rounding can
#' undo a bend, so if you use the result with a limited number of digits, set
#' `bend_control(digits = )`.
#'
#' With `type = NULL`, a matrix with a unit diagonal and all values in
#' \[-1, 1\] is treated as a correlation matrix and anything else as a
#' (co)variance matrix. `bend()` says so when it detects a correlation matrix;
#' pass `type` to skip the message.
#'
#' Bending a (co)variance matrix can change the variances as well as the
#' correlations. [method_higham()] keeps the variances, and so does a multiplier
#' of 0 on the diagonal in [weights_hadamard()], or a standard error of 0 there
#' in [method_weighted_nearest()].
#' `vignette("covariance-or-correlation")` shows these and other ways to keep
#' them.
#'
#' @param mat A symmetric numeric matrix (covariance or correlation). It
#'   can have `NA` at missing off-diagonal elements if you choose a fill
#'   method with `fill`.
#' @param method A bend method, created by a `method_*()` function, such as
#'   [method_jorjani()] or [method_higham()], or by [new_bend_method()]. There
#'   is no default, because the methods suit different matrices.
#'   `vignette("bendR")` compares them.
#' @param weights A weight method that decides how far each element moves
#'   towards the target in each iteration: [weights_none()] (the default,
#'   unweighted bending), [weights_hadamard()] or one created by
#'   [new_weight_method()]. See [weights_hadamard()] for how the multipliers
#'   work.
#' @param fill A fill method that proposes a value for each missing element
#'   (`NA`) of `mat` before bending: [fill_none()] (the default, which
#'   doesn't accept missing elements), [fill_trio()], [fill_mean()],
#'   [fill_value()] or one created by [new_fill_method()]. See "Missing
#'   elements".
#' @param type `"V"` for a (co)variance matrix or `"R"` for a correlation
#'   matrix, which keeps its unit diagonal. With `"R"`, estimates outside
#'   \[-1, 1\] are allowed and bent back into range with a warning; with
#'   `NULL` (the default), the type is detected.
#' @param control Iteration settings, created by [bend_control()].
#'
#' @return An object of class `bend`: a list with
#'   * `result`: the bent matrix (also available with `as.matrix()`), rounded
#'     if `bend_control(digits = )` is set.
#'   * `input`: the input matrix, `mat`, as given.
#'   * `missing`: a logical matrix that is `TRUE` at the missing elements of
#'     `mat`, or `NULL` when it has none.
#'   * `fixed`: a logical matrix that is `TRUE` at the off-diagonal elements
#'     that bending didn't change, because they have a multiplier of 0, or a
#'     standard error of 0 in [method_weighted_nearest()]. `NULL` when there
#'     are none, or when the multipliers are unknown (with a custom
#'     `update()`).
#'   * `filled`: `mat` with its missing elements filled by the fill method,
#'     the matrix that bending started from, or `NULL` when `mat` has no
#'     missing elements.
#'   * `iterations`: the number of iterations performed.
#'   * `positive_definite`: whether all eigenvalues of `result` are above
#'     `bend_control(tol = )`, the rule of [is_pd()].
#'   * `converged`: whether `result` is positive-definite and, with
#'     `max_condition`, has a condition number of at most that limit. A bend
#'     method that runs to convergence, such as [method_higham()], must also
#'     have converged. Without `max_condition` or such a method it equals
#'     `positive_definite`; see [bend_control()].
#'   * `type`: the matrix type used, `"V"` or `"R"`.
#'   * `method`, `weights`, `fill`: the calls that created the bend, weight
#'     and fill methods, such as `method_jorjani()`.
#'   * `control`: the settings used, from [bend_control()]. With `digits`, its
#'     `rounding` is the one that was used, also when you left the choice to
#'     `bend()`.
#'   * `eigenvalues`: a list with `before` and `after`, the eigenvalues of `mat`
#'     (or of `filled` when `mat` has missing elements) and of `result`.
#'     `before` is taken before capping with `bend_control(max_correlation = )`
#'     and rounding with `bend_control(digits = )`.
#'   * `trace`: unless `bend_control(trace = FALSE)`, a data frame with one row
#'     per iteration; see "Iteration trace". `NULL` otherwise.
#'
#' @section Missing elements:
#'
#' By default `bend()` stops when `mat` has `NA`. With a fill method in
#' `fill`, it fills the missing elements once, before the first iteration,
#' and then bends the filled values like any other element.
#' [weights_hadamard()] lets you choose how freely they move, and
#' [fill_missing()] describes the fill methods.
#'
#' ```{r child = "man/rmd/filled-assumption.Rmd"}
#' ```
#'
#' The result keeps the stages apart. `input` is the matrix as given,
#' `filled` the matrix after filling and `result` the bent matrix, with
#' `missing` marking the filled elements. The distances of the iteration
#' trace and of [summary.bend()] are measured from `filled` over the known
#' elements only, so they say how far the estimates moved.
#'
#' @section Iteration trace:
#'
#' Unless `bend_control(trace = FALSE)`, the result has a `trace` data frame
#' with one row per iteration (iteration 0 is the input, after capping with
#' `bend_control(max_correlation = )`) and the columns
#'
#' * `iteration`: the iteration number.
#' * `min_eigenvalue`: the smallest eigenvalue. It is negative until the
#'   matrix is positive-definite, and shows how far it is from that.
#' * `condition`: the condition number, the largest eigenvalue divided by the
#'   smallest. It is `NA` until the matrix is positive-definite. See
#'   `vignette("condition-number")` for why it matters.
#' * `max_change`: the largest absolute change of any element in that
#'   iteration.
#' * `distance`: the total change from `mat` so far, 0 at the start, as the
#'   Frobenius norm of the difference. Filled elements are left out of this
#'   and the next two columns; see "Missing elements".
#' * `relative_distance`: `distance` as a fraction of the Frobenius norm of
#'   `mat`. It is unit-free, so it can be compared across matrices. A value
#'   of 0.02 means the matrix changed by 2%.
#' * `weighted_distance`: like `distance`, but a change in a reliable element
#'   counts more than the same change in an unreliable one; see "Weighted
#'   distance". Without weights it equals `distance`.
#'
#' [summary.bend()] reports the distances for the final result.
#'
#' With `bend_control(digits = )` the rows describe the rounded matrix, which
#' `bend()` checks and returns. Only `max_change` is that of the matrix at full
#' precision, from which the iterations continue.
#'
#' @section Weighted distance:
#'
#' `weighted_distance` is \eqn{\sqrt{\sum (m_{ij} - a_{ij})^2 / w_{ij}}},
#' where \eqn{m} is the current matrix, \eqn{a} is `mat` and \eqn{w} the
#' multipliers of the weight method. The multipliers are proportional to the
#' sampling variance of each element (\eqn{1 / n} for record counts,
#' \eqn{se^2} for standard errors; see [weights_hadamard()]), so dividing the
#' squared changes by them is inverse-variance weighting. Elements with a
#' multiplier of 0 are fixed and left out.
#'
#' The multipliers are only known up to a constant, for example after
#' `scale = TRUE`, so compare weighted distances within one weighting, not
#' across weightings. With a custom `update()` the multipliers aren't known,
#' and `weighted_distance` is `NA`.
#'
#' @section Conditions:
#'
#' This section is for code that handles the messages and warnings of
#' `bend()`. It signals:
#'
#' * a message of class `bendR_message_type` when it detects a correlation
#'   matrix;
#' * a message of class `bendR_message_filled` when it fills missing
#'   elements;
#' * a message of class `bendR_message_fixed` when elements won't move because
#'   their multiplier or standard error is 0;
#' * a warning of class `bendR_warning_out_of_range` when a correlation
#'   matrix has estimates outside \[-1, 1\];
#' * a warning of class `bendR_warning_not_converged` when it hasn't
#'   converged, and, more specifically, `bendR_warning_stalled` when a step no
#'   longer changes the matrix or `bendR_warning_max_iter` when it reached
#'   `bend_control(max_iter = )`.
#'
#' @family bending functions
#' @seealso [is_pd()] to check a matrix, [summary.bend()] for how much bending
#'   changed it, [bend_sensitivity()] for how much the result depends on
#'   the methods you chose, [fill_missing()] for matrices with missing
#'   elements, `vignette("bendR")` for a worked example, and
#'   [bendR-extending] to write your own bend or weight method.
#'
#' @examples
#' # Unweighted bending
#' bend(V, method_jorjani())
#'
#' # Weighted bending with the number of records behind each element
#' fit <- bend(V, method_jorjani(), weights = weights_hadamard(n = W))
#' fit
#' as.matrix(fit)
#' summary(fit)
#'
#' # Schaeffer's method on a correlation matrix
#' bend(RG, method = method_schaeffer())
#'
#' # The iteration trace
#' fit <- bend(V, method_jorjani(), weights = weights_hadamard(n = W))
#' head(fit$trace)
#'
#' # A matrix with a missing element: choose how to fill it
#' RG_gaps <- RG
#' RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA
#' fit <- bend(RG_gaps, method_jorjani(), fill = fill_mean())
#' fit$filled["MAS", "MY305"]
#' fit$result["MAS", "MY305"]
#'
#' # Plot the input and the result side by side, and the change
#' if (rlang::is_installed("ggplot2")) {
#'   fit <- bend(V, method_jorjani())
#'   plot(fit)
#'   plot(fit, type = "difference")
#' }
#'
#' @export
bend <- function(
  mat,
  method,
  weights = weights_none(),
  fill = fill_none(),
  type = NULL,
  control = bend_control()
) {
  check_partial_matrix(mat)
  if (missing(method)) {
    abort_no_method()
  }
  check_inherits(method, "bendR_method", "a bend method")
  check_inherits(weights, "bendR_weights", "a weight method")
  check_inherits(fill, "bendR_fill", "a fill method")
  check_inherits(control, "bendR_control", "a `bend_control()` object")

  call <- rlang::current_env()
  type <- resolve_type(mat, type, call)
  check_method_type(method, type, call)
  control <- resolve_rounding(control, type, call)

  # bending starts from the filled matrix
  filling <- fill_input(mat, type, fill, call)
  start <- filling$filled %||% mat

  run <- iterate_bend(
    start,
    filling$missing,
    type,
    method,
    weights,
    control,
    call
  )

  converged <- bend_done(run$ev, control, run$method_done)
  if (!converged) {
    warn_not_converged(run, method, weights, control, call)
  }

  structure(
    list(
      result = run$result,
      input = mat,
      missing = filling$missing,
      fixed = run$fixed,
      filled = filling$filled,
      iterations = run$iterations,
      positive_definite = is_pd_values(run$ev, control$tol),
      converged = converged,
      type = type,
      method = method$call,
      weights = weights$call,
      fill = fill$call,
      control = control,
      eigenvalues = list(before = run$ev_before, after = run$ev),
      trace = run$trace
    ),
    class = "bend"
  )
}

#' @export
as.matrix.bend <- function(x, ...) {
  x$result
}

# The stopping rule of bend(), kept in one place. Bending stops when the
# result is done, when a step stalls, or after `control$max_iter` iterations.
# A bend method can ask for more with `done` in the result of its `step()`,
# for example to run to convergence. It can only add a condition, because a
# result that isn't positive-definite is never done.
