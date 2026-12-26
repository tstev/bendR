#' Bend a matrix to positive-definiteness
#'
#' Turns a symmetric (co)variance or correlation matrix that isn't
#' positive-definite into one that is, changing it as little as possible.
#' Give `weights`, such as [weights_hadamard()], to let less reliable elements
#' change more. Use [summary.bend()] or [plot()][autoplot.bend()] to see how
#' much the matrix changed.
#'
#' [bend()] repeats a bend method until the matrix is positive-definite, or
#' until it reaches the maximum number of iterations. [bend_control()] sets that
#' number, and can also limit the condition number, the correlations and the
#' number of digits of the result. If `bend()` stops before the result has
#' converged, a warning says why and what you can try.
#'
#' Bending a (co)variance matrix can change the variances as well as the
#' correlations. `vignette("covariance-or-correlation")` shows how to keep them.
#'
#' @section Missing elements:
#'
#' With a fill method, `bend()` fills the missing elements once, before the
#' first iteration, and then bends them like any other element.
#' [fill_missing()] describes the fill methods and shows the filled matrix
#' without bending it.
#'
#' ```{r child = "man/rmd/filled-assumption.Rmd"}
#' ```
#'
#' @param mat A symmetric numeric (co)variance or correlation matrix.
#'   Off-diagonal elements can be `NA` if you choose a fill method.
#' @param method A bend method, such as [method_jorjani()] or
#'   [method_higham()]. There is no default, because the methods suit different
#'   matrices. `vignette("bendR")` compares them.
#' @param weights A weight method, which decides how far each element can move.
#'   The default, [weights_none()], treats all elements alike.
#'   [weights_hadamard()] uses standard errors or numbers of records.
#' @param fill A fill method, which gives each missing element a value before
#'   bending, such as [fill_trio()] or [fill_mean()]. The default,
#'   [fill_none()], stops when `mat` has missing elements.
#' @param type `"V"` for a (co)variance matrix or `"R"` for a correlation
#'   matrix, which keeps its unit diagonal. `NULL`, the default, guesses the
#'   type from the diagonal: a matrix with a unit diagonal is a correlation
#'   matrix, and a message says so. Off-diagonal estimates outside \[-1, 1\]
#'   don't change the guess. Give `type` to skip the detection.
#' @param control Iteration settings, created by [bend_control()].
#' @param ... Must be empty.
#'
#' @return An object of class `bend`, a list. These elements are used most:
#'   * `result`: the bent matrix, also available with `as.matrix()`.
#'   * `converged`: whether the result is positive-definite and meets the other
#'     limits you set.
#'   * `iterations`: the number of iterations.
#'   * `trace`: a data frame with the progress in each iteration.
#'
#'   [bend-result] describes all of them.
#'
#' @family bending functions
#' @seealso [bend_sensitivity()] for how much the result depends on the methods
#'   you chose, [is_pd()] to check a matrix, `vignette("bendR")` for a worked
#'   example, [bendR-extending] to write a method of your own, and
#'   [bendR-conditions] to handle the messages and warnings in code.
#'
#' @examples
#' # Unweighted bending
#' bend(V, method_jorjani(), type = "V")
#'
#' # Weighted bending with the number of records behind each element
#' fit <- bend(
#'   V,
#'   method_jorjani(),
#'   weights = weights_hadamard(n = W),
#'   type = "V"
#' )
#' fit
#' as.matrix(fit)
#' summary(fit)
#'
#' # Schaeffer's method on a correlation matrix
#' bend(RG, method = method_schaeffer(), type = "R")
#'
#' # The iteration trace
#' head(fit$trace)
#'
#' # A matrix with a missing element: choose how to fill it
#' RG_gaps <- RG
#' RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA
#' fit <- bend(RG_gaps, method_jorjani(), fill = fill_mean(), type = "R")
#' fit$filled["MAS", "MY305"]
#' fit$result["MAS", "MY305"]
#'
#' # Plot the input and the result side by side, and the change
#' if (rlang::is_installed("ggplot2")) {
#'   fit <- bend(V, method_jorjani(), type = "V")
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
  control = bend_control(),
  ...
) {
  rlang::check_dots_empty()
  check_partial_matrix(mat)
  if (missing(method)) {
    abort_no_method()
  }
  check_inherits(method, "bendR_method", "a bend method")
  check_inherits(weights, "bendR_weights", "a weight method")
  check_inherits(fill, "bendR_fill", "a fill method")
  check_inherits(control, "bendR_control", "a `bend_control()` object")

  call <- rlang::current_env()
  type <- resolve_type(
    mat,
    type,
    call,
    hint = "Bending brings {cli::qty(n)}{?it/them} into range."
  )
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
