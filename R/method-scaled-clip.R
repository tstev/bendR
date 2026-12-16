#' Scaled clip: a floor relative to the largest eigenvalue
#'
#' Floors the eigenvalues at `eps` times the largest eigenvalue of the input
#' matrix and reconstructs the matrix. The floor follows the scale of the
#' matrix, so the result doesn't depend on the units of the traits, and the
#' target of each step has a condition number of at most `1 / eps`.
#'
#' Use it when the traits have different units, when you want a
#' well-conditioned result, or when the result is rounded to significant
#' digits (see "Rounding the result" in [bend_control()]). [method_jorjani()]
#' is the published method, with a floor in the units of the matrix.
#'
#' @param eps The floor as a fraction of the largest eigenvalue of the input,
#'   a number between 0 and 1. The default `1e-3` gives a target with a
#'   condition number of at most 1000.
#'
#' @inherit new_bend_method return
#' @section Algorithm:
#'
#' Before the first iteration the floor is computed once, as
#' \eqn{f = \varepsilon \lambda_{\max}}{f = eps * lambda_max}, where
#' \eqn{\lambda_{\max}}{lambda_max} is the largest eigenvalue of the input.
#' Each iteration then decomposes the current matrix, \eqn{M = U D U'},
#' replaces every eigenvalue \eqn{d_i} by \eqn{\max(d_i, f)}, and reconstructs
#' the target from them. For a correlation matrix, the updated matrix is
#' rescaled to a unit diagonal after each iteration.
#'
#' The floor comes from the input and not from the matrix of each iteration,
#' so the whole run has one target and the result follows from the input and
#' `eps` alone. The input needs a positive eigenvalue.
#'
#' Unlike [method_jorjani()], the floor is the same for both matrix types:
#' there is no factor 2 and no rescaling of the eigenvalues to keep the trace
#' of a correlation matrix. `eps` then means the same for a (co)variance and
#' a correlation matrix.
#'
#' @section Units:
#'
#' Because the floor is relative, `bend(100 * mat)` gives 100 times
#' `bend(mat)`: measuring a trait in other units doesn't change how the
#' matrix is bent. With the absolute floor of [method_jorjani()], the same
#' `eps` is 100 times smaller next to the eigenvalues of `100 * mat`.
#'
#' @section Condition number:
#'
#' Every eigenvalue of the target is at least `eps` times the largest
#' eigenvalue of the input, so its condition number is at most about
#' `1 / eps`. An unweighted bend returns that target. For a correlation
#' matrix, rescaling to a unit diagonal changes the eigenvalues a little, so
#' the condition number can be slightly above `1 / eps`.
#'
#' Weighted bending stops at the first positive-definite matrix, before it
#' reaches the target, and its result can have a much larger condition number
#' than `1 / eps`. To bound it, combine the method with
#' `bend_control(max_condition = )` and choose `eps` of about
#' `2 / max_condition`; see "Choosing max_condition" in [bend_control()].
#'
#' @family bend methods
#'
#' @examples
#' fit <- bend(V, method = method_scaled_clip())
#' summary(fit)$condition
#'
#' # A condition number of at most 1000, also with weights
#' bend(
#'   V,
#'   method = method_scaled_clip(eps = 2e-3),
#'   weights = weights_hadamard(n = W),
#'   control = bend_control(max_condition = 1000)
#' )
#'
#' @export
method_scaled_clip <- function(eps = 1e-3) {
  check_positive_scalar(eps)
  if (eps >= 1) {
    cli::cli_abort("{.arg eps} must be less than 1, not {eps}.")
  }

  new_bend_method(
    init = function(mat) scaled_clip_floor(mat, eps),
    step = function(mat, state) {
      eig <- eigen(mat, symmetric = TRUE)
      list(target = reconstruct(eig, pmax(eig$values, state)), state = state)
    }
  )
}

# `eps` times the largest eigenvalue of the input, computed once per run
scaled_clip_floor <- function(mat, eps) {
  lambda_max <- max(eigen(mat, symmetric = TRUE, only.values = TRUE)$values)

  if (lambda_max <= 0) {
    cli::cli_abort(
      c(
        "The scaled clip needs a matrix with a positive eigenvalue.",
        "x" = "The largest eigenvalue of {.arg mat} is {format(lambda_max, digits = 4)}."
      )
    )
  }

  eps * lambda_max
}
