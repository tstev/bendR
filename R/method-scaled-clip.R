#' Scaled clip: a floor relative to the largest eigenvalue
#'
#' Floors the eigenvalues at `eps` times the largest eigenvalue of the input
#' matrix and reconstructs the matrix. The floor follows the scale of the
#' matrix as a whole, and the target of each step has a condition number of at
#' most `1 / eps`.
#'
#' Use it when you want a well-conditioned result, or when the result is
#' rounded to significant digits (see "Rounding the result" in
#' [bend_control()]). [method_jorjani()] is the published method, with a floor
#' in the units of the matrix. If the variances of the traits differ a lot, see
#' "Traits on different scales" first.
#'
#' @param eps The floor as a fraction of the largest eigenvalue of the input,
#'   a number between 0 and 1. The default `1e-3` gives a target with a
#'   condition number of at most 1000.
#'
#' @inherit new_bend_method return
#'
#' @section Traits on different scales:
#'
#' Because the floor is relative, bending `100 * mat` gives 100 times the
#' result of bending `mat`. This holds for the matrix as a whole, but not for
#' the units of a single trait. All traits share one floor, and in a
#' (co)variance matrix the largest eigenvalue is at least as large as the
#' largest variance. One trait with a large variance therefore raises the floor
#' for every trait. If the floor isn't small compared with the variances of the
#' other traits, bending inflates those variances and changes their
#' correlations a lot.
#'
#' For such a matrix, bend the correlation matrix and put the variances back
#' with [cor2cov()]. That keeps the variances, and the units of the traits don't
#' matter. `vignette("covariance-or-correlation")` compares the two routes.
#'
#' @section Condition number:
#'
#' Every eigenvalue of the target is at least `eps` times the largest
#' eigenvalue of the input, so an unweighted bend has a condition number of at
#' most about `1 / eps`. For a correlation matrix, rescaling to a unit diagonal
#' can put it slightly above `1 / eps`.
#'
#' Weighted bending stops at the first positive-definite matrix, before it
#' reaches the target, so its result can have a much larger condition number.
#' To bound it, combine the method with `bend_control(max_condition = )`.
#'
#' ```{r child = "man/rmd/eps-scaled-clip.Rmd"}
#' ```
#'
#' @section Algorithm:
#'
#' The algorithm, for readers who want the details.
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
#' Unlike [method_jorjani()], the floor is the same for both matrix types.
#' There is no factor 2 and no rescaling of the eigenvalues to keep the trace
#' of a correlation matrix. `eps` then means the same for a (co)variance and
#' a correlation matrix.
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
