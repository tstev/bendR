#' Schaeffer's bending method
#'
#' Replaces negative eigenvalues by small positive values and reconstructs
#' the matrix, as described by \insertCite{schaeffer2014;textual}{bendR}.
#'
#' Use it for unweighted bending. With weights it rarely converges; see
#' "Weighted bending".
#'
#' @inherit new_bend_method return
#'
#' @section Small negative eigenvalues:
#'
#' The method changes the matrix as little as possible, so a small negative
#' eigenvalue becomes a very small positive one. With \eqn{p = 1}, `-1e-4`
#' becomes about `1e-8`. That is below the default `bend_control(tol = )` of
#' about `1.5e-8`, so [bend()] reports `converged = FALSE` and warns. Lower
#' `tol` if eigenvalues that small are acceptable, or use [method_jorjani()],
#' whose floor `eps` you choose.
#'
#' @section Condition number:
#'
#' ```{r child = "man/rmd/eps-schaeffer.Rmd"}
#' ```
#'
#' @section Weighted bending:
#'
#' Combined with a weight method such as [weights_hadamard()], this method
#' rarely converges. Use [method_jorjani()] or [method_scaled_clip()] instead;
#' `vignette("bendR")` shows an example.
#'
#' With weights, each step moves the matrix only part of the way to the
#' target, and this method replaces a negative eigenvalue by a value that
#' shrinks with the square of that eigenvalue. The smaller the negative eigenvalue gets, the
#' less a step moves it. It approaches 0 from below but never crosses it, so
#' the iteration stalls and [bend()] warns. In a simulation of 2000 realistic
#' matrices, 0.75% of weighted runs converged, against 100% for weighted
#' [method_jorjani()]. The mbend package reports convergence because it sets
#' the remaining negative eigenvalues to a small positive value, but its
#' results then have a median condition number of about \eqn{10^8}.
#'
#' @section Algorithm:
#'
#' The published algorithm, for readers who want the details.
#'
#' Negative eigenvalues are replaced by small positive values chosen so that
#' the reconstructed matrix remains close to the original. Specifically,
#' let \eqn{s} be twice the sum of the negative eigenvalues,
#' \eqn{t = 100 s^2 + 1}, and \eqn{p} the smallest positive eigenvalue. Each
#' negative eigenvalue \eqn{n} is replaced by
#'
#' \deqn{n^* = p (s - n)^2 / t.}
#'
#' The matrix needs at least one positive eigenvalue. For a correlation
#' matrix, the updated matrix is rescaled to a unit diagonal after each
#' iteration, as in [method_jorjani()].
#'
#' @references
#' \insertAllCited{}
#'
#' @family bend methods
#'
#' @examples
#' bend(V, method = method_schaeffer())
#'
#' @export
method_schaeffer <- function() {
  new_bend_method(
    step = \(mat) schaeffer_target(mat)
  )
}

schaeffer_target <- function(mat) {
  eig <- eigen(mat, symmetric = TRUE)

  negative <- eig$values < 0

  if (!any(negative)) {
    return(mat)
  }

  positive <- eig$values > 0
  if (!any(positive)) {
    cli::cli_abort(
      c(
        "Schaeffer's method needs a matrix with a positive eigenvalue.",
        "x" = "The largest eigenvalue of {.arg mat} is {format(max(eig$values), digits = 4)}."
      )
    )
  }

  # constants as described in Schaeffer (2014)
  s <- sum(eig$values[negative]) * 2
  t <- (s^2 * 100) + 1
  p <- min(eig$values[positive])

  values <- ifelse(
    negative,
    p * (s - eig$values) * (s - eig$values) / t,
    eig$values
  )

  reconstruct(eig, values)
}
