#' Higham's nearest correlation matrix
#'
#' Finds the nearest correlation matrix with all eigenvalues at least `eps`,
#' nearest in the Frobenius norm, with the alternating projections of
#' \insertCite{higham2002nearest;textual}{bendR}. Unlike most bend methods, it
#' doesn't stop at the first positive-definite matrix but runs until the matrix
#' no longer changes, because only then is it the nearest one.
#'
#' Use it when the bent matrix should stay as close as possible to the
#' estimates. It changes the matrix less than [method_jorjani()], but needs more
#' iterations. It can't be combined with `weights`. [method_weighted_nearest()]
#' finds the nearest matrix with standard errors.
#'
#' @param eps The floor for the eigenvalues of the result on the correlation
#'   scale, a number between 0 and 1. It must be above `bend_control(tol = )`.
#' @param conv_tol The convergence tolerance, a number between 0 and 1. The
#'   method is done when no correlation changes by more than `conv_tol` in an
#'   iteration. See "Stopping rule".
#'
#' @inherit new_bend_method return
#' @section Covariance matrices:
#'
#' A (co)variance matrix is bent on its correlation scale and keeps its
#' variances exactly, so the units of the traits don't matter. The result is the
#' matrix with the same variances and the nearest correlations. The variances
#' must be positive.
#'
#' The distance in [summary.bend()] is that of the covariances, so a method that
#' changes the variances can have a smaller distance there.
#'
#' @section Stopping rule:
#'
#' The matrix is positive-definite after a few iterations, well before it is the
#' nearest one. [bend()] therefore goes on until no correlation changes by more
#' than `conv_tol`. The smallest eigenvalue is then `eps`.
#'
#' Each factor of 10 in `conv_tol` costs about the same number of iterations.
#' The default `1e-8` is the tolerance of the first example in
#' \insertCite{higham2002nearest;textual}{bendR}. For estimates accurate to only
#' 2 or 3 significant digits the paper uses `1e-4`.
#'
#' Like every bend method, it returns an input that is already positive-definite
#' unchanged, even when its smallest eigenvalue is below `eps`. To floor such an
#' input, also set `bend_control(max_condition = )`, for example to
#' `2 * nrow(mat) / eps`.
#'
#' Capping with `bend_control(max_correlation = )` or rounding with
#' `bend_control(digits = )` changes the matrix between the projections, so the
#' result is then no longer exactly the nearest matrix.
#'
#' @section Algorithm:
#'
#' The result lies in two sets of matrices, those with all eigenvalues at least
#' `eps` and those with a unit diagonal. Each iteration projects the matrix onto
#' the first set, by flooring its eigenvalues, and the result onto the second,
#' by setting its diagonal to 1. These projections alone end at some matrix in
#' both sets. Dykstra's correction makes them end at the nearest one, by undoing
#' the change of the previous floor before each new one. With \eqn{Y_0} the
#' input and \eqn{\Delta S_0 = 0}, iteration \eqn{k} computes
#'
#' \deqn{R_k = Y_{k-1} - \Delta S_{k-1}, \quad X_k = P_S(R_k), \quad
#'   \Delta S_k = X_k - R_k, \quad Y_k = P_U(X_k),}{R_k = Y_(k-1) - dS_(k-1),
#'   X_k = P_S(R_k), dS_k = X_k - R_k, Y_k = P_U(X_k),}
#'
#' where \eqn{P_S} floors the eigenvalues and \eqn{P_U} sets the diagonal to 1.
#' The correction needs every element to move fully, so weights can't be used.
#'
#' In \insertCite{higham2002nearest;textual}{bendR} the eigenvalues are floored
#' at 0, so the result can be singular. The floor `eps` is an extension that
#' makes it positive-definite. As `eps` goes to 0, the result approaches that of
#' Higham. \insertCite{higham2002nearest;textual}{bendR} also tests convergence
#' with the relative change of the matrix in the infinity norm, instead of the
#' largest change of a correlation.
#'
#' @references
#' \insertAllCited{}
#'
#' @family bend methods
#'
#' @examples
#' fit <- bend(RG, method = method_higham())
#' fit$iterations
#'
#' # Higham's method changes the matrix less than Jorjani's
#' summary(fit)$distance
#' summary(bend(RG, method_jorjani()))$distance
#'
#' # A covariance matrix keeps its variances
#' fit <- bend(V, method = method_higham())
#' all.equal(diag(fit$result), diag(V))
#'
#' @export
method_higham <- function(eps = 1e-4, conv_tol = 1e-8) {
  check_fraction(eps)
  check_fraction(conv_tol, allow_one = TRUE)

  new_bend_method(
    init = function(mat, type) higham_init(mat, type),
    step = function(mat, state) higham_step(mat, state, eps, conv_tol),
    weights = "none"
  )
}

# the state: Dykstra's correction, which starts at 0, and for a (co)variance
# matrix the variances, which are kept, and the standard deviations, which
# give the correlation scale
higham_init <- function(mat, type) {
  state <- list(correction = 0 * mat, variances = NULL, sd = NULL)
  if (identical(type, "R")) {
    return(state)
  }

  check_positive_variances(mat)
  variances <- diag(mat)
  state$variances <- variances
  state$sd <- sqrt(variances)
  state
}

# one iteration of the algorithm: undo the correction, floor the eigenvalues,
# keep the new correction, and set the diagonal to 1. The target is the
# matrix with the unit diagonal, scaled back for a (co)variance matrix
higham_step <- function(mat, state, eps, conv_tol) {
  sd <- state$sd
  y <- if (is.null(sd)) mat else mat / outer(sd, sd)

  r <- y - state$correction
  eig <- eigen(r, symmetric = TRUE)
  x <- reconstruct(eig, pmax(eig$values, eps))
  state$correction <- x - r
  diag(x) <- 1

  done <- max(abs(x - y)) <= conv_tol

  if (!is.null(sd)) {
    x <- x * outer(sd, sd)
    diag(x) <- state$variances
  }

  list(target = x, state = state, done = done)
}
