#' Higham's nearest correlation matrix
#'
#' Finds the nearest correlation matrix with all eigenvalues at least `eps`,
#' nearest in the Frobenius norm, with the alternating projections of
#' \insertCite{higham2002nearest;textual}{bendR}, extended with the floor
#' `eps`. Unlike the other bend
#' methods, it doesn't stop at the first positive-definite matrix but runs
#' until the matrix no longer changes, because only then is it the nearest
#' one.
#'
#' Use it when the bent matrix should stay as close as possible to the
#' estimates. It changes the matrix less than [method_jorjani()], but needs
#' more iterations. It can't be weighted, so use it with the default
#' `weights = weights_none()`.
#'
#' @param eps The floor for the eigenvalues of the result on the
#'   correlation scale, a number between 0 and 1. It must be above
#'   `bend_control(tol = )`, or the result isn't positive-definite by the rule
#'   of [bend()].
#' @param conv_tol The convergence tolerance. Bending stops when no element
#'   of the matrix, on the correlation scale, changes by more than `conv_tol`
#'   in an iteration. A positive number of at most 1. A looser tolerance
#'   suits estimates with few accurate digits; see "Stopping rule".
#'
#' @inherit new_bend_method return
#' @section Algorithm:
#'
#' The result lies in two sets of matrices, those with all eigenvalues at
#' least `eps` and those with a unit diagonal. Each iteration projects the
#' current matrix onto the first set, by flooring its eigenvalues at `eps`,
#' and the result onto the second, by setting its diagonal to 1.
#' Alternating projections alone end at some matrix in both sets, not the
#' nearest one. Dykstra's correction makes them end at the nearest. Before
#' each floor, it undoes the change made by the previous floor. With
#' \eqn{Y_0} the input and \eqn{\Delta S_0 = 0}, iteration \eqn{k} computes
#'
#' \deqn{R_k = Y_{k-1} - \Delta S_{k-1}, \quad X_k = P_S(R_k), \quad
#'   \Delta S_k = X_k - R_k, \quad Y_k = P_U(X_k),}{R_k = Y_(k-1) - dS_(k-1),
#'   X_k = P_S(R_k), dS_k = X_k - R_k, Y_k = P_U(X_k),}
#'
#' where \eqn{P_S} floors the eigenvalues and \eqn{P_U} sets the diagonal to 1.
#' One iteration of [bend()] is one iteration of the algorithm. The correction
#' \eqn{\Delta S}{dS} can't be recomputed from the matrix, because setting the
#' diagonal to 1 mixes it away, so it is the state of the method; see
#' [new_bend_method()].
#'
#' In \insertCite{higham2002nearest;textual}{bendR} the first set is the
#' positive semidefinite matrices, with eigenvalues of at least 0, so the
#' result is the nearest correlation matrix that is positive semidefinite.
#' It can be singular. The floor `eps` is an extension that makes the result
#' positive-definite. The matrices with all eigenvalues at least `eps` are
#' still a closed convex set, so the iterations still converge to the
#' nearest matrix in both sets. As `eps` goes to 0, the result approaches
#' that of Higham.
#'
#' Setting the diagonal to 1 is a projection, unlike rescaling to a unit
#' diagonal. With rescaling instead the iterations would converge to a matrix
#' as far from the input as that of [method_jorjani()]. [bend()] rescales a
#' correlation matrix after every update, but the targets of this method
#' already have a unit diagonal, which the rescaling leaves as it is.
#'
#' @section Stopping rule:
#'
#' Each iteration returns a matrix with a unit diagonal, which becomes
#' positive-definite after a few iterations, well before it is the nearest
#' matrix. The method therefore tells [bend()] that it is done only when no
#' element changes by more than `conv_tol` in an iteration. [bend()] stops
#' when the method is done and the result is positive-definite and meets
#' `bend_control(max_condition = )`. At convergence the smallest eigenvalue
#' is `eps`, so the result is well-conditioned for a large enough `eps`.
#'
#' \insertCite{higham2002nearest;textual}{bendR} tests convergence with the
#' relative change of the iterates in the infinity norm, the largest row sum
#' of the absolute values. `conv_tol` is the absolute change of the largest
#' element instead, which for a correlation matrix differs from the relative
#' change in the infinity norm by at most a factor of the number of traits.
#' The default `1e-8` is the tolerance of the first example in the paper.
#' For estimates accurate to only 2 or 3 significant digits the paper uses
#' `1e-4`, since a tighter tolerance only adds iterations that the data
#' can't support.
#' Convergence is linear, so each factor of 10 in `conv_tol` costs about the
#' same number of iterations.
#'
#' Like every bend method, it returns an input that is already
#' positive-definite unchanged, even when its smallest eigenvalue is below
#' `eps`. To floor such an input at `eps`, also set
#' `bend_control(max_condition = )`, for example to `2 * nrow(mat) / eps`.
#' [bend()] then runs the method until the condition number meets it.
#'
#' Capping with `bend_control(max_correlation = )` or rounding with
#' `bend_control(digits = )` changes the matrix between the projections, so
#' the result is then no longer exactly the nearest matrix.
#'
#' @section Covariance matrices:
#'
#' A (co)variance matrix is bent on its correlation scale, and its variances
#' are kept exactly. The result is the nearest matrix with the same
#' variances, measured as the Frobenius distance of the correlations, and its
#' correlation matrix has all eigenvalues at least `eps`. Measuring a trait in
#' other units doesn't change how the matrix is bent, so `bend(100 * mat)`
#' gives 100 times `bend(mat)`. The variances must be positive.
#'
#' Other bend methods change the variances too, and the distance in
#' [summary.bend()] is that of the covariances, so another method can give a
#' (co)variance matrix with a smaller distance there.
#'
#' @section Weights:
#'
#' The algorithm needs each iteration to move the matrix fully to the
#' projection, because Dykstra's correction assumes it. [bend()] therefore
#' stops with an error when the method is combined with weights that move
#' some elements only part of the way, such as [weights_hadamard()]. A
#' weighted version of the algorithm \insertCite{higham2002nearest}{bendR}
#' changes the projections themselves and is a different method.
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
  check_positive_scalar(eps)
  if (eps >= 1) {
    cli::cli_abort("{.arg eps} must be less than 1, not {eps}.")
  }
  check_positive_scalar(conv_tol)
  if (conv_tol > 1) {
    cli::cli_abort("{.arg conv_tol} must be at most 1, not {conv_tol}.")
  }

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

  variances <- diag(mat)
  if (!all(variances > 0)) {
    cli::cli_abort(
      c(
        "Higham's method needs positive variances.",
        "x" = "The diagonal of {.arg mat} isn't positive.",
        "i" = "It bends a (co)variance matrix on its correlation scale."
      )
    )
  }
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
