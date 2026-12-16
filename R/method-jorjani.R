#' Jorjani's bending method
#'
#' Floors the eigenvalues at `eps` (`2 * eps` for correlation matrices) and
#' reconstructs the matrix, as described by
#' \insertCite{jorjani2003;textual}{bendR}. For correlation matrices the
#' eigenvalues are rescaled to keep the trace.
#'
#' Combine with [weights_hadamard()] for Jorjani's weighted bending.
#'
#' @param eps The smallest eigenvalue allowed in the target, in the units of the
#'   matrix. The default is `1e-4`. A larger value gives a better-conditioned
#'   result but changes the matrix more; see [bend_control()] for how to
#'   choose it.
#'
#' @inherit new_bend_method return
#' @section Algorithm:
#'
#' \insertCite{jorjani2003;textual}{bendR} describe two closely related
#' procedures, one for (co)variance matrices and one for correlation
#' matrices. Both are iterative and based on eigen-decomposition. Let
#' \eqn{V_n = U_n D_n U_n'} be the eigen-decomposition at iteration \eqn{n},
#' and let \eqn{W} be a matrix of multipliers (see [weights_hadamard()]) the
#' same size as the input.
#'
#' For **(co)variance matrices** (`type = "V"`):
#' \enumerate{
#'   \item Replace \eqn{D_n} with \eqn{\Delta_n}, where
#'     \eqn{\delta_{i,i} = \max(d_{i,i}, \varepsilon)}.
#'   \item Update:
#'     \deqn{V_{n+1} = V_n - [V_n - U_n \Delta_n U_n'] \odot W,}
#'     where \eqn{\odot} is the Hadamard (element-wise) product.
#' }
#'
#' For **correlation matrices** (`type = "R"`), steps 1 and 2 are replaced
#' to preserve the unit diagonal and fixed trace of a correlation matrix:
#' \enumerate{
#'   \item Replace \eqn{D_n} with \eqn{D^*_n}, where
#'     \eqn{d^*_{i,i} = \max(d_{i,i}, 2\varepsilon)}.
#'   \item Rescale eigenvalues to preserve the trace:
#'     \deqn{\delta_{i,i} = d^*_{i,i} \, \mathrm{tr}(D) / \mathrm{tr}(D^*).}
#'   \item Update:
#'     \deqn{R^*_{n+1} = R_n - [R_n - U_n \Delta_n U_n'] \odot W.}
#'   \item Rescale the diagonal to restore unit variances:
#'     \deqn{r_{i,j} = r^*_{i,j} / \sqrt{r^*_{i,i} \, r^*_{j,j}}.}
#' }
#'
#' The floor of \eqn{2\varepsilon}{2 * epsilon} for correlation matrices is as
#' published.
#'
#' In bendR, `method_jorjani()` performs the eigenvalue steps, and [bend()]
#' rescales the diagonal. The weighted update is
#' done by [weights_hadamard()] (or skipped with [weights_none()], i.e.
#' \eqn{W = J}), and [bend()] repeats the steps until the matrix is
#' positive-definite.
#'
#' @section Floor and condition number:
#'
#' The floor `eps`, \eqn{\varepsilon}{epsilon} in the algorithm, is absolute, in
#' the units of the matrix, as in \insertCite{jorjani2003;textual}{bendR}: the
#' same `eps` floors the eigenvalues of `100 * mat` relatively less than those
#' of `mat`. The target of each step has a condition number of roughly
#' \eqn{\lambda_{\max} / \varepsilon}{lambda_max / eps}
#' (\eqn{\lambda_{\max} / (2 \varepsilon)}{lambda_max / (2 * eps)} for
#' correlation matrices), where \eqn{\lambda_{\max}}{lambda_max} is the
#' largest eigenvalue. To bound the condition number of the result, use
#' `bend_control(max_condition = )`; "Choosing max_condition" in
#' [bend_control()] explains how to choose `eps` for it. [method_scaled_clip()]
#' has a floor relative to the largest eigenvalue instead, which doesn't
#' depend on the units of the matrix.
#'
#' A result whose smallest eigenvalue is about `eps` may not be
#' positive-definite any more when its elements are rounded, e.g. to write
#' them to a file: with the default `eps`, rounding to 3 decimals is often
#' enough to undo the bend. "Rounding the result" in [bend_control()] explains
#' how to choose `eps` and `bend_control(digits = )` together.
#'
#' @references
#' \insertAllCited{}
#'
#' @family bend methods
#'
#' @examples
#' bend(V, method = method_jorjani(eps = 1e-3))
#'
#' @export
method_jorjani <- function(eps = 1e-4) {
  check_positive_scalar(eps)

  # step 4 of the published algorithm for correlation matrices, rescaling to
  # a unit diagonal, is done by bend() for every bend method
  new_bend_method(
    step = function(mat, type) jorjani_target(mat, eps, type)
  )
}

jorjani_target <- function(mat, eps, type) {
  eig <- eigen(mat, symmetric = TRUE)

  c <- if (identical(type, "R")) 2 else 1
  values <- pmax(eig$values, c * eps)

  # trace rescaling to keep the properties of a correlation matrix
  if (identical(type, "R")) {
    values <- values * (sum(eig$values) / sum(values))
  }

  reconstruct(eig, values)
}
