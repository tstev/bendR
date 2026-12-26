#' Convert a correlation matrix to a covariance matrix
#'
#' The inverse of [stats::cov2cor()]. A correlation matrix doesn't contain the
#' variances, so you supply them, usually the diagonal of the original
#' covariance matrix, `diag(V)`. The covariance matrix is
#' \deqn{V = D^{1/2} R D^{1/2},}
#' where \eqn{D} is the diagonal matrix of the variances `var`. To bend a
#' covariance matrix through its correlation matrix, see
#' `vignette("covariance-or-correlation")`.
#'
#' @param mat A numeric correlation matrix.
#' @param var A numeric vector with the variance of each trait, in the same
#'   order as the rows of `mat`.
#'
#' @return A numeric covariance matrix.
#'
#' @family matrix tools
#'
#' @examples
#' R <- stats::cov2cor(V)
#' cor2cov(R, diag(V))
#'
#' @export
cor2cov <- function(mat, var) {
  check_correlation_matrix(mat)
  check_variance(var, n = nrow(mat))

  sd <- sqrt(var)

  outer(sd, sd) * mat
}
