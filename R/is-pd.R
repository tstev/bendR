#' Check whether a matrix is positive-definite
#'
#' A matrix is positive-definite (**PD**) when all its eigenvalues are positive.
#'
#' `is_pd()` checks this directly, with a tolerance. The smallest eigenvalue
#' must be above `tol`. This is the rule [bend()] uses, so a matrix that
#' `is_pd()` accepts is one that `bend()` treats as done.
#'
#' `is_pd2()` is the less strict check, and cheaper for large matrices. It asks
#' whether a [Cholesky][base::chol] decomposition exists, which is true for any
#' PD matrix. It has no tolerance, so it accepts a matrix whose smallest
#' eigenvalue is positive but tiny (say `1e-9`), which `is_pd()` rejects with
#' the default `tol`. Such a matrix is PD on paper but nearly singular, and
#' can cause trouble when inverted.
#'
#' @param mat A numeric \eqn{n \times n} [base::matrix()].
#' @param tol The threshold that the smallest eigenvalue must exceed for the
#'   matrix to count as positive-definite. The default is about `1.5e-8`.
#'
#' @return A logical value indicating whether the matrix is positive-definite.
#'
#' @family matrix tools
#'
#' @examples
#' is_pd(V)
#' is_pd(V, 1) # unrealistic tolerance
#' is_pd2(V)
#'
#' @seealso
#' [base::eigen()] and [base::chol()]
#'
#' Wikipedia entry on
#' [definitions](https://en.wikipedia.org/wiki/Definite_matrix#Definitions_for_real_matrices)
#' for real matrices.
#'
#' @export
is_pd <- function(mat, tol = sqrt(.Machine$double.eps)) {
  check_symmetric_matrix(mat)
  check_numeric(mat)
  check_positive_number(tol)

  eig <- eigen(mat, symmetric = TRUE, only.values = TRUE)

  is_pd_values(eig$values, tol)
}

# the rule of `is_pd()`, also used by `bend()`, which already has the
# eigenvalues: all of them above `tol`
is_pd_values <- function(values, tol) {
  all(values > tol)
}

#' @rdname is_pd
#' @export
is_pd2 <- function(mat) {
  check_symmetric_matrix(mat)
  check_numeric(mat)

  !inherits(tryCatch(chol(mat), error = \(e) e), "error")
}
