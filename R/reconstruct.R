#' Reconstruct a matrix from eigenvalues
#'
#' Rebuilds a symmetric matrix from the eigenvectors of an eigen-decomposition
#' and a new set of eigenvalues, \eqn{U \mathrm{diag}(values) U'}. A building
#' block for bend methods; see [new_bend_method()]. The result is positive
#' definite only if all `values` are positive.
#'
#' @param eig An eigen-decomposition, as returned by [eigen()].
#' @param values New eigenvalues: a numeric vector of finite values, one per
#'   eigenvector in `eig`.
#'
#' @return A numeric matrix, symmetric up to rounding error; [bend()]
#'   symmetrises it.
#'
#' @family extending bendR
#'
#' @examples
#' eig <- eigen(V, symmetric = TRUE)
#' reconstruct(eig, pmax(eig$values, 1e-4))
#'
#' @export
reconstruct <- function(eig, values) {
  check_inherits(eig, "eigen", "the result of `eigen()`")
  check_numeric(values)

  n <- ncol(eig$vectors)
  if (length(values) != n) {
    cli::cli_abort(
      c(
        "{.arg values} must have one value per eigenvector.",
        "i" = "{.arg eig} has {n} eigenvector{?s}.",
        "x" = "{.arg values} has length {length(values)}."
      )
    )
  }

  eig$vectors %*% diag(values, nrow = n) %*% t(eig$vectors)
}
