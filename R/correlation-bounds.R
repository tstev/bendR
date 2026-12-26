#' Bounds on missing correlations
#'
#' The known correlations limit what a missing one can be, because a
#' correlation matrix must be positive semi-definite. `correlation_bounds()`
#' returns the interval that each missing correlation must lie in according
#' to its *trios*, the pairs of known correlations it shares a trait with.
#' A narrow interval means that the known elements nearly determine the
#' missing one, so how you fill it hardly matters. [fill_trio()] fills with
#' the midpoint of the interval.
#'
#' @section Trios:
#'
#' For traits A, B and C with known correlations \eqn{r_{AB}} and
#' \eqn{r_{BC}}, the 3x3 correlation matrix of the three traits is only
#' positive semi-definite if
#'
#' \deqn{r_{AB} r_{BC} - \sqrt{(1 - r_{AB}^2)(1 - r_{BC}^2)} \le r_{AC} \le
#'   r_{AB} r_{BC} + \sqrt{(1 - r_{AB}^2)(1 - r_{BC}^2)}.}{r_AB r_BC -
#'   sqrt((1 - r_AB^2)(1 - r_BC^2)) <= r_AC <= r_AB r_BC +
#'   sqrt((1 - r_AB^2)(1 - r_BC^2)).}
#'
#' With \eqn{r_{AB} = r_{BC} = 0.8}, \eqn{r_{AC}} lies between 0.28 and 1. If
#' A and B are strongly correlated, and B and C too, then A and C must be
#' correlated as well. The midpoint, \eqn{r_{AB} r_{BC}}, is the value for
#' which A and C are uncorrelated given B. See
#' \insertCite{ahn2020;textual}{bendR} for these bounds in meta-analysis,
#' where missing correlations are common.
#'
#' Every trait B whose correlations with both A and C are known gives such an
#' interval. The bounds returned are those of their intersection, the largest
#' lower bound and the smallest upper bound. Only known correlations are
#' used, never the bounds of other missing ones. Without any such trait, the
#' bounds are -1 and 1.
#'
#' A known estimate outside \[-1, 1\] counts as -1 or 1 here, so the bounds
#' always lie within \[-1, 1\].
#'
#' The bounds are necessary but not sufficient. A value inside them makes
#' every trio positive semi-definite, not necessarily the whole matrix.
#'
#' @section Intervals that don't overlap:
#'
#' Correlations estimated in separate analyses can contradict each other, so
#' that the intervals of two trios don't overlap. For example, one trio says the
#' missing correlation is at least 0.8, and another that it is at most 0.7. No
#' value satisfies all trios then, and the matrix can't be made
#' positive-definite by filling alone. Bending resolves that.
#'
#' For such an element, `lower` and `upper` are the two ends of the gap
#' between the intervals, so `lower` is greater than `upper`; in the example,
#' 0.8 and 0.7. Use `lower > upper` to find these elements.
#'
#' @param mat A symmetric correlation matrix, with `NA` at the missing
#'   elements. For a (co)variance matrix, use `stats::cov2cor(mat)`.
#'
#' @return A list with two matrices the size of `mat`, `lower` and `upper`,
#'   with the bounds of each missing correlation. At the known elements both
#'   equal `mat`.
#'
#' @references
#' \insertAllCited{}
#'
#' @family matrix tools
#' @seealso [fill_trio()] to fill with the midpoint of the bounds, and
#'   [fill_missing()] for other ways to fill.
#'
#' @examples
#' # Two correlations of 0.8 with a third trait
#' mat <- matrix(c(1, 0.8, NA, 0.8, 1, 0.8, NA, 0.8, 1), nrow = 3)
#' bounds <- correlation_bounds(mat)
#' c(bounds$lower[1, 3], bounds$upper[1, 3])
#'
#' # With more traits the bounds are tighter
#' RG_gaps <- RG
#' RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA
#' bounds <- correlation_bounds(RG_gaps)
#' c(bounds$lower["MAS", "MY305"], bounds$upper["MAS", "MY305"])
#'
#' @export
correlation_bounds <- function(mat) {
  check_partial_matrix(mat)
  check_correlation_matrix(mat, allow_out_of_range = TRUE, allow_na = TRUE)
  warn_out_of_range(mat, rlang::current_env())

  trio_bounds(mat)
}

# the trio bounds of the missing elements of the correlation matrix `mat`
trio_bounds <- function(mat) {
  lower <- mat
  upper <- mat

  pairs <- which(is.na(mat) & upper.tri(mat), arr.ind = TRUE)
  for (k in seq_len(nrow(pairs))) {
    a <- pairs[k, 1]
    c <- pairs[k, 2]

    # traits with a known correlation with both
    shared <- !is.na(mat[a, ]) & !is.na(mat[c, ])
    shared[c(a, c)] <- FALSE
    # an estimate outside [-1, 1] counts as a perfect correlation, which
    # leaves no room: the interval is a point
    r_ab <- pmin(pmax(mat[a, shared], -1), 1)
    r_bc <- pmin(pmax(mat[c, shared], -1), 1)

    width <- sqrt((1 - r_ab^2) * (1 - r_bc^2))
    low <- max(-1, r_ab * r_bc - width)
    high <- min(1, r_ab * r_bc + width)

    lower[a, c] <- lower[c, a] <- low
    upper[a, c] <- upper[c, a] <- high
  }

  list(lower = lower, upper = upper)
}
