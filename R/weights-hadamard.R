#' Hadamard weighting
#'
#' Lets less reliable elements of the matrix change more than reliable ones
#' when bending, as described by \insertCite{jorjani2003;textual}{bendR}.
#' Supply exactly one of `multipliers`, `n` or `se`.
#'
#' For all three, when the matrix and `mat` both have row and column names,
#' [bend()] matches them by name, otherwise by position. For a correlation
#' matrix the diagonal is never changed, so the diagonal of `n` or `se` isn't
#' used.
#'
#' @section How the multipliers work:
#'
#' Each iteration computes \eqn{M - (M - T) \odot W}, where \eqn{M} is the
#' current matrix, \eqn{T} the target proposed by the bend method, \eqn{W}
#' the matrix of multipliers and \eqn{\odot} the element-wise (Hadamard)
#' product. A multiplier is the fraction of the way an element moves towards
#' the target: 0 keeps it unchanged and 1 moves it fully to the target.
#'
#' The multipliers are proportional to the sampling variance of each element,
#' so a less reliable element has a larger multiplier and moves more. They
#' are not reliabilities, which would be larger for more reliable elements.
#' From `n` the multipliers are \eqn{1 / n}; from `se` they are the sampling
#' variances, \eqn{se^2}.
#'
#' With `scale = TRUE` (the default) the multipliers are divided by their
#' largest value, so the least reliable element moves fully to the target.
#' Only the ratios between multipliers carry information about reliability,
#' and scaling speeds up convergence. With `scale = FALSE` the multipliers are
#' used as they are, e.g. 0.5 everywhere to move halfway. They must then be at
#' most 1.
#'
#' @section Outlying weights:
#'
#' Because the multipliers are scaled by their largest value, one outlying
#' value can freeze all other elements. In the package data `RG_SE`, the
#' median standard error of the genetic correlations is 0.07. If one of them
#' were 24.1, a meaningless value for a correlation, a typical element would
#' get a multiplier of \eqn{0.07^2 / 24.1^2 \approx 8 \times 10^{-6}} and
#' barely move. Bending doesn't converge even in 300,000 iterations, so with
#' the default `max_iter` [bend()] stops and warns that an outlying weight may
#' dominate the scaling.
#'
#' Look at the weights before bending, decide what an outlying value means,
#' e.g. an estimate from very little data or a missing value coded as a
#' large number, and handle it explicitly, e.g. by capping it at a plausible
#' maximum. Report that choice, because it changes the bent matrix, not only
#' the number of iterations.
#'
#' @section Standard errors of 0:
#'
#' A standard error of 0 gives a multiplier of 0, so the element doesn't move
#' at all. That is right for an element that is known exactly, but standard
#' errors of 0 usually come from rounding. Bending must still make the matrix
#' positive-definite, so the elements that can't move push all the change
#' onto the others. In the package data `RP_SE`, rounded to two decimals, 30
#' of the 91 standard errors are 0.00. Weighted with them, one correlation of
#' `RP` changes by 0.13, against 0.03 without weights, and bending needs 1,249
#' iterations instead of 104 when they are floored at 0.005.
#'
#' When standard errors of 0 come from rounding, floor them at half the
#' rounding unit, e.g. `pmax(se, 0.005)` for two decimals, because a value
#' printed as 0.00 lies between 0 and 0.005. Report that choice too.
#' `print()` and [summary()][summary.bend()] of the result say how many
#' elements stayed fixed.
#'
#' @section Filled elements:
#'
#' When the matrix has missing elements that [bend()] fills (see
#' [fill_missing()]), a filled value is an assumption and not an estimate,
#' and there is usually no number of records or standard error for it. The
#' filled elements therefore get the multiplier `fill_multiplier`, whatever
#' `multipliers`, `n` or `se` has at those elements, which may be `NA` there
#' and only there. They are left out of the scaling by the largest
#' multiplier.
#'
#' With the default, `fill_multiplier = 1`, a filled element moves fully to
#' the target, like the least reliable estimate. Use a lower value for a fill
#' you trust more, e.g. a published estimate given with [fill_value()]; 0
#' keeps it as it was filled.
#'
#' @param multipliers How far each element moves towards the target: a
#'   symmetric non-negative matrix the size of the matrix being bent. 0 keeps
#'   an element and 1 moves it fully. With `scale = FALSE` the values must be
#'   at most 1.
#' @param n The number of records (or another measure of reliability) behind
#'   each element, as in \insertCite{jorjani2003;textual}{bendR}: a symmetric
#'   matrix the size of the matrix being bent, positive except on the diagonal
#'   for a correlation matrix.
#' @param se The standard error of each element: a symmetric non-negative
#'   matrix the size of the matrix being bent.
#' @param scale If `TRUE`, divide the multipliers by their largest value.
#' @param fill_multiplier The multiplier of the elements that were missing in the
#'   matrix and have been filled: a number between 0 and 1. See "Filled
#'   elements".
#'
#' @inherit new_weight_method return
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso `vignette("bendR")` shows weighted bending on an example matrix,
#'   and `vignette("weighting")` how to check and prepare the standard errors.
#'
#' @family weight methods
#'
#' @examples
#' bend(V, weights = weights_hadamard(n = W))
#'
#' # The same bending: 1 / W scaled to a maximum of 1
#' bend(V, weights = weights_hadamard(multipliers = 1 / W))
#'
#' # Look at standard errors before bending. Here one is made outlying, as a
#' # missing value coded as a number would be
#' se <- RG_SE
#' se["MAS", "MY305"] <- se["MY305", "MAS"] <- 24.1
#' quantile(se[upper.tri(se)], c(0.5, 0.99, 1))
#' which(se > 1 & upper.tri(se), arr.ind = TRUE)
#'
#' # Cap it at a plausible maximum, just above the largest of the others
#' bend(RG, weights = weights_hadamard(se = pmin(se, 0.3)))
#'
#' # Standard errors of 0 from rounding to two decimals: floor them at 0.005
#' bend(RP, weights = weights_hadamard(se = pmax(RP_SE, 0.005)))
#'
#' # A missing correlation has no standard error: it is filled, and moves
#' # fully to the target
#' RG_gaps <- RG
#' RG_SE_gaps <- RG_SE
#' RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA
#' RG_SE_gaps["MAS", "MY305"] <- RG_SE_gaps["MY305", "MAS"] <- NA
#' weights <- weights_hadamard(se = RG_SE_gaps)
#' bend(RG_gaps, weights = weights, fill = fill_mean())
#'
#' @export
weights_hadamard <- function(
  multipliers = NULL,
  n = NULL,
  se = NULL,
  scale = TRUE,
  fill_multiplier = 1
) {
  arg <- rlang::check_exclusive(multipliers, n, se)
  rlang::check_bool(scale)
  rlang::check_number_decimal(fill_multiplier, min = 0, max = 1)

  x <- switch(arg, multipliers = multipliers, n = n, se = se)

  # `NA` is accepted at the filled elements, which are only known in `init()`
  check_symmetric_matrix(x, allow_na = TRUE, arg = arg)
  check_numeric(x, allow_na = TRUE, arg = arg)

  if (any(x < 0, na.rm = TRUE)) {
    cli::cli_abort("{.arg {arg}} can't contain negative values.")
  }

  values <- switch(arg, multipliers = x, n = 1 / x, se = x^2)

  new_weight_method(
    init = function(mat, type, missing = NULL) {
      if (!identical(dim(mat), dim(values))) {
        cli::cli_abort(
          c(
            "{.arg mat} must have the same dimensions as {.arg {arg}}.",
            "i" = "{.arg {arg}} is a {nrow(values)}x{ncol(values)} matrix.",
            "x" = "{.arg mat} is a {nrow(mat)}x{ncol(mat)} matrix."
          )
        )
      }

      filled <- filled_elements(missing, mat, values)
      known <- !filled

      n_na <- sum(is.na(x) & known & upper.tri(x, diag = TRUE))
      if (n_na > 0L) {
        cli::cli_abort(
          c(
            "{.arg {arg}} can't contain NA values, except at the missing elements of {.arg mat}.",
            "x" = "It is NA at {n_na} element{?s} that {?isn't/aren't} missing in {.arg mat}."
          )
        )
      }

      off_diagonal <- row(x) != col(x)
      if (identical(arg, "n") && any(x[known & off_diagonal] <= 0)) {
        cli::cli_abort("{.arg n} must be positive off the diagonal.")
      }

      if (identical(arg, "n") && identical(type, "V") && any(diag(x) <= 0)) {
        cli::cli_abort(
          "The diagonal of {.arg n} must be positive for a (co)variance matrix."
        )
      }

      # names are kept, so that `bend()` can match them to those of `mat`
      m <- values
      # the filled elements get their own multiplier, after the scaling
      m[filled] <- 0

      # the unit diagonal of a correlation matrix is known exactly. `bend()`
      # also sets it to 0; doing it here leaves it out of the scaling and
      # replaces 1 / 0 for a zero diagonal in `n`.
      if (identical(type, "R")) {
        diag(m) <- 0
      }

      if (scale) {
        if (max(m) == 0) {
          cli::cli_abort(
            c(
              "Can't scale multipliers that are all zero.",
              "i" = "Use {.code scale = FALSE} to keep the matrix unchanged."
            )
          )
        }
        m <- m / max(m)
      }

      m[filled] <- fill_multiplier
      m
    }
  )
}

# the filled elements of `mat` in the order of the rows and columns of the
# weights `values`, which `bend()` matches to `mat` by name when both have
# names. Without `missing`, as when `init()` is called directly, none.
filled_elements <- function(missing, mat, values) {
  if (is.null(missing)) {
    return(matrix(FALSE, nrow(values), ncol(values)))
  }

  from <- rownames(mat)
  to <- rownames(values)
  if (
    !is.null(from) &&
      !is.null(to) &&
      !identical(from, to) &&
      setequal(from, to) &&
      !anyDuplicated(to)
  ) {
    dimnames(missing) <- list(from, from)
    missing <- missing[to, to]
  }
  unname(missing)
}
