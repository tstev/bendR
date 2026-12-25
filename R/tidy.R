#' @importFrom generics tidy
#' @export
generics::tidy

#' The data behind a bend result
#'
#' `tidy()` gives the result of [bend()] or [bend_sensitivity()] as a data
#' frame with one row per pair of traits, per trait or per eigenvalue, for
#' filtering, tables and your own plots.
#'
#' @section Columns for pairs of traits:
#'
#' Each pair of traits has one row, in the order of the matrix, without the
#' diagonal.
#'
#' * `row`, `col`: the two traits, as factors with their levels in the order of
#'   the matrix. Without row and column names they are the row and column
#'   numbers.
#' * `input`: the value before bending, `NA` for a missing element.
#' * `result`: the value after bending.
#' * `change`: `result` minus `input`.
#' * `filled`: the value that a missing element was filled with, `NA` for all
#'   other elements.
#'
#' A correlation needs positive variances. For a (co)variance matrix with a
#' variance that isn't positive, the correlations of that trait are `NA`.
#'
#' @param x A `bend` result from [bend()], or the result of
#'   [bend_sensitivity()].
#' @param type What each row describes:
#'   * `"correlations"` (the default): a pair of traits, with its correlation.
#'     A (co)variance matrix is converted to correlations, as in the plots.
#'   * `"covariances"`: a pair of traits, with its covariance as it is in the
#'     (co)variance matrix.
#'   * `"variances"`: a trait of a (co)variance matrix.
#'   * `"eigen"`: an eigenvalue.
#' @param ... Must be empty.
#'
#' @return A data frame. For a `bend` result its columns depend on `type`:
#'   * `"correlations"` and `"covariances"`: `row`, `col`, `input`, `result`,
#'     `change` and `filled`, as in "Columns for pairs of traits".
#'   * `"variances"`: `trait`, the variances `before` and `after` bending, and
#'     their `relative` change, which is `NA` when the variance before bending
#'     isn't positive.
#'   * `"eigen"`: `rank`, 1 for the largest eigenvalue, and the eigenvalues
#'     `before` and `after` bending.
#'
#'   For the result of `bend_sensitivity()` it has one row per pair of traits
#'   for each bend, with `bend`, the number of the bend; `method`, `weights`,
#'   `fill` and `control`, the labels of its choices; and the correlations
#'   `row`, `col`, `input`, `result` and `change`.
#'
#' The iterations of a bend are already a data frame, `trace` in the result of
#' [bend()].
#'
#' @family bending functions
#' @seealso [tidy_matrix()] for a matrix.
#'
#' @examples
#' fit <- bend(RG, type = "R")
#'
#' # The correlations that changed most
#' changes <- tidy(fit)
#' head(changes[order(-abs(changes$change)), ])
#'
#' # The variances of a covariance matrix
#' tidy(bend(V), type = "variances")
#'
#' # The bent correlation of two traits in every bend
#' sens <- bend_sensitivity(
#'   RG,
#'   weights = list(none = weights_none(), se = weights_hadamard(se = RG_SE)),
#'   type = "R"
#' )
#' subset(tidy(sens), row == "FSTC" & col == "CI")
#'
#' @export
tidy.bend <- function(
  x,
  type = c("correlations", "covariances", "variances", "eigen"),
  ...
) {
  rlang::check_dots_empty()
  type <- rlang::arg_match(type)

  if (type %in% c("covariances", "variances") && !identical(x$type, "V")) {
    cli::cli_abort(
      c(
        "A correlation matrix has no {type}.",
        "i" = "Use {.code type = \"correlations\"} for the changes."
      )
    )
  }

  switch(
    type,
    correlations = tidy_changes(
      as_correlations(x$input, x$type),
      as_correlations(x$result, x$type),
      x$missing,
      if (!is.null(x$filled)) as_correlations(x$filled, x$type)
    ),
    covariances = tidy_changes(x$input, x$result, x$missing, x$filled),
    variances = tidy_variances(x$input, x$result),
    eigen = data.frame(
      rank = seq_along(x$eigenvalues$before),
      before = x$eigenvalues$before,
      after = x$eigenvalues$after
    )
  )
}

#' @rdname tidy.bend
#' @export
tidy.bend_sensitivity <- function(x, ...) {
  rlang::check_dots_empty()

  input <- as_correlations(x$input, x$type)
  pairs <- lapply(x$results, function(result) {
    # the fill differs between the bends, and is in `x$fills`
    changes <- tidy_changes(input, as_correlations(result, x$type))
    changes[names(changes) != "filled"]
  })
  bend <- rep(seq_along(pairs), vapply(pairs, nrow, integer(1)))

  choices <- x$bends[bend, c("method", "weights", "fill", "control")]
  out <- cbind(bend = bend, choices, do.call(rbind, pairs))
  rownames(out) <- NULL
  out
}

#' A symmetric matrix as a data frame
#'
#' Gives one row per pair of traits, for filtering, tables and your own plots.
#' Every pair occurs once, because the two triangles of a symmetric matrix are
#' the same.
#'
#' @param x A symmetric numeric matrix. It may contain `NA`.
#' @param diag If `TRUE`, the default, include the diagonal.
#'
#' @return A data frame with the columns `row`, `col` and `value`, in the order
#'   of the matrix. `row` and `col` are factors with their levels in that order
#'   too, so that a plot keeps it. Without row and column names they are the
#'   row and column numbers.
#'
#' @family matrix tools
#' @seealso [`tidy()`][tidy.bend()] for the result of [bend()], with the values
#'   before and after bending.
#'
#' @examples
#' tidy_matrix(V)
#'
#' # The strongest genetic correlations
#' rg <- tidy_matrix(RG, diag = FALSE)
#' head(rg[order(-abs(rg$value)), ])
#'
#' @export
tidy_matrix <- function(x, diag = TRUE) {
  check_symmetric_matrix(x, allow_na = TRUE)
  check_numeric(x, allow_na = TRUE)
  rlang::check_bool(diag)

  matrix_pairs(x, diag)
}

# tidy_matrix() without the checks: rounding error can make the difference of two
# symmetric matrices look asymmetric
matrix_pairs <- function(mat, diag) {
  where <- trait_pairs(mat, diag)
  data.frame(
    pair_labels(mat, where),
    value = unname(mat[where])
  )
}

# one row per pair of traits, from `input` to `result`; `filled` is the filled
# matrix, and `missing` marks its filled elements
tidy_changes <- function(input, result, missing = NULL, filled = NULL) {
  where <- trait_pairs(input, diag = FALSE)
  fill_values <- rep(NA_real_, nrow(where))
  if (!is.null(missing)) {
    at <- missing[where]
    fill_values[at] <- filled[where][at]
  }
  data.frame(
    pair_labels(input, where),
    input = unname(input[where]),
    result = unname(result[where]),
    change = unname((result - input)[where]),
    filled = fill_values
  )
}

tidy_variances <- function(input, result) {
  changes <- variance_changes(input, result)
  changes$relative[changes$before <= 0] <- NA_real_
  labels <- matrix_labels(input)
  out <- cbind(trait = factor(labels, levels = labels), changes)
  rownames(out) <- NULL
  out
}

# the positions of the upper triangle, row by row
trait_pairs <- function(mat, diag) {
  where <- which(lower.tri(mat, diag = diag), arr.ind = TRUE)
  unname(where[, 2:1, drop = FALSE])
}

pair_labels <- function(mat, where) {
  labels <- matrix_labels(mat)
  data.frame(
    row = factor(labels[where[, 1]], levels = labels),
    col = factor(labels[where[, 2]], levels = labels)
  )
}

# a matrix as correlations; those of a trait without a positive variance don't
# exist, and are NA
as_correlations <- function(mat, type) {
  if (identical(type, "R")) {
    return(mat)
  }
  variances <- diag(mat)
  variances[variances <= 0] <- NA_real_
  mat / sqrt(outer(variances, variances))
}
