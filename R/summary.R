#' Summarise a bend result
#'
#' Summarises how much [bend()] changed the matrix: deviation statistics
#' comparing the result to the input, the location of the largest change, the
#' change in the variances, the distance of the result from the input, and the
#' smallest eigenvalue and condition number before and after bending.
#'
#' @section Deviation statistics:
#'
#' The statistics are computed over the upper triangle of the matrix: with the
#' diagonal for a (co)variance matrix, without it for a correlation matrix,
#' whose unit diagonal doesn't change.
#'
#' * `aad`: the mean absolute deviation, the average of
#'   \eqn{|b_{ij} - a_{ij}|}, where \eqn{a} is the input and \eqn{b} the
#'   result.
#' * `rmsd`: the root mean squared deviation, the square root of the average
#'   of \eqn{(b_{ij} - a_{ij})^2}. It weighs large changes more than `aad`.
#' * `max_change`: the largest absolute change, with its `row` and `col`
#'   (names when the matrix has dimnames, indices otherwise). When several
#'   elements change by the same amount, up to rounding, the first one in
#'   column-major order is reported.
#'
#' For a (co)variance matrix the same statistics are also computed on the
#' correlation scale, comparing `cov2cor()` of the input and of the result
#' over the upper triangle without the diagonal. Changes on this scale are
#' easier to interpret for genetic parameters, as changes in (genetic)
#' correlations, and are comparable across traits measured in different
#' units. They need positive variances: if a diagonal element of the input or
#' the result isn't positive, they are `NULL`.
#'
#' @section Changes in variances:
#'
#' For a (co)variance matrix, how much the variance of each trait changed,
#' relative to the input. Traits can be measured in different units, so
#' absolute changes can't be compared between them, but relative changes can.
#' The print method shows the mean absolute relative change and the largest
#' one, with the trait it belongs to. `variances` holds the variances before
#' and after bending and the relative change of every trait.
#'
#' A correlation matrix has no variances to report, because they are all 1.
#' Nor is there a relative change when a variance of the input isn't positive.
#' `variances` is `NULL` in both cases.
#'
#' `vignette("covariance-or-correlation")` uses it to compare bending a
#' covariance matrix with bending its correlation matrix.
#'
#' @section Distance from the input:
#'
#' The deviation statistics compare element with element. These measure the
#' distance of the result from the input as one quantity, by what the change
#' does to the variance of a combination `x` of the traits, such as a selection
#' index. With \eqn{\Delta} the result minus the input, that variance changes
#' by
#'
#' \deqn{x'\Delta x = \sum_i \Delta_{ii} x_i^2 +
#'   2 \sum_{i<j} \Delta_{ij} x_i x_j.}{x' D x = sum_i D[i,i] x[i]^2 +
#'   2 sum_(i<j) D[i,j] x[i] x[j].}
#'
#' A covariance enters twice, as in \eqn{Var(a + b) = Var(a) + Var(b) +
#' 2 Cov(a, b)}{Var(a + b) = Var(a) + Var(b) + 2 Cov(a, b)}, and the distances
#' weigh it the same way.
#'
#' * `total`: the size of the change over all elements, the Frobenius norm
#'   \eqn{\|\Delta\|_F = \sqrt{\sum \Delta_{ij}^2}}{sqrt(sum(D^2))}. It is the
#'   same quantity as the `distance` column of the iteration trace of
#'   [bend()].
#' * `relative`: `total` as a fraction of the same measure of the input. It is
#'   unit-free, so it can be compared across matrices: 0.02 means the matrix
#'   changed by 2%. For a correlation matrix the unit diagonal is part of the
#'   matrix and of its norm. It can't change, but it adds to the size of the
#'   input, so `relative` is smaller than the relative change of the
#'   correlations alone. For the typical change in the correlations, use `aad`
#'   and `rmsd`.
#' * `spectral`: the largest change in variance that a combination of traits of
#'   unit length can experience, the spectral norm \eqn{\|\Delta\|_2}{||D||_2},
#'   the largest absolute eigenvalue of \eqn{\Delta}{D}. It is never larger
#'   than `total`, and the closer it is to `total`, the more the change is
#'   concentrated in a single direction. For any combination `x`, the variance
#'   changes by at most `spectral` times \eqn{\|x\|^2}{sum(x^2)}. For
#'   unweighted [method_jorjani()] on a (co)variance matrix it is about the
#'   size of the most negative eigenvalue of the input.
#'
#' @section Filled elements:
#'
#' When [bend()] filled missing elements of the matrix, "the input" in all of
#' the above is the filled matrix, `filled` in the result of [bend()], and the
#' filled elements are left out: of the deviation statistics, and of the
#' distances, where their change counts as 0. A filled value is an
#' assumption, so its change isn't a change of an estimate. The eigenvalues
#' `before` are those of the filled matrix.
#'
#' The filled elements are reported on their own, as correlations, also for a
#' (co)variance matrix: the value each was filled with, its value after
#' bending, and the bounds that the known correlations of the input put on
#' it (see [correlation_bounds()]). A result outside the bounds isn't an
#' error: bending also moved the known correlations that the bounds come
#' from. The print method shows the first ten filled elements.
#'
#' @param object A `bend` object, as returned by [bend()].
#' @param x A `summary.bend` object.
#' @param digits Number of significant digits to print.
#' @param ... Not used.
#'
#' @return `summary()` returns an object of class `summary.bend`: a list with
#'   * `method`, `weights`, `fill`, `type`, `iterations`,
#'     `positive_definite`, `converged`: as in the [bend()] result.
#'   * `max_correlation`: from [bend_control()], `NULL` for no limit.
#'   * `dim`: the dimensions of the matrix.
#'   * `min_eigenvalue`, `condition`: the smallest eigenvalue and the condition
#'     number, each with the values `before` and `after` bending. `condition`
#'     is `NA` for a matrix that isn't positive-definite.
#'   * `variances`: a data frame with the variances `before` and `after`
#'     bending and their `relative` change, one row per trait. `NULL` for a
#'     correlation matrix, or when a variance of the input isn't positive.
#'   * `deviation`, `correlation`: the statistics of "Deviation statistics" as
#'     a list with `aad`, `rmsd`, `max_change`, `row` and `col`. `deviation` is
#'     `NULL` for a 1x1 correlation matrix; `correlation` is `NULL` unless
#'     the matrix is a (co)variance matrix with a positive diagonal.
#'   * `distance`: `total`, `relative` and `spectral`, as in "Distance from
#'     the input".
#'   * `filled`: a data frame with one row per filled element and the columns
#'     `row`, `col`, `filled`, `result`, `lower` and `upper`, as in "Filled
#'     elements". `NULL` when the matrix had no missing elements.
#'   * `fixed`: the number of off-diagonal elements that the weights kept
#'     fixed with a multiplier of 0, counting each pair of traits once; see
#'     `fixed` in the result of [bend()].
#'
#'   `print()` returns `x` invisibly.
#'
#' @family bending functions
#'
#' @examples
#' fit <- bend(V, weights = weights_hadamard(n = W))
#' summary(fit)
#'
#' # The statistics as a list
#' summary(fit)$correlation
#'
#' @export
summary.bend <- function(object, ...) {
  # bending started from the filled matrix; the changes are those of the
  # known elements
  input <- if (is.null(object$filled)) object$input else object$filled
  missing <- object$missing
  result <- object$result
  is_cov <- identical(object$type, "V")

  correlation <- NULL
  if (is_cov && all(diag(input) > 0) && all(diag(result) > 0)) {
    correlation <- deviation_stats(
      stats::cov2cor(input),
      stats::cov2cor(result),
      diag = FALSE,
      missing = missing
    )
  }

  variances <- NULL
  if (is_cov && all(diag(input) > 0)) {
    variances <- variance_changes(input, result)
  }

  ev_before <- object$eigenvalues$before
  ev_after <- object$eigenvalues$after

  structure(
    list(
      method = object$method,
      weights = object$weights,
      fill = object$fill,
      type = object$type,
      dim = dim(result),
      iterations = object$iterations,
      positive_definite = object$positive_definite,
      converged = object$converged,
      max_correlation = object$control$max_correlation,
      min_eigenvalue = c(before = min(ev_before), after = min(ev_after)),
      condition = c(
        before = condition_number(ev_before),
        after = condition_number(ev_after)
      ),
      deviation = deviation_stats(
        input,
        result,
        diag = is_cov,
        missing = missing
      ),
      correlation = correlation,
      variances = variances,
      distance = change_norms(result, input, missing),
      filled = filled_elements_summary(input, result, missing),
      fixed = count_missing(object$fixed)
    ),
    class = "summary.bend"
  )
}

#' @rdname summary.bend
#' @export
print.summary.bend <- function(x, digits = 4, ...) {
  cat(
    bend_header("summary.bend", x$dim, x$type, x$method, x$weights),
    bend_status(x$converged, x$positive_definite, x$iterations),
    sep = "\n"
  )
  print_max_correlation(x$max_correlation)
  print_filled_count(NROW(x$filled), x$fill)
  print_fixed_count(x$fixed)
  cat("\n")

  fmt <- function(values) {
    vapply(values, format_condition, character(1), digits = digits)
  }
  eigen_table <- rbind(
    "smallest eigenvalue" = fmt(x$min_eigenvalue),
    "condition number" = fmt(x$condition)
  )
  print(noquote(eigen_table), right = TRUE)

  diagonal <- if (identical(x$type, "V")) "with" else "without"
  print_deviation(
    x$deviation,
    sprintf("Changes (upper triangle %s the diagonal):", diagonal),
    digits
  )
  print_deviation(
    x$correlation,
    "Changes in correlations (upper triangle without the diagonal):",
    digits
  )

  print_variances(x$variances, digits)

  distance <- vapply(x$distance, format, character(1), digits = digits)
  names(distance) <- c(
    "total (Frobenius norm)",
    "relative to the input",
    "largest for a trait combination (spectral norm)"
  )
  cat("\nDistance from the input:\n")
  cat(
    sprintf(
      "  %-*s  %s\n",
      max(nchar(names(distance))),
      names(distance),
      distance
    ),
    sep = ""
  )

  print_filled(x$filled, digits)

  invisible(x)
}

# the filled elements as correlations: the fill, the value after bending and
# the trio bounds from the known correlations; NULL when nothing was filled
filled_elements_summary <- function(filled, result, missing) {
  if (is.null(missing)) {
    return(NULL)
  }

  # filling needs positive variances, so `filled` has them
  filled <- stats::cov2cor(filled)
  if (all(diag(result) > 0)) {
    result <- stats::cov2cor(result)
  } else {
    result[] <- NA_real_
  }
  bounds <- trio_bounds(replace(filled, missing, NA))
  where <- unname(which(missing & upper.tri(missing), arr.ind = TRUE))

  data.frame(
    row = element_label(rownames(filled), where[, 1]),
    col = element_label(colnames(filled), where[, 2]),
    filled = filled[where],
    result = result[where],
    lower = bounds$lower[where],
    upper = bounds$upper[where]
  )
}

print_filled <- function(filled, digits, max = 10L) {
  if (is.null(filled)) {
    return(invisible())
  }

  shown <- utils::head(filled, max)
  values <- vapply(
    shown[c("filled", "result", "lower", "upper")],
    \(x) format(x, digits = digits),
    character(nrow(shown))
  )
  values <- matrix(
    values,
    nrow = nrow(shown),
    dimnames = list(
      sprintf("  [%s, %s]", shown$row, shown$col),
      c("filled", "result", "lower", "upper")
    )
  )

  cat("\nFilled elements (correlations, with their bounds):\n")
  print(noquote(values), right = TRUE)
  if (nrow(filled) > max) {
    cat(sprintf("  ... and %d more in `$filled`\n", nrow(filled) - max))
  }
  invisible()
}

# the Frobenius norm, relative Frobenius norm and spectral norm of the change
# from `mat`, with the change of the `missing` elements set to 0
change_norms <- function(x, mat, missing = NULL) {
  delta <- x - mat
  # filled elements have no estimate to change from
  if (!is.null(missing)) {
    delta[missing] <- 0
    mat[missing] <- 0
  }
  frobenius <- sqrt(sum(delta^2))
  size <- sqrt(sum(mat^2))
  ev <- eigen(delta, symmetric = TRUE, only.values = TRUE)$values
  spectral <- max(abs(ev))

  c(
    total = frobenius,
    relative = if (size > 0) frobenius / size else NA_real_,
    spectral = spectral
  )
}

# deviation statistics between `from` and `to` over the upper triangle, with
# or without the diagonal, and without the `missing` elements
deviation_stats <- function(from, to, diag, missing = NULL) {
  keep <- upper.tri(from, diag = diag)
  if (!is.null(missing)) {
    keep <- keep & !missing
  }
  if (!any(keep)) {
    return(NULL)
  }

  change <- (to - from)[keep]
  # positions in the same (column-major) order as `change`
  where <- unname(which(keep, arr.ind = TRUE))
  # the first of the largest changes, treating values equal up to rounding as
  # ties, so the reported location doesn't depend on the platform
  largest <- first_largest(abs(change))

  list(
    aad = mean(abs(change)),
    rmsd = sqrt(mean(change^2)),
    max_change = abs(change[largest]),
    row = element_label(rownames(from), where[largest, 1]),
    col = element_label(colnames(from), where[largest, 2])
  )
}

print_deviation <- function(stats, title, digits) {
  if (is.null(stats)) {
    return(invisible())
  }

  values <- c(
    "mean absolute deviation (aad)" = format(stats$aad, digits = digits),
    "root mean squared deviation (rmsd)" = format(stats$rmsd, digits = digits),
    "largest absolute change" = sprintf(
      "%s at [%s, %s]",
      format(stats$max_change, digits = digits),
      stats$row,
      stats$col
    )
  )

  cat("\n", title, "\n", sep = "")
  cat(
    sprintf("  %-*s  %s\n", max(nchar(names(values))), names(values), values),
    sep = ""
  )
  invisible()
}

# the first of the largest values, treating values equal up to rounding as
# ties, so the reported location doesn't depend on the platform
first_largest <- function(size) {
  which(size >= max(size) * (1 - sqrt(.Machine$double.eps)))[1]
}

# the variances of `from` and `to` and their relative change, one row per
# trait; the names are those of the matrix, if they are unique
variance_changes <- function(from, to) {
  before <- unname(diag(from))
  after <- unname(diag(to))
  names <- rownames(from)

  data.frame(
    before = before,
    after = after,
    relative = (after - before) / before,
    row.names = if (!anyDuplicated(names)) names
  )
}

print_variances <- function(variances, digits) {
  if (is.null(variances)) {
    return(invisible())
  }

  size <- abs(variances$relative)
  largest <- first_largest(size)
  percent <- function(x) sprintf("%s%%", format(100 * x, digits = digits))

  values <- c(
    "mean absolute change" = percent(mean(size)),
    "largest change" = sprintf(
      "%s at [%s]",
      percent(size[largest]),
      rownames(variances)[largest]
    )
  )

  cat("\nChanges in variances (relative to the input):\n")
  cat(
    sprintf("  %-*s  %s\n", max(nchar(names(values))), names(values), values),
    sep = ""
  )
  invisible()
}
