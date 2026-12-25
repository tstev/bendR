#' Summarise a bend result
#'
#' Summarises how much [bend()] changed the matrix, with deviation statistics
#' comparing the result to the input, the location of the largest change, the
#' change in the variances, the distance of the result from the input, and the
#' smallest eigenvalue and condition number before and after bending.
#'
#' @section Deviation statistics:
#'
#' The statistics are computed over the upper triangle of the matrix, with the
#' diagonal for a (co)variance matrix and without it for a correlation matrix,
#' whose unit diagonal doesn't change.
#'
#' * `aad`: the mean absolute deviation, printed as `mean`. It is the average of
#'   \eqn{|b_{ij} - a_{ij}|}, where \eqn{a} is the input and \eqn{b} the
#'   result.
#' * `rmsd`: the root mean squared deviation, printed as `rms`. It is the square
#'   root of the average of \eqn{(b_{ij} - a_{ij})^2}, and weighs large changes
#'   more than `aad`.
#' * `max_change`: the largest absolute change, printed as `largest`, with its
#'   `row` and `col`
#'   (names when the matrix has dimnames, indices otherwise). When several
#'   elements change by the same amount, up to rounding, the first one in
#'   column-major order is reported.
#'
#' For a (co)variance matrix the same statistics are also computed on the
#' correlation scale, comparing `cov2cor()` of the input and of the result over
#' the upper triangle without the diagonal. Changes on this scale are easier to
#' interpret for genetic parameters, as changes in (genetic) correlations, and
#' are comparable across traits measured in different units. They need positive
#' variances, so they are `NULL` if a diagonal element of the input or the
#' result isn't positive.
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
#' @section Changes relative to the standard errors:
#'
#' A change of 0.1 matters when the standard error of an estimate is 0.02, and
#' hardly when it is 0.3. With `se`, the summary divides the absolute change of
#' each element by its standard error, over the same elements as the deviation
#' statistics. It reports how many elements changed by more than 1 and by more
#' than 2 standard errors, the root mean square of the changes in standard
#' errors, and the largest one. Look at all of them, because weighting by the standard errors can lower the largest change
#' and still raise the number of elements that change by more than 2 standard
#' errors, as it does for `RG`.
#'
#' The standard errors must be on the scale of the matrix that was bent. For a
#' (co)variance matrix they are those of the variances and covariances, not of
#' the correlations.
#'
#' Elements with a standard error of 0 are counted on their own, because their
#' change can't be divided by it. A 0 often comes from rounding, so a small
#' change of such an element needn't be a problem.
#'
#' `se` doesn't have to be the weights of the bend. It works in the same way
#' for a bend without weights, or one weighted by numbers of records.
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
#'   unit-free, so it can be compared across matrices. A value of 0.02 means the
#'   matrix changed by 2%. For a correlation matrix the unchanging unit
#'   diagonal adds to the size of the input, so `relative` is smaller than the
#'   relative change of the correlations alone; use `aad` and `rmsd` for those.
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
#' filled elements are left out of the deviation statistics, of the changes
#' relative to the standard errors, and of the distances, where their change
#' counts as 0. A filled value is an
#' assumption, so its change isn't a change of an estimate. The eigenvalues
#' `before` are those of the filled matrix.
#'
#' The filled elements are reported on their own, as correlations, also for a
#' (co)variance matrix. The report gives the value each was filled with, its
#' value after bending, and the bounds that the known correlations of the input
#' put on it (see [correlation_bounds()]). A result outside the bounds isn't an
#' error, because bending also moved the known correlations that the bounds come
#' from. The print method shows the first ten filled elements.
#'
#' @param object A `bend` object, as returned by [bend()].
#' @param se The standard error of each element, to compare the changes with: a
#'   symmetric non-negative matrix the size of the bent matrix. When both have
#'   row and column names they are matched by name, otherwise by position. It
#'   may be `NA` at the filled elements. The diagonal isn't used for a
#'   correlation matrix. `NULL`, the default, leaves the comparison out.
#' @param x A `summary.bend` object.
#' @param digits Number of significant digits to print.
#' @param ... Must be empty for `summary()`, and isn't used by `print()`.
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
#'   * `se`: the statistics of "Changes relative to the standard errors", a
#'     list with `n`, the number of elements with a standard error above 0;
#'     `over_1` and `over_2`, how many of them changed by more than 1 and 2
#'     standard errors; `rmsd`, the root mean square of the changes in standard
#'     errors; `max_change`, the largest change in standard errors,
#'     with its `row` and `col`; `n_zero`, the number of elements with a
#'     standard error of 0; `n_zero_moved`, how many of them changed; and
#'     `max_zero_change`, their largest absolute change. `NULL` without `se`,
#'     and for a 1x1 correlation matrix.
#'   * `distance`: `total`, `relative` and `spectral`, as in "Distance from
#'     the input".
#'   * `filled`: a data frame with one row per filled element and the columns
#'     `row`, `col`, `filled`, `result`, `lower` and `upper`, as in "Filled
#'     elements". `NULL` when the matrix had no missing elements.
#'   * `fixed`: the number of off-diagonal elements that were kept fixed,
#'     counting each pair of traits once; see `fixed` in the result of
#'     [bend()].
#'
#'   `print()` returns `x` invisibly.
#'
#' @family bending functions
#'
#' @examples
#' fit <- bend(V, method_jorjani(), weights = weights_hadamard(n = W))
#' summary(fit)
#'
#' # The statistics as a list
#' summary(fit)$correlation
#'
#' # Are the changes within the estimation error?
#' fit_rg <- bend(RG, method_jorjani(), type = "R")
#' summary(fit_rg, se = RG_SE)
#'
#' @export
summary.bend <- function(object, se = NULL, ...) {
  rlang::check_dots_empty()
  # bending started from the filled matrix; the changes are those of the
  # known elements
  input <- bend_start(object)
  missing <- object$missing
  result <- object$result
  is_cov <- identical(object$type, "V")
  if (!is.null(se)) {
    se <- match_se(se, object)
  }

  correlation <- NULL
  if (is_cov && all(diag(input) > 0) && all(diag(result) > 0)) {
    correlation <- deviation_stats(
      stats::cov2cor(input),
      stats::cov2cor(result),
      diag = FALSE,
      missing = missing
    )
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
      variances = bend_variances(object),
      se = if (!is.null(se)) {
        se_stats(input, result, se, diag = is_cov, missing = missing)
      },
      distance = change_norms(result, input, missing),
      filled = filled_elements_summary(input, result, missing),
      fixed = count_missing(object$fixed)
    ),
    class = "summary.bend"
  )
}

#' @rdname summary.bend
#' @export
print.summary.bend <- function(x, digits = 3, ...) {
  cat_cli({
    cli::cli_text("{.cls {class(x)}} {matrix_label(x$dim, x$type)}")
    cli_status(x)
    cli_fields(c(
      choice_fields(x, NROW(x$filled), x$fixed),
      list("Correlations capped at" = x$max_correlation)
    ))
    cli::cli_verbatim("")
  })
  print_table(rbind(
    "Smallest eigenvalue" = format_number(x$min_eigenvalue, digits),
    "Condition number" = format_condition(x$condition)
  ))

  print_changes(x, digits)
  print_se(x$se, digits)

  distance <- format_number(x$distance, digits)
  relative <- x$distance[["relative"]]
  frobenius <- distance[["total"]]
  # there is no relative distance from a matrix of zeros
  if (!is.na(relative)) {
    share <- format_percent(relative, digits)
    frobenius <- paste0(frobenius, ", ", share, " of the input")
  }
  spectral <- paste0(
    distance[["spectral"]],
    ", the largest for a trait combination"
  )
  cat_cli({
    cli_title("{.strong Distance from the input}")
    cli_fields(list("Frobenius norm" = frobenius, "Spectral norm" = spectral))
  })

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
    \(x) format_correlation(x, digits),
    character(nrow(shown))
  )
  table <- matrix(
    values,
    nrow = nrow(shown),
    dimnames = list(
      sprintf("[%s, %s]", shown$row, shown$col),
      c("filled", "bent", "lower bound", "upper bound")
    )
  )

  cat_cli(cli_title("{.strong Filled correlations}"))
  print_table(table)
  if (nrow(filled) > max) {
    cat_cli(cli_note("{nrow(filled) - max} more in {.code $filled}"))
  }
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
  keep <- known_elements(from, diag, missing)
  if (!any(keep)) {
    return(NULL)
  }

  change <- (to - from)[keep]
  at <- largest_element(to - from, keep)

  list(
    aad = mean(abs(change)),
    rmsd = sqrt(mean(change^2)),
    max_change = abs((to - from)[at]),
    row = element_label(rownames(from), at[1]),
    col = element_label(colnames(from), at[2])
  )
}

# the elements of the upper triangle that weren't filled, with or without the
# diagonal
known_elements <- function(mat, diag, missing = NULL) {
  keep <- upper.tri(mat, diag = diag)
  if (is.null(missing)) keep else keep & !missing
}

# the row and column, as a one-row matrix, of the largest of the changes
# `change` among the elements `keep`
largest_element <- function(change, keep) {
  # positions in column-major order
  index <- which(keep)
  arrayInd(index[first_largest(abs(change[keep]))], dim(change))
}

# the table of the absolute changes. `aad`, `rmsd` and `max_change` are its
# columns `mean`, `rms` and `largest`
print_changes <- function(x, digits) {
  deviation <- function(stats) {
    if (!is.null(stats)) {
      c(
        format_number(c(stats$aad, stats$rmsd, stats$max_change), digits),
        sprintf("[%s, %s]", stats$row, stats$col)
      )
    }
  }
  is_cov <- identical(x$type, "V")

  table <- rbind(
    "Correlations" = deviation(if (is_cov) x$correlation else x$deviation),
    "(Co)variances" = if (is_cov) deviation(x$deviation),
    "Variances, relative" = if (!is.null(x$variances)) {
      size <- abs(x$variances$relative)
      at <- first_largest(size)
      c(
        format_percent(c(mean(size), sqrt(mean(size^2)), size[at]), digits),
        sprintf("[%s]", rownames(x$variances)[at])
      )
    }
  )
  # a 1x1 correlation matrix has nothing that can change
  if (is.null(table)) {
    return(invisible())
  }

  colnames(table) <- c("mean", "rms", "largest", "at")
  cat_cli(cli_title("{.strong Absolute changes}"))
  print_table(table)
}

# check the standard errors `se` of a bend result, and put them in the order of
# its matrix. They may be NA where they aren't used: at the filled elements, and
# on the diagonal of a correlation matrix
match_se <- function(se, object, call = rlang::caller_env()) {
  check_symmetric_matrix(se, allow_na = TRUE, call = call)
  check_numeric(se, allow_na = TRUE, call = call)
  if (any(se < 0, na.rm = TRUE)) {
    cli::cli_abort("{.arg se} can't contain negative values.", call = call)
  }

  mat <- object$input
  if (!identical(dim(se), dim(mat))) {
    cli::cli_abort(
      c(
        "{.arg se} must have the same dimensions as the bent matrix.",
        "i" = "The bent matrix is a {nrow(mat)}x{ncol(mat)} matrix.",
        "x" = "{.arg se} is a {nrow(se)}x{ncol(se)} matrix."
      ),
      call = call
    )
  }
  se <- match_names(
    se,
    mat,
    call,
    what = "{.arg se}",
    target = "the bent matrix"
  )

  used <- known_elements(mat, identical(object$type, "V"), object$missing)
  n_na <- sum(is.na(se) & used)
  if (n_na > 0L) {
    cli::cli_abort(
      c(
        "{.arg se} can't contain NA values, except at the filled elements.",
        "x" = "It is NA at {n_na} element{?s} that {?wasn't/weren't} filled."
      ),
      call = call
    )
  }

  se
}

# the changes from `from` to `to` in standard errors, over the same elements as
# deviation_stats(). Elements with a standard error of 0 are counted apart
se_stats <- function(from, to, se, diag, missing = NULL) {
  keep <- known_elements(from, diag, missing)
  if (!any(keep)) {
    return(NULL)
  }

  change <- abs(to - from)
  zero <- keep & se == 0
  positive <- keep & se > 0
  over <- function(limit) {
    sum(more_than(change[positive] / se[positive], limit))
  }
  # rounding error is no change either, relative to the size of the traits
  size <- sqrt(abs(diag(from)))
  moved <- zero & change > 64 * .Machine$double.eps * outer(size, size)

  at <- if (any(positive)) largest_element(change / se, positive)
  list(
    n = sum(positive),
    over_1 = over(1),
    over_2 = over(2),
    rmsd = if (any(positive)) {
      sqrt(mean((change[positive] / se[positive])^2))
    } else {
      NA_real_
    },
    max_change = if (is.null(at)) NA_real_ else (change / se)[at],
    row = if (is.null(at)) NA else element_label(rownames(from), at[1]),
    col = if (is.null(at)) NA else element_label(colnames(from), at[2]),
    n_zero = sum(zero),
    n_zero_moved = sum(moved),
    max_zero_change = if (any(zero)) max(change[zero]) else NA_real_
  )
}

# with rounded input, a change of exactly 2 standard errors is common, and
# rounding error must not count it as more
more_than <- function(ratio, limit) {
  ratio > limit * (1 + 1e-8)
}

print_se <- function(stats, digits) {
  if (is.null(stats)) {
    return(invisible())
  }

  count <- \(n, of) cli::format_inline("{n} of {of} element{?s}")
  any_se <- stats$n > 0L
  cat_cli({
    cli_title("{.strong Changes relative to the standard errors}")
    cli_fields(list(
      "More than 1 SE" = if (any_se) count(stats$over_1, stats$n),
      "More than 2 SE" = if (any_se) count(stats$over_2, stats$n),
      "Root mean square" = if (any_se) {
        paste(format_number(stats$rmsd, digits), "SE")
      },
      "Largest" = if (any_se) {
        largest <- format_number(stats$max_change, digits)
        sprintf("%s SE  [%s, %s]", largest, stats$row, stats$col)
      },
      "SE of 0" = if (stats$n_zero > 0L) {
        paste0(
          count(stats$n_zero_moved, stats$n_zero),
          " moved",
          if (stats$n_zero_moved > 0L) {
            paste(", by at most", format_number(stats$max_zero_change, digits))
          }
        )
      }
    ))
  })
}

# the first of the largest values, treating values equal up to rounding as
# ties, so the reported location doesn't depend on the platform
first_largest <- function(size) {
  which(size >= max(size) * (1 - sqrt(.Machine$double.eps)))[1]
}

# the matrix that bending started from: the input, or the filled matrix when
# elements were missing
bend_start <- function(x) {
  if (is.null(x$filled)) x$input else x$filled
}

# the changes in the variances of a `bend` result. NULL for a correlation
# matrix, and when a variance of the input isn't positive, as it then has no
# relative change
bend_variances <- function(x) {
  input <- bend_start(x)
  if (!identical(x$type, "V") || !all(diag(input) > 0)) {
    return(NULL)
  }

  variance_changes(input, x$result)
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
