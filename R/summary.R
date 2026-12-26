#' Summarise a bend result
#'
#' Summarises how much [bend()] changed the matrix. It gives the average and
#' largest change of the elements, the change in the variances, the distance
#' between the result and the input, and the smallest eigenvalue and condition
#' number before and after bending. With `se`, it also compares the changes with
#' the standard errors.
#'
#' @section Deviation statistics:
#'
#' The changes are taken over the upper triangle, because the two triangles are
#' the same. The diagonal is included for a (co)variance matrix only.
#'
#' * `aad`, printed as `mean`: the average absolute change.
#' * `rmsd`, printed as `rms`: the root mean square of the changes, which weighs
#'   large changes more.
#' * `max_change`, printed as `largest`: the largest absolute change, with its
#'   `row` and `col`. If several elements change by the same amount, it is the
#'   first one.
#'
#' For a (co)variance matrix the statistics are also computed for the implied
#' correlations, which can be compared between traits with different units. That
#' needs positive variances.
#'
#' @section Changes in variances:
#'
#' For a (co)variance matrix, `variances` has the change in the variance of each
#' trait, relative to the input. The printed summary shows the average and the
#' largest one, without their signs. `vignette("covariance-or-correlation")`
#' uses them to compare bending a covariance matrix with bending its correlation
#' matrix.
#'
#' @section Changes relative to the standard errors:
#'
#' A change of 0.1 matters when the standard error of an estimate is 0.02, and
#' hardly when it is 0.3. With `se`, the change of each element is divided by
#' its standard error. The summary has the number of elements that changed by
#' more than 1 and more than 2 standard errors, the root mean square of the
#' changes in standard errors, and the largest one. Look at all of them, because
#' weighting can lower the largest change and still raise the number of elements
#' that change by more than 2 standard errors, as it does for `RG`.
#'
#' For a (co)variance matrix, give the standard errors of the variances and
#' covariances. They can be `NA` at the filled elements, and on the diagonal for
#' a correlation matrix. If `se` and the matrix both have row and column names,
#' they are matched by name, otherwise by position.
#'
#' Elements with a standard error of 0 are counted on their own, because their
#' change can't be divided by it.
#'
#' `se` doesn't have to be what weighted the bend. It works in the same way for
#' a bend without weights.
#'
#' @section Distance from the input:
#'
#' These measure the change of the matrix as a whole. \eqn{\Delta}{D} is the
#' result minus the input.
#'
#' * `total`: the Frobenius norm of the change, \eqn{\sqrt{\sum
#'   \Delta_{ij}^2}}{sqrt(sum(D^2))}, over both triangles. It is the last
#'   `distance` in the iteration trace; see [bend-result].
#' * `relative`: `total` as a fraction of the Frobenius norm of the input. A
#'   value of 0.02 means that the matrix changed by 2%. For a correlation matrix
#'   the unit diagonal is part of the input, so `relative` is smaller than the
#'   relative change of the correlations alone.
#' * `spectral`: the spectral norm of the change, its largest absolute
#'   eigenvalue. It limits how much bending changes the variance of a
#'   combination of traits, such as a selection index. For a combination with
#'   coefficients \eqn{x}, that variance changes by at most `spectral` times
#'   \eqn{\sum x_i^2}{sum(x^2)}. It is never larger than `total`, and the closer
#'   the two are, the more the change is concentrated in one direction.
#'
#' @section Filled elements:
#'
#' If [bend()] filled missing elements, the result is compared with the filled
#' matrix. A filled value isn't an estimate, so the filled elements are left out
#' of all changes and distances.
#'
#' They are reported on their own, as correlations, with the value they were
#' filled with, their value after bending, and the bounds that the known
#' correlations put on them (see [correlation_bounds()]). A result outside the
#' bounds isn't an error, because bending also changed the known correlations.
#' The first ten are printed.
#'
#' @param object A `bend` object, as returned by [bend()].
#' @param se The standard errors to compare the changes with, a symmetric matrix
#'   the size of the bent matrix and on its scale. `NULL`, the default, leaves
#'   the comparison out. See "Changes relative to the standard errors".
#' @param x A `summary.bend` object.
#' @param digits Number of significant digits to print.
#' @param ... Must be empty.
#'
#' @return `summary()` returns an object of class `summary.bend`, a list with
#'   * `method`, `weights`, `fill`, `type`, `iterations`, `positive_definite`,
#'     `converged`: as in the [result of `bend()`][bend-result].
#'   * `max_correlation`: from [bend_control()].
#'   * `dim`: the dimensions of the matrix.
#'   * `min_eigenvalue`, `condition`: the smallest eigenvalue and the condition
#'     number, `before` and `after` bending. The condition number is `NA` for a
#'     matrix that isn't positive-definite.
#'   * `deviation`, `correlation`: the statistics of "Deviation statistics", of
#'     the matrix and of its implied correlations. `correlation` is `NULL` for a
#'     correlation matrix, or without positive variances.
#'   * `variances`: a data frame with the variances `before` and `after` bending
#'     and their `relative` change. `NULL` for a correlation matrix, or when a
#'     variance of the input isn't positive.
#'   * `se`: `NULL` without `se`, or a list with
#'     * `n`: the number of elements with a standard error above 0.
#'     * `over_1`, `over_2`: how many of them changed by more than 1 and 2
#'       standard errors.
#'     * `rmsd`, `max_change`: the root mean square and the largest of the
#'       changes in standard errors, with the `row` and `col` of the largest.
#'     * `n_zero`, `n_zero_moved`, `max_zero_change`: the number of elements
#'       with a standard error of 0, how many of them changed, and their largest
#'       change.
#'   * `distance`: `total`, `relative` and `spectral`, as in "Distance from the
#'     input".
#'   * `filled`: a data frame with one row per filled element and the columns
#'     `row`, `col`, `filled`, `result`, `lower` and `upper`. `NULL` without
#'     filled elements.
#'   * `fixed`: the number of off-diagonal elements that were kept fixed.
#'
#'   `print()` returns `x` invisibly.
#'
#' @family bending functions
#'
#' @examples
#' fit <- bend(
#'   V,
#'   method_jorjani(),
#'   weights = weights_hadamard(n = W),
#'   type = "V"
#' )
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
  rlang::check_dots_empty()
  rlang::check_number_whole(digits, min = 1)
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
