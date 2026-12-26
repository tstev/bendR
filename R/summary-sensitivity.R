#' Compare the bends of `bend_sensitivity()`
#'
#' Gives one row per bend, with how far it moved the matrix from the input and
#' how well-conditioned the result is, to help you choose one.
#'
#' @section Comparing the bends:
#'
#' The criteria can disagree, so which bend to use depends on what matters for
#' your analysis. The print method marks the best value of each column with `*`,
#' among the bends that converged. Values that look the same as printed are all
#' marked.
#'
#' * The change as a percentage of the input and the largest change count every
#'   element alike. [method_higham()] finds the nearest correlation matrix in
#'   this sense, and weighted bends are further away, because they move the
#'   imprecise elements more to spare the precise ones.
#' * The changes in standard errors count a change of a precise element more
#'   than the same change of an imprecise one. [method_weighted_nearest()] finds
#'   the nearest matrix in this sense.
#'   \insertCite{nilforooshan2020;textual}{bendR} compares bending methods on
#'   distances of both kinds, and uses the weighted ones for weighted bending.
#' * The condition number is lower when `eps` of the bend method is higher, but
#'   then the matrix moves further. Give all bends the same limit with
#'   `bend_control(max_condition = )` to compare their distances fairly. See
#'   `vignette("condition-number")`.
#'
#' All distances are from the input, which has errors of its own. They don't say
#' which bend is closest to the true matrix.
#'
#' `bends` in the result is a data frame, so you can filter and sort the bends
#' by your own criteria; see the examples. Then look at one of them with
#' [`plot(sens, bend = )`][plot.bend_sensitivity()], or take its [bend()] result
#' from `sens$results`.
#'
#' @param object The result of [bend_sensitivity()].
#' @param x A `summary.bend_sensitivity` object.
#' @param n The number of bends to print.
#' @inheritParams summary.bend
#'
#' @return `summary()` returns an object of class `summary.bend_sensitivity`: a
#'   list with `dim`, the dimensions of the matrix, and `type` and `varied` as
#'   in the result of [bend_sensitivity()], and `bends`, a data frame with one
#'   row per bend and the columns
#'   * `bend`: its number.
#'   * `method`, `weights`, `fill`, `control`, `converged`, `iterations`: as in
#'     the result of [bend_sensitivity()].
#'   * `relative_distance`: the size of the change as a fraction of that of the
#'     input, printed as `change`; see "Distance from the input" in
#'     [summary.bend()].
#'   * `max_change`: the largest absolute change of a correlation, also for a
#'     (co)variance matrix, printed as `largest`.
#'   * `max_variance_change`: for a (co)variance matrix, the largest absolute
#'     change of a variance, relative to the input, printed as `variance`.
#'   * `se_rmsd`, `se_over_2`, `se_max_change`: with `se`, the root mean square
#'     of the changes in standard errors, the number of elements that changed by
#'     more than 2 standard errors, and the largest change in standard errors,
#'     printed as `rms SE`, `> 2 SE` and `max SE`.
#'   * `condition`: the condition number, `NA` for a matrix that isn't
#'     positive-definite.
#'
#'   Filled elements are left out of all changes. A value that doesn't exist,
#'   such as a correlation of a trait without a positive variance, is `NA`.
#'
#'   `print()` returns `x` invisibly.
#'
#' @references
#' \insertAllCited{}
#'
#' @family bending functions
#' @seealso [`plot()`][plot.bend_sensitivity()] and `print()` of the result of
#'   [bend_sensitivity()] show which correlations depend on the choices.
#'
#' @examples
#' sens <- bend_sensitivity(
#'   RG,
#'   method = list(
#'     jorjani = method_jorjani(eps = 0.005),
#'     scaled_clip = method_scaled_clip(eps = 0.002)
#'   ),
#'   weights = list(none = weights_none(), se = weights_hadamard(se = RG_SE)),
#'   type = "R"
#' )
#' comparison <- summary(sens, se = RG_SE)
#' comparison
#'
#' # Your own criteria, here a condition number of at most 1000, and then the
#' # smallest changes in standard errors first
#' chosen <- subset(comparison$bends, converged & condition <= 1000)
#' chosen <- chosen[order(chosen$se_rmsd), ]
#' chosen[c("bend", "method", "weights", "se_rmsd", "condition")]
#'
#' # The bend() result of the first of them
#' sens$results[[chosen$bend[1]]]
#'
#' # The largest change of the correlations you trust most
#' yields <- c("MY305", "PY305", "FY305")
#' trusted <- subset(tidy(sens), row %in% yields & col %in% yields)
#' aggregate(abs(change) ~ bend, data = trusted, FUN = max)
#'
#' @export
summary.bend_sensitivity <- function(object, se = NULL, ...) {
  rlang::check_dots_empty()
  if (!is.null(se)) {
    # checked once here, so that an error doesn't come from one of the bends
    se <- match_se(se, object)
  }
  is_cov <- identical(object$type, "V")

  rows <- lapply(object$results, function(fit) {
    fit <- summary(fit, se = se)
    changes <- if (is_cov) fit$correlation else fit$deviation
    c(
      relative_distance = fit$distance[["relative"]],
      max_change = changes$max_change %||% NA_real_,
      max_variance_change = if (is_cov) {
        if (is.null(fit$variances)) {
          NA_real_
        } else {
          max(abs(fit$variances$relative))
        }
      },
      if (!is.null(se)) {
        c(
          se_rmsd = fit$se$rmsd %||% NA_real_,
          se_over_2 = fit$se$over_2 %||% NA_real_,
          se_max_change = fit$se$max_change %||% NA_real_
        )
      },
      condition = fit$condition[["after"]]
    )
  })

  structure(
    list(
      dim = dim(object$input),
      type = object$type,
      varied = object$varied,
      bends = data.frame(
        bend = seq_along(rows),
        object$bends,
        do.call(rbind, rows)
      )
    ),
    class = "summary.bend_sensitivity"
  )
}

#' @rdname summary.bend_sensitivity
#' @export
print.summary.bend_sensitivity <- function(x, digits = 3, n = 20, ...) {
  rlang::check_dots_empty()
  rlang::check_number_whole(n, min = 1, allow_infinite = TRUE)
  rlang::check_number_whole(digits, min = 1)
  bends <- x$bends
  cat_cli({
    cli::cli_text("{.cls {class(x)}} {matrix_label(x$dim, x$type)}")
    cli_bends_status(bends$converged)
    # what all bends have in common
    same <- lapply(bends[c("method", "weights", "fill", "control")], unique)
    same[x$varied] <- list(NULL)
    cli_fields(list(
      "Method" = same$method,
      "Weights" = same$weights,
      "Fill" = if (!identical(same$fill, "fill_none()")) same$fill,
      "Control" = same$control
    ))
    cli_title("{.strong Changes from the input}, * is the best of a column")
  })

  number <- \(x) format_number(x, digits)
  percent <- function(x) {
    ifelse(is.na(x), "NA", format_percent(replace(x, is.na(x), 0), digits))
  }
  columns <- list(
    relative_distance = list("change", percent),
    max_change = list("largest", number),
    max_variance_change = list("variance", percent),
    se_rmsd = list("rms SE", number),
    se_over_2 = list("> 2 SE", format_whole),
    se_max_change = list("max SE", number),
    condition = list("condition", format_condition)
  )
  columns <- columns[names(columns) %in% names(bends)]
  values <- lapply(names(columns), function(name) {
    text <- columns[[name]][[2]](bends[[name]])
    best <- best_bends(bends[[name]], text, bends$converged)
    if (name == "condition") {
      text[!bends$converged] <- "not converged"
    }
    paste0(text, ifelse(best, "*", " "))
  })
  names(values) <- vapply(columns, \(column) paste0(column[[1]], " "), "")

  choices <- lapply(rlang::set_names(x$varied), \(arg) bends[[arg]])
  table <- cbind(left_aligned(choices), do.call(cbind, values))
  rownames(table) <- bends$bend
  print_table(utils::head(table, n))

  n_more <- nrow(table) - n
  plot <- code_link("plot(bend = )", "autoplot.bend_sensitivity")
  cat_cli({
    if (n_more > 0) {
      cli_note("{n_more} more in {.code $bends}")
    }
    cli_note("{plot} draws one of the bends")
  })
  invisible(x)
}

# the bends with the lowest value among those that converged. Values that are
# printed as the same `text` are a tie, and there is no best one when all are
best_bends <- function(values, text, converged) {
  usable <- which(converged & !is.na(values))
  if (length(unique(text[usable])) < 2L) {
    return(rep(FALSE, length(values)))
  }
  best <- text[usable][which.min(values[usable])]
  seq_along(values) %in% usable & text == best
}

# a character matrix of the vectors in `columns`, whose text and names line up
# on the left when print_table() aligns them on the right
left_aligned <- function(columns) {
  padded <- lapply(names(columns), \(name) format(c(name, columns[[name]])))
  table <- do.call(cbind, lapply(padded, `[`, -1L))
  colnames(table) <- vapply(padded, `[`, "", 1L)
  table
}

# "4 of 4 bends converged"
cli_bends_status <- function(converged) {
  n <- length(converged)
  n_failed <- sum(!converged)
  if (n_failed == 0L) {
    cli::cli_alert_success("{n} of {n} bends converged")
  } else {
    cli::cli_alert_danger("{.strong {n_failed} of {n} bends didn't converge}")
  }
}
