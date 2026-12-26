#' @export
print.bend_sensitivity <- function(x, digits = 3, n = 5, ...) {
  rlang::check_dots_empty()
  rlang::check_number_whole(n, min = 1, allow_infinite = TRUE)
  rlang::check_number_whole(digits, min = 1)
  is_missing <- !is.null(x$missing)

  known <- upper.tri(x$input)
  if (is_missing) {
    known <- known & !x$missing
  }
  ranges <- x$range$all[known]

  counts <- vapply(x$varied, \(v) length(unique(x$bends[[v]])), integer(1))
  fields <- list(
    "Varied" = paste0(x$varied, " (", counts, ")", collapse = ", "),
    "Mixed fills" = if (!is.null(x$mix$methods)) {
      sprintf(
        "%s of %s combinations%s",
        format_whole(nrow(x$mix$methods)),
        format_whole(x$mix$combinations),
        if (x$mix$sampled) ", sampled" else ""
      )
    },
    # a 1x1 matrix has no correlations, but still a variance
    "Median range" = if (length(ranges) > 0L) {
      format_number(stats::median(ranges), digits)
    }
  )

  cat_cli({
    cli::cli_text("{.cls {class(x)}} {matrix_label(dim(x$input), x$type)}")
    cli_bends_status(x$bends$converged)
    cli_fields(fields)
  })

  if (is_missing) {
    cat_cli(cli_title("{.strong Range of the filled correlations}"))
    filled <- which(x$missing & upper.tri(x$input))
    print_ranges(x, filled, digits, n)
  }
  if (length(ranges) > 0L) {
    cat_cli(cli_title(
      if (is_missing) {
        "{.strong Range of the known correlations}, largest first"
      } else {
        "{.strong Range of the correlations}, largest first"
      }
    ))
    # ranges equal up to rounding keep the order of the matrix, so that the
    # table doesn't depend on the platform
    largest <- which(known)[order(-signif(ranges, 8))]
    print_ranges(x, largest, digits, n)
  }
  print_variance_ranges(x$variances, digits, n)

  summary <- fn_link("summary", "summary.bend_sensitivity")
  plot <- fn_link("plot", "autoplot.bend_sensitivity")
  cat_cli(cli_note("{summary} compares the bends, {plot} draws the ranges"))
  invisible(x)
}

# a table of the ranges of the elements `index` (positions in the matrix)
print_ranges <- function(x, index, digits, n) {
  shown <- utils::head(index, n)
  where <- arrayInd(shown, dim(x$input))
  values <- vapply(
    x$range,
    \(r) format(r[shown], digits = digits),
    character(length(shown))
  )
  labels <- sprintf(
    "[%s, %s]",
    element_label(rownames(x$input), where[, 1]),
    element_label(colnames(x$input), where[, 2])
  )

  print_table(matrix(
    values,
    nrow = length(shown),
    dimnames = list(labels, names(x$range))
  ))
  if (length(index) > n) {
    cat_cli(cli_note("{length(index) - n} more in {.code $range}"))
  }
}

print_variance_ranges <- function(variances, digits, n) {
  if (is.null(variances)) {
    return(invisible())
  }

  # ranges equal up to rounding keep the order of the traits
  shown <- utils::head(order(-signif(variances$all, 8)), n)
  ranges <- variances[shown, -1L, drop = FALSE]
  values <- vapply(
    ranges,
    \(r) format_percent(r, digits),
    character(length(shown))
  )
  labels <- sprintf("[%s]", rownames(variances)[shown])

  cat_cli(cli_title(
    "{.strong Range of the variances}, relative to the reference, largest first"
  ))
  print_table(matrix(
    values,
    nrow = length(shown),
    dimnames = list(labels, names(ranges))
  ))
  if (nrow(variances) > n) {
    cat_cli(cli_note("{nrow(variances) - n} more in {.code $variances}"))
  }
}
