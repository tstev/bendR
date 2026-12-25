#' Plot how much the bent correlations depend on the choices
#'
#' Shows the range of each correlation over the bends of [bend_sensitivity()],
#' for the correlations that depend most on the choices, or, with `bend`, how
#' one of the bends changed the matrix. `autoplot()` returns a
#' ggplot object that you can change further; `plot()` draws it. Both need the
#' ggplot2 package.
#'
#' Each row is a pair of traits, the widest range first. The bar runs from the
#' lowest to the highest correlation over all bends. The circle is the
#' correlation in the reference bend, which uses the first entry of each list,
#' and the triangle is the one in the input. An element that was missing has no
#' value in the input, so it has no triangle, and its label says "(filled)".
#'
#' A (co)variance matrix is shown as correlations. The ranges are those of
#' `range$all` in the result. To see which choice a correlation depends on, print
#' the result, or look at the other matrices in `range`.
#'
#' The ranges don't say which bend to use. Compare the bends with
#' [`summary()`][summary.bend_sensitivity()], and look at one of them with
#' `bend`.
#'
#' @param object,x The result of [bend_sensitivity()].
#' @param n The number of pairs of traits to show, by default 15. Make the figure
#'   taller for many more than that. It can't be used with `bend`.
#' @param bend The number of a bend, as in `bends` of the result and in
#'   [`summary()`][summary.bend_sensitivity()], to plot only that one. `NULL`, the
#'   default, shows the ranges over all bends.
#' @param ... With `bend`, the arguments of [`autoplot()`][autoplot.bend()] of a
#'   [bend()] result, such as `type` and `se`. Otherwise it must be empty.
#'
#' @return `autoplot()` returns a ggplot object. `plot()` draws it and returns
#'   `x` invisibly.
#'
#' @family bending functions
#' @seealso [`tidy()`][tidy.bend_sensitivity()] for the correlations in every
#'   bend as a data frame.
#'
#' @examplesIf rlang::is_installed("ggplot2")
#' library(ggplot2)
#'
#' sens <- bend_sensitivity(
#'   RG,
#'   method = method_jorjani(),
#'   weights = list(none = weights_none(), se = weights_hadamard(se = RG_SE)),
#'   type = "R"
#' )
#' autoplot(sens)
#'
#' # Only the 5 widest ranges
#' autoplot(sens, n = 5)
#'
#' # What the second bend changed
#' autoplot(sens, bend = 2, type = "difference")
#' @exportS3Method ggplot2::autoplot
autoplot.bend_sensitivity <- function(object, n = NULL, bend = NULL, ...) {
  if (is.null(bend)) {
    rlang::check_dots_empty()
    return(plot_sensitivity(object, n %||% 15))
  }

  # `max` must be a double
  n_bends <- as.numeric(nrow(object$bends))
  rlang::check_number_whole(bend, min = 1, max = n_bends)
  if (!is.null(n)) {
    cli::cli_abort("{.arg n} can't be used with {.arg bend}.")
  }
  autoplot.bend(object$results[[bend]], ...) +
    ggplot2::labs(subtitle = bend_label(object, bend))
}

#' @rdname autoplot.bend_sensitivity
#' @export
plot.bend_sensitivity <- function(x, n = NULL, bend = NULL, ...) {
  rlang::check_installed("ggplot2", "to plot the result.")
  print(autoplot.bend_sensitivity(x, n = n, bend = bend, ...))
  invisible(x)
}

# "Bend 3, method: jorjani, weights: se", with the arguments that were varied
bend_label <- function(object, bend) {
  choices <- vapply(object$varied, \(arg) object$bends[[arg]][bend], "")
  paste(
    c(paste("Bend", bend), paste0(names(choices), ": ", choices)),
    collapse = ", "
  )
}

plot_sensitivity <- function(object, n, call = caller_env()) {
  rlang::check_number_whole(n, min = 1, call = call)
  data <- correlation_ranges(object)
  if (nrow(data) == 0L) {
    cli::cli_abort("There are no correlations to plot.", call = call)
  }

  # ranges equal up to rounding keep the order of the matrix, as in `print()`
  shown <- order(-signif(data$highest - data$lowest, 8))
  shown <- data[utils::head(shown, n), ]
  # from the bottom of the axis to the top
  shown$label <- factor(shown$label, levels = rev(shown$label))

  which_pairs <- if (nrow(shown) < nrow(data)) {
    cli::format_inline("the {nrow(shown)} widest of {nrow(data)}")
  } else {
    cli::format_inline("all {nrow(data)}")
  }
  title <- sprintf(
    "Range of the correlations over %d bends, %s",
    length(object$results),
    which_pairs
  )

  markers <- rbind(
    data.frame(label = shown$label, value = shown$input, marker = "Input"),
    data.frame(
      label = shown$label,
      value = shown$reference,
      marker = "Reference bend"
    )
  )
  markers <- markers[!is.na(markers$value), ]

  ggplot2::ggplot(shown, ggplot2::aes(y = .data$label)) +
    ggplot2::geom_vline(
      xintercept = 0,
      colour = plot_colours$grey,
      linewidth = 0.3
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(
        x = .data$lowest,
        xend = .data$highest,
        yend = .data$label
      ),
      # the light plum of the heat maps
      colour = plot_colours$fill[4],
      linewidth = 2.4,
      lineend = "round"
    ) +
    ggplot2::geom_point(
      ggplot2::aes(
        x = .data$value,
        fill = .data$marker,
        shape = .data$marker
      ),
      data = markers,
      colour = plot_colours$paper,
      stroke = 0.5,
      size = 3
    ) +
    ggplot2::scale_fill_manual(
      values = c(
        "Input" = plot_colours$amber,
        "Reference bend" = plot_colours$plum
      )
    ) +
    ggplot2::scale_shape_manual(
      values = c("Input" = 24, "Reference bend" = 21)
    ) +
    ggplot2::labs(
      title = title,
      x = "Correlation",
      y = NULL,
      fill = NULL,
      shape = NULL
    ) +
    plot_theme()
}

# one row per pair of traits with a correlation in every bend: the lowest and
# highest one, and those in the reference bend and the input
correlation_ranges <- function(object) {
  pairs <- tidy(object)
  # a matrix of one trait has none
  if (nrow(pairs) == 0L) {
    return(pairs)
  }
  bent <- matrix(pairs$result, ncol = length(object$results))
  # every bend has the same pairs, in the same order; the first is the reference
  first <- pairs[pairs$bend == 1L, ]

  filled <- rep(FALSE, nrow(first))
  if (!is.null(object$missing)) {
    filled <- object$missing[cbind(
      as.integer(first$row),
      as.integer(first$col)
    )]
  }
  data <- data.frame(
    label = paste0(first$row, ", ", first$col, ifelse(filled, " (filled)", "")),
    lowest = apply(bent, 1, min),
    highest = apply(bent, 1, max),
    reference = first$result,
    input = first$input
  )
  data[!is.na(data$lowest), ]
}
