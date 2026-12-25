#' Plot how much the bent correlations depend on the choices
#'
#' Shows the range of each correlation over the bends of [bend_sensitivity()],
#' for the correlations that depend most on the choices. `autoplot()` returns a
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
#' @param object,x The result of [bend_sensitivity()].
#' @param n The number of pairs of traits to show. Make the figure taller for
#'   many more than the default.
#' @param ... Must be empty.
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
#'   weights = list(none = weights_none(), se = weights_hadamard(se = RG_SE)),
#'   type = "R"
#' )
#' autoplot(sens)
#'
#' # Only the 5 widest ranges
#' autoplot(sens, n = 5)
#' @exportS3Method ggplot2::autoplot
autoplot.bend_sensitivity <- function(object, n = 15, ...) {
  rlang::check_dots_empty()
  plot_sensitivity(object, n)
}

#' @rdname autoplot.bend_sensitivity
#' @export
plot.bend_sensitivity <- function(x, n = 15, ...) {
  rlang::check_installed("ggplot2", "to plot the result.")
  rlang::check_dots_empty()
  print(plot_sensitivity(x, n))
  invisible(x)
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
    cli::pluralize("the {nrow(shown)} widest of {nrow(data)}")
  } else {
    cli::pluralize("all {nrow(data)}")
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
