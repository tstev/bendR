# the absolute change of each element against its standard error
plot_se <- function(object, se, call) {
  if (is.null(se)) {
    cli::cli_abort(
      c(
        "{.code type = \"se\"} needs the standard errors.",
        "i" = "Give them in {.arg se}, e.g. {.code se = RG_SE}."
      ),
      call = call
    )
  }
  se <- match_se(se, object, call = call)
  data <- se_data(object, se, call)
  if (!any(data$se > 0)) {
    cli::cli_abort(
      "{.arg se} has no standard error above 0 to plot the changes against.",
      call = call
    )
  }

  groups <- c("More than 2 SE", "Within 2 SE", "SE of 0")
  data$group <- factor(
    ifelse(data$se == 0, 3, ifelse(more_than(data$ratio, 2), 1, 2)),
    levels = 1:3,
    labels = groups
  )
  n_over <- sum(data$group == groups[1])
  title <- cli::format_inline(
    "{n_over} of {sum(data$se > 0)} element{?s} changed by more than 2 standard errors"
  )

  # the lines end at the edge of the plot, where they are labelled
  x_max <- max(data$se)
  y_max <- if (max(data$change) > 0) max(data$change) else 2 * x_max
  lines <- data.frame(slope = 1:2)
  lines$x <- pmin(1.02 * x_max, 1.05 * y_max / lines$slope)
  lines$y <- lines$slope * lines$x

  labelled <- data[data$group == groups[1], ]
  labelled <- utils::head(labelled[order(-labelled$ratio), ], 5)
  # on the side with room for the label
  left <- labelled$se > x_max / 4
  labelled$x <- labelled$se + ifelse(left, -0.015, 0.015) * x_max
  labelled$side <- as.numeric(left)

  unit <- if (identical(object$type, "V")) " (standardised)" else ""
  ggplot2::ggplot(data, ggplot2::aes(x = .data$se, y = .data$change)) +
    ggplot2::geom_segment(
      ggplot2::aes(x = 0, y = 0, xend = .data$x, yend = .data$y),
      data = lines,
      colour = plot_colours$grey,
      linetype = "22"
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = .data$x, y = .data$y, label = paste(.data$slope, "SE")),
      data = lines,
      hjust = -0.15,
      colour = plot_colours$grey,
      size = 3.5
    ) +
    ggplot2::geom_point(
      ggplot2::aes(fill = .data$group, shape = .data$group),
      colour = plot_colours$paper,
      stroke = 0.5,
      size = 2.8
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = .data$x, label = .data$label, hjust = .data$side),
      data = labelled,
      colour = plot_colours$ink,
      size = 3.2,
      check_overlap = TRUE
    ) +
    ggplot2::scale_fill_manual(
      values = rlang::set_names(
        c(plot_colours$amber, plot_colours$plum, plot_colours$grey),
        groups
      )
    ) +
    ggplot2::scale_shape_manual(
      values = rlang::set_names(c(24, 21, 22), groups)
    ) +
    # room for the labels of the lines
    ggplot2::scale_x_continuous(
      expand = ggplot2::expansion(mult = c(0.02, 0.08))
    ) +
    ggplot2::labs(
      title = title,
      x = paste0("Standard error", unit),
      y = paste0("Absolute change", unit),
      fill = NULL,
      shape = NULL
    ) +
    plot_theme()
}

# one row per element with an estimate, as in se_stats(). For a (co)variance
# matrix the changes and standard errors are divided by the standard deviations
# of the traits, which leaves their `ratio` as it is
se_data <- function(object, se, call) {
  input <- bend_start(object)
  is_cov <- identical(object$type, "V")
  size <- 1
  if (is_cov) {
    check_has_correlations(input, "input", call)
    size <- sqrt(outer(diag(input), diag(input)))
  }

  keep <- known_elements(input, is_cov, object$missing)
  where <- which(keep, arr.ind = TRUE)
  names <- matrix_labels(input)
  row <- names[where[, 1]]
  col <- names[where[, 2]]
  change <- abs(object$result - input)
  data.frame(
    label = ifelse(row == col, row, paste0(row, ", ", col)),
    se = (se / size)[keep],
    change = (change / size)[keep],
    ratio = ifelse(se > 0, change / se, NA_real_)[keep]
  )
}
