# a bar per trait with the change in its variance
plot_variances <- function(object, call) {
  if (!identical(object$type, "V")) {
    cli::cli_abort(
      "A correlation matrix has no variances to plot.",
      call = call
    )
  }

  data <- tidy_variances(object$input, object$result)
  # rounding error is no change
  same <- !is.na(data$relative) & !changed_each(data$relative)
  data$relative[same] <- 0
  data$direction <- ifelse(data$relative < 0, "lower", "higher")

  # from the bottom of the axis to the top
  data <- data[order(data$relative, -as.integer(data$trait)), ]
  data$trait <- factor(data$trait, levels = data$trait)

  before <- format_number(data$before, 3)
  known <- !is.na(data$relative)
  percent <- rep("no percentage", nrow(data))
  percent[known] <- format_percent(data$relative[known], 3, flag = "+")
  data$label <- ifelse(
    data$relative %in% 0,
    paste(before, "(unchanged)"),
    sprintf(
      "%s (%s)",
      mapply(format_change, data$before, data$after, 3, arrow = " to "),
      percent
    )
  )
  # beside the bar of an increase, and beside the zero line otherwise
  range <- range(0, data$relative, na.rm = TRUE)
  width <- if (diff(range) > 0) diff(range) else 0.01
  data$label_x <- pmax(data$relative, 0, na.rm = TRUE) + 0.01 * width

  p <- ggplot2::ggplot(
    data,
    ggplot2::aes(x = .data$relative, y = .data$trait)
  ) +
    ggplot2::geom_col(
      ggplot2::aes(fill = .data$direction),
      data = data[known, ],
      width = 0.65
    ) +
    ggplot2::geom_vline(xintercept = 0, colour = plot_colours$grey) +
    ggplot2::scale_fill_manual(
      values = c(higher = plot_colours$amber, lower = plot_colours$plum),
      guide = "none"
    ) +
    ggplot2::scale_y_discrete(limits = levels(data$trait)) +
    ggplot2::labs(
      title = "Changes in the variances by bending",
      x = "Change, % of the variance in the input",
      y = NULL
    ) +
    plot_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())

  show_labels <- nrow(data) <= 30
  if (show_labels) {
    p <- p +
      ggplot2::geom_text(
        ggplot2::aes(x = .data$label_x, label = .data$label),
        hjust = 0,
        size = 3.3,
        colour = plot_colours$ink
      )
  }
  p +
    ggplot2::scale_x_continuous(
      labels = scales::label_percent(),
      limits = c(range[1], if (diff(range) > 0) max(data$label_x) else width),
      # room for the text beside the longest bar
      expand = ggplot2::expansion(
        mult = c(0.03, if (show_labels) 0.4 else 0.03)
      )
    )
}
