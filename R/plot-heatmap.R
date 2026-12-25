# The heat map of autoplot.bend() and plot_matrix()

# the `pairs` of a tidy() method or tidy_matrix(), which are those of the upper
# triangle, as the lower triangle of a heat map
heatmap_data <- function(pairs, value) {
  data.frame(row = pairs$col, col = pairs$row, value = value)
}

# the end of a colour scale around 0 that has all `values`
colour_limit <- function(values) {
  values <- values[!is.na(values)]
  if (any(values != 0)) max(abs(values)) else 1
}

# `outside` is the label of the tiles with values outside `limits`, which the
# fill scale squishes to its ends; NULL doesn't mark them. `format` gives the
# text in the tiles. With a colour in `diag_fill` the diagonal isn't on the fill
# scale
plot_heatmap <- function(
  data,
  limits,
  show_values,
  outside = NULL,
  format = \(x) sprintf("%.2f", round(x, 2) + 0),
  diag_fill = NULL
) {
  own_fill <- !is.null(diag_fill) & data$row == data$col
  known <- data[!is.na(data$value) & !own_fill, ]
  diagonal <- data[!is.na(data$value) & own_fill, ]
  missing <- data[is.na(data$value), ]
  beyond <- if (is.null(outside)) {
    known[0, ]
  } else {
    known[abs(known$value) > limits[2] * (1 + sqrt(.Machine$double.eps)), ]
  }

  p <- ggplot2::ggplot(
    data,
    ggplot2::aes(x = .data$col, y = .data$row)
  ) +
    ggplot2::geom_tile(
      ggplot2::aes(fill = .data$value),
      data = known,
      colour = plot_colours$paper,
      linewidth = 0.5
    ) +
    ggplot2::scale_fill_gradientn(
      colours = plot_colours$fill,
      limits = limits,
      oob = scales::oob_squish,
      guide = ggplot2::guide_colourbar(order = 1)
    ) +
    # without `limits`, a trait without a tile in the first layer, because its
    # elements are missing, would move to the end of the axis
    ggplot2::scale_x_discrete(
      limits = levels(droplevels(data$col)),
      expand = c(0, 0)
    ) +
    ggplot2::scale_y_discrete(
      limits = rev(levels(droplevels(data$row))),
      expand = c(0, 0)
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      # keep the labels close to the tiles: at 45 degrees a lower `vjust` leaves
      # a wide gap below them
      axis.ticks.length = ggplot2::unit(0, "pt"),
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        margin = ggplot2::margin()
      ),
      text = ggplot2::element_text(colour = plot_colours$ink),
      axis.text = ggplot2::element_text(colour = plot_colours$ink)
    )

  # outlines with their own legend, only when there are tiles to mark
  if (nrow(missing) > 0 || nrow(beyond) > 0) {
    p <- p +
      ggplot2::geom_tile(
        ggplot2::aes(linetype = "Missing"),
        data = missing,
        fill = plot_colours$paper,
        colour = plot_colours$grey,
        linewidth = 0.5,
        width = 0.9,
        height = 0.9
      ) +
      ggplot2::geom_tile(
        ggplot2::aes(linetype = .env$outside),
        data = beyond,
        fill = NA,
        colour = plot_colours$ink,
        linewidth = 0.8,
        width = 0.9,
        height = 0.9
      ) +
      ggplot2::scale_linetype_manual(
        values = rlang::set_names(
          c("22", "solid"),
          c("Missing", outside %||% "Outside")
        ),
        name = NULL,
        guide = ggplot2::guide_legend(order = 2)
      )
  }

  if (nrow(diagonal) > 0) {
    p <- p +
      ggplot2::geom_tile(
        data = diagonal,
        fill = diag_fill,
        colour = plot_colours$paper,
        linewidth = 0.5
      )
  }

  if (show_values && nrow(known) > 0) {
    known$label <- format(known$value)
    known$label_colour <- text_colour(known$value, limits)
    p <- p +
      ggplot2::geom_text(
        ggplot2::aes(label = .data$label, colour = .data$label_colour),
        data = known,
        size = 3
      ) +
      ggplot2::scale_colour_identity()
  }
  if (show_values && nrow(diagonal) > 0) {
    diagonal$label <- format(diagonal$value)
    p <- p +
      ggplot2::geom_text(
        ggplot2::aes(label = .data$label),
        data = diagonal,
        colour = ink_or_paper(diag_fill),
        fontface = "bold",
        size = 3
      )
  }
  p
}

# ink or paper, whichever contrasts more with the tile of `value`
text_colour <- function(value, limits) {
  palette <- scales::pal_gradient_n(plot_colours$fill)
  at <- scales::rescale(scales::oob_squish(value, limits), from = limits)
  ink_or_paper(palette(at))
}

ink_or_paper <- function(background) {
  tile <- luminance(background)
  on_ink <- (tile + 0.05) / (luminance(plot_colours$ink) + 0.05)
  on_paper <- (luminance(plot_colours$paper) + 0.05) / (tile + 0.05)
  ifelse(on_ink >= on_paper, plot_colours$ink, plot_colours$paper)
}

# the relative luminance of WCAG 2
luminance <- function(colour) {
  rgb <- grDevices::col2rgb(colour) / 255
  linear <- ifelse(rgb <= 0.03928, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  colSums(linear * c(0.2126, 0.7152, 0.0722))
}
