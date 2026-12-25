#' Plot a bend result
#'
#' Shows how [bend()] changed a matrix, as heat maps of the input, the result
#' or the change, or as the eigenvalues before and after bending. `autoplot()`
#' returns a ggplot object that you can change further; `plot()` draws it.
#' Both need the ggplot2 package.
#'
#' @section Matrix plots:
#'
#' The types `"both"`, `"result"`, `"input"` and `"difference"` show the
#' matrix as a heat map of its lower triangle, with the rows in the same order
#' as in the printed matrix. The diagonal is left out. A covariance matrix is
#' shown on the correlation scale, after [stats::cov2cor()], so that elements
#' of traits with different variances can be compared. The changes in
#' variance are in [summary.bend()]. A covariance matrix with a variance that
#' isn't positive can't be shown on the correlation scale, so its input can
#' only be plotted with `type = "result"` or `type = "eigen"`.
#'
#' Negative values are purple and positive values amber, darker the further
#' they are from 0. A value and its negative are equally dark, so strong
#' positive and strong negative correlations stand out alike. With at most 12
#' traits, the values are printed in the tiles with 2 decimals.
#'
#' A missing element of the input is an empty tile with a dashed outline.
#' The input can have correlations outside \[-1, 1\], such as estimates that
#' were out of range or covariances larger than the variances allow. They
#' have the colour of -1 or 1, with a dark outline.
#'
#' The difference is the result minus the input. Elements that [bend()]
#' filled because they were missing have no estimate to change, so they are
#' empty in `"difference"`, as in the input.
#'
#' @section Eigenvalue plot:
#'
#' `type = "eigen"` shows the eigenvalues before and after bending, from the
#' largest to the smallest, on a pseudo-log scale. The scale is linear around
#' 0 and logarithmic further out, so that negative eigenvalues, the small
#' eigenvalues after bending and the largest eigenvalues are all visible. The
#' eigenvalues of a covariance matrix are those of the covariance matrix
#' itself, not of its correlation matrix.
#'
#' @param object,x A `bend` result from [bend()].
#' @param type What to show:
#'   * `"both"` (the default): the input and the result side by side.
#'   * `"difference"`: the result minus the input.
#'   * `"result"`: the bent matrix.
#'   * `"input"`: the matrix as given to [bend()].
#'   * `"eigen"`: the eigenvalues before and after bending.
#' @param ... Must be empty.
#'
#' @return `autoplot()` returns a ggplot object. `plot()` draws it and returns
#'   `x` invisibly.
#'
#' @family bending functions
#' @seealso [summary.bend()] for how much bending changed the matrix in
#'   numbers.
#'
#' @examplesIf rlang::is_installed("ggplot2")
#' library(ggplot2)
#'
#' fit <- bend(V)
#'
#' # The input and the result, on the correlation scale
#' autoplot(fit)
#'
#' # The change, the result minus the input
#' autoplot(fit, type = "difference")
#'
#' # The eigenvalues before and after bending
#' autoplot(fit, type = "eigen")
#' @exportS3Method ggplot2::autoplot
autoplot.bend <- function(
  object,
  type = c("both", "difference", "result", "input", "eigen"),
  ...
) {
  rlang::check_dots_empty()
  type <- rlang::arg_match(type)
  bend_plot(object, type)
}

#' @rdname autoplot.bend
#' @export
plot.bend <- function(
  x,
  type = c("both", "difference", "result", "input", "eigen"),
  ...
) {
  rlang::check_installed("ggplot2", "to plot a bend result.")
  rlang::check_dots_empty()
  type <- rlang::arg_match(type)
  print(bend_plot(x, type))
  invisible(x)
}

# The colours come from the brand, `_brand.yml` in the package source, which
# isn't part of the built package. Plum and amber are the diverging pair that
# passed the colour checks; `mid` is a light tint of the brand grey, so that
# tiles near 0 stay visible on a white panel.
#
# `fill` is the diverging palette of the matrix plots, from -1 to 1 in steps
# of 0.2. Each arm keeps the hue of plum or amber, in OKLCH, and its OKLab
# lightness falls in a straight line from that of `mid` (0.95) at 0 to 0.40
# at -1 and 1, so that -r and r are equally light. The chroma rises to that
# of the brand colour where the arm reaches the brand colour's lightness and
# stays there. Amber sits at 0.6 and plum near -1, and all steps are in sRGB
# gamut.
plot_colours <- list(
  plum = "#5B3A8E",
  amber = "#B7791F",
  mid = "#F0EFF1",
  grey = "#6B6575",
  ink = "#2B2633",
  paper = "#FFFFFF",
  fill = c(
    "#533185",
    "#6F569E",
    "#8D7BB3",
    "#ADA1C8",
    "#CDC8DC",
    "#F0EFF1",
    "#DEC7AE",
    "#CB9F6D",
    "#B5781D",
    "#925700",
    "#703700"
  )
)

# matrices with more traits than this are shown without values in the tiles
plot_max_labelled <- 12

bend_plot <- function(object, type, call = caller_env()) {
  if (type == "eigen") {
    return(plot_eigen(object$eigenvalues))
  }

  covariance <- object$type == "V"
  result <- plot_scale(object$result, covariance)
  input <- if (type != "result") {
    plot_scale(object$input, covariance, what = "input", call = call)
  }

  data <- switch(
    type,
    result = matrix_long(result),
    input = matrix_long(input),
    difference = matrix_long(result - input),
    both = rbind(
      cbind(matrix_long(input), matrix = "Input"),
      cbind(matrix_long(result), matrix = "Result")
    )
  )
  if (type == "both") {
    data$matrix <- factor(data$matrix, levels = c("Input", "Result"))
  }

  title <- switch(
    type,
    both = "Input and bent matrix",
    difference = "Change by bending, result minus input",
    result = "Bent matrix",
    input = "Input matrix"
  )
  if (covariance) {
    title <- paste0(title, " (correlation scale)")
  }

  if (type == "difference") {
    limit <- colour_limit(data$value)
    limits <- c(-limit, limit)
    fill <- "Change"
  } else {
    limits <- c(-1, 1)
    fill <- "Correlation"
  }

  p <- plot_heatmap(
    data,
    limits,
    show_values = nrow(result) <= plot_max_labelled,
    outside = if (type != "difference") "Outside [-1, 1]"
  ) +
    ggplot2::labs(title = title, fill = fill)
  if (type == "both") {
    # the tilted x labels hang to the left, into the gap between the facets
    spacing <- max(1, 0.5 * max(nchar(levels(data$row))))
    p <- p +
      ggplot2::facet_wrap(ggplot2::vars(.data$matrix)) +
      ggplot2::theme(panel.spacing = ggplot2::unit(spacing, "lines"))
  }
  p
}

# `mat` on the correlation scale: a covariance matrix through `cov2cor()`
plot_scale <- function(mat, covariance, what = "result", call = caller_env()) {
  if (!covariance) {
    return(mat)
  }
  variances <- diag(mat)
  bad <- which(!(variances > 0))
  if (length(bad) > 0) {
    names <- matrix_labels(mat)[bad]
    cli::cli_abort(
      c(
        "Can't show the {what} on the correlation scale.",
        "x" = "The variance{?s} of trait{?s} {names} {?is/are} not positive.",
        "i" = "Use {.code type = \"result\"} or {.code type = \"eigen\"}, and {.fn summary} for the changes in variance."
      ),
      call = call
    )
  }
  stats::cov2cor(mat)
}

# the names of the traits, or their indices when `mat` has no dimnames
matrix_labels <- function(mat) {
  labels <- rownames(mat) %||% colnames(mat) %||% seq_len(nrow(mat))
  make.unique(as.character(labels))
}

# the lower triangle of `mat` as a data frame like that of `tidy_matrix()`, which
# has the pairs of the upper triangle
matrix_long <- function(mat, diag = FALSE) {
  pairs <- matrix_pairs(mat, diag)
  data.frame(row = pairs$col, col = pairs$row, value = pairs$value)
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

plot_eigen <- function(eigenvalues) {
  n <- length(eigenvalues$before)
  data <- data.frame(
    rank = rep(seq_len(n), 2),
    value = c(eigenvalues$before, eigenvalues$after),
    stage = factor(rep(c("before", "after"), each = n), c("before", "after"))
  )
  values <- abs(data$value[data$value != 0])
  sigma <- if (length(values) > 0) min(values) else 1

  ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = .data$rank,
      y = .data$value,
      colour = .data$stage,
      shape = .data$stage
    )
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = plot_colours$grey) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::scale_colour_manual(
      values = c(before = plot_colours$amber, after = plot_colours$plum),
      labels = c(before = "Before bending", after = "After bending")
    ) +
    ggplot2::scale_shape_manual(
      values = c(before = 16, after = 17),
      labels = c(before = "Before bending", after = "After bending")
    ) +
    ggplot2::scale_x_continuous(breaks = eigen_rank_breaks) +
    ggplot2::scale_y_continuous(
      transform = scales::transform_pseudo_log(sigma = sigma),
      breaks = pseudo_log_breaks(sigma),
      labels = \(x) vapply(x, format, character(1), digits = 1)
    ) +
    ggplot2::labs(
      title = "Eigenvalues before and after bending",
      x = "Rank",
      y = "Eigenvalue (pseudo-log scale)",
      colour = NULL,
      shape = NULL
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "top",
      text = ggplot2::element_text(colour = plot_colours$ink),
      axis.text = ggplot2::element_text(colour = plot_colours$ink)
    )
}

# whole ranks only
eigen_rank_breaks <- function(limits) {
  breaks <- scales::breaks_extended()(limits)
  unique(breaks[breaks == round(breaks) & breaks >= 1])
}

# 0 and powers of 10 on both sides, from about `sigma` to the largest absolute
# value, with at most 4 on each side
pseudo_log_breaks <- function(sigma) {
  function(limits) {
    top <- max(abs(limits))
    if (!is.finite(top) || top == 0) {
      return(0)
    }
    high <- floor(log10(top))
    low <- min(ceiling(log10(sigma)), high)
    step <- ceiling((high - low + 1) / 4)
    powers <- 10^rev(seq(high, low, by = -step))
    breaks <- c(-rev(powers), 0, powers)
    breaks[breaks >= limits[1] & breaks <= limits[2]]
  }
}
