#' Plot a bend result
#'
#' Shows how [bend()] changed a matrix, as heat maps of the input, the result
#' or the change, as the changes against their standard errors, as the changes
#' in the variances, or as the eigenvalues before and after bending. `autoplot()` returns a ggplot object
#' that you can change further; `plot()` draws it. Both need the ggplot2 package.
#'
#' @section Matrix plots:
#'
#' The types `"both"`, `"result"`, `"input"` and `"difference"` show the
#' matrix as a heat map of its lower triangle, with the rows in the same order
#' as in the printed matrix. The diagonal is left out. A covariance matrix is
#' shown on the correlation scale, after [stats::cov2cor()], so that elements
#' of traits with different variances can be compared. The changes in
#' variance have a plot of their own, `type = "variances"`. A covariance matrix
#' with a variance that isn't positive can't be shown on the correlation scale,
#' so its input can't be plotted as a heat map.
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
#' @section Changes against the standard errors:
#'
#' `type = "se"` shows the absolute change of each element against its standard
#' error, with lines at 1 and 2 standard errors. It shows which elements changed
#' by more than their estimation error, and whether the imprecise elements
#' changed more than the precise ones, which is the aim of weighting. The
#' elements that changed by more than 2 standard errors have a marker of their
#' own, and the 5 largest changes in standard errors among them are labelled, as
#' far as the labels don't overlap.
#'
#' The numbers are those of [`summary(object, se = )`][summary.bend()], and `se`
#' means the same. Elements with a standard error of 0 have a grey marker at the
#' left edge, and filled elements are left out.
#'
#' A (co)variance matrix is shown with its variances. The change and the standard
#' error of each element are both divided by the product of the standard
#' deviations of its two traits in the input, so that traits with different units
#' fit in one plot. That doesn't affect the change in standard errors.
#'
#' @section Changes in the variances:
#'
#' `type = "variances"` shows how much bending changed the variance of each
#' trait, as a percentage of the variance in the input, from the largest
#' increase to the largest decrease. Percentages can be compared between traits
#' with different units. A large percentage can belong to a tiny variance, so
#' the variances before and after bending are printed next to the bars, for at
#' most 30 traits.
#'
#' There is no percentage for a trait whose variance in the input isn't
#' positive. It comes first, without a bar. A correlation matrix has no variances
#' to plot.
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
#'   * `"se"`: the changes against the standard errors in `se`.
#'   * `"variances"`: the changes in the variances of a (co)variance matrix.
#'   * `"eigen"`: the eigenvalues before and after bending.
#' @param se The standard error of each element, only for `type = "se"`: a
#'   symmetric non-negative matrix the size of the bent matrix, matched by name
#'   when both have names. For a (co)variance matrix they are those of the
#'   (co)variances, not of the correlations. See [summary.bend()].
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
#' # The changes in the variances
#' autoplot(fit, type = "variances")
#'
#' # The eigenvalues before and after bending
#' autoplot(fit, type = "eigen")
#'
#' # The changes against the standard errors
#' fit_rg <- bend(RG, type = "R")
#' autoplot(fit_rg, type = "se", se = RG_SE)
#' @exportS3Method ggplot2::autoplot
autoplot.bend <- function(
  object,
  type = c(
    "both",
    "difference",
    "result",
    "input",
    "se",
    "variances",
    "eigen"
  ),
  se = NULL,
  ...
) {
  rlang::check_dots_empty()
  type <- rlang::arg_match(type)
  bend_plot(object, type, se)
}

#' @rdname autoplot.bend
#' @export
plot.bend <- function(
  x,
  type = c(
    "both",
    "difference",
    "result",
    "input",
    "se",
    "variances",
    "eigen"
  ),
  se = NULL,
  ...
) {
  rlang::check_installed("ggplot2", "to plot a bend result.")
  rlang::check_dots_empty()
  type <- rlang::arg_match(type)
  print(bend_plot(x, type, se))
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

bend_plot <- function(object, type, se = NULL, call = caller_env()) {
  if (type == "se") {
    return(plot_se(object, se, call))
  }
  if (!is.null(se)) {
    cli::cli_abort(
      "{.arg se} can only be used with {.code type = \"se\"}.",
      call = call
    )
  }
  if (type == "variances") {
    return(plot_variances(object, call))
  }
  if (type == "eigen") {
    return(plot_eigen(tidy(object, "eigen")))
  }

  covariance <- object$type == "V"
  if (covariance) {
    check_has_correlations(object$result, "result", call)
    if (type != "result") {
      check_has_correlations(object$input, "input", call)
    }
  }
  pairs <- tidy(object)

  data <- switch(
    type,
    result = heatmap_data(pairs, pairs$result),
    input = heatmap_data(pairs, pairs$input),
    difference = heatmap_data(pairs, pairs$change),
    both = rbind(
      cbind(heatmap_data(pairs, pairs$input), matrix = "Input"),
      cbind(heatmap_data(pairs, pairs$result), matrix = "Result")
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
    show_values = nrow(object$result) <= plot_max_labelled,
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

# a covariance matrix needs positive variances to be shown as correlations;
# those of tidy() would be NA, which looks like a missing element
check_has_correlations <- function(mat, what, call) {
  variances <- diag(mat)
  bad <- which(!(variances > 0))
  if (length(bad) > 0) {
    names <- matrix_labels(mat)[bad]
    cli::cli_abort(
      c(
        "Can't show the {what} on the correlation scale.",
        "x" = "The variance{?s} of trait{?s} {names} {?is/are} not positive.",
        "i" = "Use {.code type = \"result\"}, {.code type = \"variances\"} or {.code type = \"eigen\"}."
      ),
      call = call
    )
  }
  invisible(NULL)
}

# the names of the traits, or their indices when `mat` has no dimnames
matrix_labels <- function(mat) {
  labels <- rownames(mat) %||% colnames(mat) %||% seq_len(nrow(mat))
  make.unique(as.character(labels))
}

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

# the theme of the plots with axes
plot_theme <- function() {
  ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "top",
      text = ggplot2::element_text(colour = plot_colours$ink),
      axis.text = ggplot2::element_text(colour = plot_colours$ink)
    )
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
    plot_theme()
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
