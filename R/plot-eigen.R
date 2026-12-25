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
