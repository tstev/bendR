#' Plot a symmetric matrix
#'
#' Draws one matrix as a heat map, for example the estimates before you bend
#' them. For a result of [bend()], [`plot()`][plot.bend()] shows the matrix
#' before and after bending. It needs the ggplot2 package.
#'
#' The plot shows the lower triangle and the diagonal, with the rows in the same
#' order as in the printed matrix. Negative values are purple and positive
#' values amber, darker the further they are from 0. With at most 15 traits, the
#' values are printed in the tiles. A missing element is an empty tile with a
#' dashed outline.
#'
#' The values are shown as they are in `x`. To compare the covariances of traits
#' with different units, plot the correlations, `cov2cor(x)`. To see how two
#' matrices differ, plot `x - y`.
#'
#' @section The diagonal:
#'
#' The diagonal has the same colour scale as the other elements. That hides the
#' other elements when the diagonal is much larger, such as the variances of a
#' covariance matrix. It says nothing when all its values are 1, as in a
#' correlation matrix. With `diag_fill` the diagonal gets one colour of its own
#' and doesn't affect the colours of the other elements.
#'
#' You can put other values on the diagonal of `x` first, such as the
#' heritabilities on that of the genetic correlations; see the examples.
#'
#' @param x A symmetric numeric matrix. It may contain `NA`.
#' @param diag_fill The colour of the diagonal, such as `"grey85"`. With `NULL`,
#'   the default, the colours of the diagonal follow its values.
#' @param limit The absolute value with the darkest colour, a positive number.
#'   The colours run from `-limit` to `limit`. `NULL`, the default, uses the
#'   largest absolute value in the plot, without the diagonal when it has a
#'   `diag_fill`. Give the same `limit` to plots that you want to compare. A
#'   larger value also gets the darkest colour, with a dark outline.
#'
#' @return A ggplot object, which you can change further.
#'
#' @family matrix tools
#' @seealso [tidy_matrix()] for the same matrix as a data frame, for your own
#'   plots.
#'
#' @examplesIf rlang::is_installed("ggplot2")
#' plot_matrix(V)
#'
#' # Genetic correlations, with the heritabilities on the diagonal
#' x <- RG
#' diag(x) <- ren_traits$heritability
#' plot_matrix(x, diag_fill = "grey85")
#'
#' # The phenotypic minus the genetic correlations
#' plot_matrix(RP - RG, limit = 1)
#'
#' @export
plot_matrix <- function(x, diag_fill = NULL, limit = NULL) {
  rlang::check_installed("ggplot2", "to plot a matrix.")
  check_symmetric_matrix(x, allow_na = TRUE)
  check_numeric(x, allow_na = TRUE)
  check_colour(diag_fill)
  if (!is.null(limit)) {
    check_positive_number(limit)
  }

  pairs <- tidy_matrix(x)
  data <- heatmap_data(pairs, pairs$value)
  if (is.null(limit)) {
    on_scale <- is.null(diag_fill) | data$row != data$col
    limit <- colour_limit(data$value[on_scale])
  }
  bound <- format_number(limit, 3)

  plot_heatmap(
    data,
    limits = c(-limit, limit),
    show_values = nrow(x) <= 15,
    outside = sprintf("Outside [-%s, %s]", bound, bound),
    format = format_tiles,
    diag_fill = diag_fill
  ) +
    ggplot2::labs(fill = "Value")
}

check_colour <- function(
  x,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  rlang::check_string(x, allow_null = TRUE, arg = arg, call = call)
  if (is.null(x)) {
    return(invisible(NULL))
  }

  is_colour <- !inherits(try(grDevices::col2rgb(x), silent = TRUE), "try-error")
  if (!is_colour) {
    cli::cli_abort(
      c(
        "{.arg {arg}} must be a colour.",
        "x" = "R doesn't know the colour {.val {x}}.",
        "i" = "Use a name from {.fn colours} or a code such as {.val #D9D9D9}."
      ),
      call = call
    )
  }
  invisible(NULL)
}

# the values of the tiles, with as many decimals as the largest one needs for
# 3 digits: 1.00 and 0.44, or 100 and 45. A value that would then look like 0,
# or is too long for a tile, gets its own notation
format_tiles <- function(x) {
  size <- abs(x)
  largest <- max(size)
  decimals <- if (largest == 0) {
    2
  } else if (largest >= 1) {
    max(0, 2 - floor(log10(largest)))
  } else {
    2 - ceiling(log10(largest))
  }

  # adding 0 turns -0 into 0
  text <- sprintf("%.*f", as.integer(decimals), round(x, decimals) + 0)
  # small correlations may look like 0, as in the other plots
  own <- size >= 1e5 | (largest >= 10 & size > 0 & round(size, decimals) == 0)
  text[own] <- format_number(x[own], 2)
  text
}
