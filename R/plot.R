#' Plot a bend result
#'
#' Shows how [bend()] changed a matrix, as heat maps of the input, the result
#' or the change, as the changes against their standard errors, as the changes
#' in the variances, or as the eigenvalues before and after bending.
#' `autoplot()` and `plot()` do the same, and need the ggplot2 package.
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
#' @return A ggplot object, which you can change further. As with any ggplot, use
#'   `print()` to draw it inside a loop or a function.
#'
#' @family bending functions
#' @seealso [summary.bend()] for how much bending changed the matrix in
#'   numbers.
#'
#' @examplesIf rlang::is_installed("ggplot2")
#' library(ggplot2)
#'
#' # The input and the result
#' fit <- bend(RG, method_jorjani(), type = "R")
#' autoplot(fit)
#'
#' # Another type, here the changes against the standard errors
#' autoplot(fit, type = "se", se = RG_SE)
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
  bend_plot(x, type, se)
}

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
