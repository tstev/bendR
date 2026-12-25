test_that("autoplot() shows a covariance matrix on the correlation scale", {
  skip_if_not_installed("ggplot2")
  fit <- bend(V, method_jorjani())
  p <- ggplot2::autoplot(fit, type = "result")
  expected <- stats::cov2cor(fit$result)
  expect_equal(p$data$value, expected[lower.tri(expected)])
})

test_that("autoplot() draws the lower triangle without the diagonal", {
  skip_if_not_installed("ggplot2")
  p <- ggplot2::autoplot(bend(V, method_jorjani()), type = "input")
  tiles <- ggplot2::get_layer_data(p)
  expect_equal(nrow(tiles), 5 * 4 / 2)
  expect_all_true(as.integer(p$data$row) > as.integer(p$data$col))
})

test_that("autoplot() shows the change from the input, without filled elements", {
  skip_if_not_installed("ggplot2")
  mat <- RG
  mat["MAS", "MY305"] <- mat["MY305", "MAS"] <- NA
  fit <- suppressMessages(
    bend(mat, method_jorjani(), fill = fill_mean(), type = "R"),
    classes = "bendR_message_filled"
  )
  p <- ggplot2::autoplot(fit, type = "difference")
  change <- fit$result - mat
  expect_equal(p$data$value, change[lower.tri(change)])
})

test_that("autoplot() shows the input and the result in two facets", {
  skip_if_not_installed("ggplot2")
  fit <- bend(V, method_jorjani())
  p <- ggplot2::autoplot(fit)
  tiles <- ggplot2::get_layer_data(p)
  expect_equal(nlevels(tiles$PANEL), 2)
  expect_equal(
    split(p$data$value, p$data$matrix),
    list(
      Input = stats::cov2cor(V)[lower.tri(V)],
      Result = stats::cov2cor(fit$result)[lower.tri(V)]
    )
  )
})

test_that("autoplot() outlines missing elements and correlations outside [-1, 1]", {
  skip_if_not_installed("ggplot2")
  mat <- V
  mat[4, 2] <- mat[2, 4] <- NA
  mat[5, 1] <- mat[1, 5] <- 103
  fit <- suppressMessages(
    bend(mat, method_jorjani(), fill = fill_mean()),
    classes = "bendR_message_filled"
  )
  p <- ggplot2::autoplot(fit, type = "input")
  expect_equal(nrow(ggplot2::get_layer_data(p, 1)), 9)
  expect_equal(nrow(ggplot2::get_layer_data(p, 2)), 1)
  expect_equal(p$layers[[3]]$data$value, 103 / sqrt(V[1, 1] * V[5, 5]))
})

test_that("autoplot() keeps the order of the traits when elements are missing", {
  skip_if_not_installed("ggplot2")
  # the second trait has one tile in its row, that of the missing element
  mat <- V
  mat[1, 2] <- mat[2, 1] <- NA
  fit <- bend(mat, method_jorjani(), fill = fill_mean())
  p <- ggplot2::autoplot(fit, type = "input")
  y_axis <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y
  expect_equal(y_axis$get_labels(), c("5", "4", "3", "2"))
})

test_that("autoplot() prints values in the tiles of at most 12 traits", {
  skip_if_not_installed("ggplot2")
  small <- ggplot2::autoplot(bend(V, method_jorjani()), type = "result")
  large <- ggplot2::autoplot(
    bend(RG, method_jorjani(), type = "R"),
    type = "result"
  )
  expect_equal(ggplot2::get_layer_data(small, 2)$label[1], "0.87")
  expect_length(large$layers, 1)
})

test_that("text_colour() picks the text colour with the higher contrast", {
  expect_equal(
    text_colour(c(-1, 0, 1), c(-1, 1)),
    c(plot_colours$paper, plot_colours$ink, plot_colours$paper)
  )
})

test_that("autoplot() shows the eigenvalues before and after bending", {
  skip_if_not_installed("ggplot2")
  fit <- bend(V, method_jorjani())
  p <- ggplot2::autoplot(fit, type = "eigen")
  points <- ggplot2::get_layer_data(p, 3)
  expect_equal(nrow(points), 2 * 5)
  expect_equal(
    split(p$data$value, p$data$stage),
    list(before = fit$eigenvalues$before, after = fit$eigenvalues$after)
  )
})

test_that("autoplot() shows the changes against the standard errors", {
  skip_if_not_installed("ggplot2")
  fit <- bend(RG, method_jorjani(), type = "R", control = no_trace)
  p <- ggplot2::autoplot(fit, type = "se", se = RG_SE)
  u <- upper.tri(RG)
  expect_equal(p$data$se, RG_SE[u])
  expect_equal(p$data$change, abs(fit$result - RG)[u])

  # the counts are those of summary()
  s <- summary(fit, se = RG_SE)$se
  expect_equal(
    as.vector(table(p$data$group)),
    c(s$over_2, s$n - s$over_2, s$n_zero)
  )
  expect_equal(
    p$labels$title,
    "7 of 89 elements changed by more than 2 standard errors"
  )

  # the largest of the 7 are labelled
  labels <- p$layers[[4]]$data
  expect_equal(nrow(labels), 5)
  expect_equal(labels$label[1], "FSTC, CI")
})

test_that("autoplot() standardises (co)variances and their standard errors", {
  skip_if_not_installed("ggplot2")
  fit <- bend(V, method_jorjani(), control = no_trace)
  p <- ggplot2::autoplot(fit, type = "se", se = matrix(2, 5, 5))
  size <- sqrt(outer(diag(V), diag(V)))
  u <- upper.tri(V, diag = TRUE)
  expect_equal(p$data$se, (2 / size)[u])
  expect_equal(p$data$change, (abs(fit$result - V) / size)[u])
  expect_equal(p$data$label[1:3], c("1", "1, 2", "2"))
})

test_that("autoplot() leaves the filled elements out of the changes", {
  skip_if_not_installed("ggplot2")
  fit <- bend(
    with_gaps(RG),
    method_jorjani(),
    fill = fill_zero(),
    type = "R",
    control = no_trace
  )
  p <- ggplot2::autoplot(fit, type = "se", se = RG_SE)
  expect_equal(nrow(p$data), sum(!fit$missing & upper.tri(RG)))
})

test_that("autoplot() shows the standard errors when nothing changed", {
  skip_if_not_installed("ggplot2")
  fit <- bend(pd_cov_matrix(), method_jorjani(), type = "V", control = no_trace)
  n <- nrow(fit$result)
  p <- ggplot2::autoplot(fit, type = "se", se = matrix(0.1, n, n))
  expect_all_equal(as.character(p$data$group), "Within 2 SE")
  # the lines are still there
  expect_gt(max(ggplot2::get_layer_data(p, 1)$yend), 0)
})

test_that("autoplot() shows the changes in the variances, the largest first", {
  skip_if_not_installed("ggplot2")
  withr::local_pdf(NULL)
  mat <- diag(c(10, 20, 30, 40))
  dimnames(mat) <- list(letters[1:4], letters[1:4])
  fit <- bend(mat, method_jorjani(), type = "V", control = no_trace)
  # the methods of bendR don't lower a variance, but others can
  diag(fit$result) <- c(12, 20, 27, 44)
  p <- ggplot2::autoplot(fit, type = "variances")

  # from the bottom of the axis to the top
  expect_equal(as.character(p$data$trait), c("c", "b", "d", "a"))
  expect_equal(p$data$relative, c(-0.1, 0, 0.1, 0.2))
  expect_equal(
    p$data$label,
    c(
      "30 to 27 (-10.0%)",
      "20 (unchanged)",
      "40 to 44 (+10.0%)",
      "10 to 12 (+20.0%)"
    )
  )
  bars <- ggplot2::get_layer_data(p, 1)
  expect_equal(bars$fill == plot_colours$plum, p$data$relative < 0)
  # no label is outside the axis
  expect_no_warning(ggplot2::ggplotGrob(p))
})

test_that("autoplot() has no bar for a variance that wasn't positive", {
  skip_if_not_installed("ggplot2")
  mat <- V
  mat[1, 1] <- -5
  p <- ggplot2::autoplot(
    bend(mat, method_jorjani(), control = no_trace),
    type = "variances"
  )
  expect_equal(nrow(ggplot2::get_layer_data(p, 1)), 4)
  top <- p$data[nrow(p$data), ]
  expect_equal(as.character(top$trait), "1")
  expect_match(top$label, "no percentage", fixed = TRUE)
})

test_that("autoplot() prints the variances of at most 30 traits", {
  skip_if_not_installed("ggplot2")
  layers <- function(n) {
    fit <- bend(diag(n), method_jorjani(), type = "V", control = no_trace)
    length(ggplot2::autoplot(fit, type = "variances")$layers)
  }
  expect_equal(layers(30) - layers(31), 1)
})

test_that("autoplot() checks its arguments and the variances", {
  skip_if_not_installed("ggplot2")
  fit <- bend(V, method_jorjani())
  mat <- V
  mat[1, 1] <- -5
  negative <- bend(mat, method_jorjani())
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    ggplot2::autoplot(fit, type = "trace")
    ggplot2::autoplot(negative)
    ggplot2::autoplot(fit, type = "se")
    ggplot2::autoplot(fit, type = "se", se = matrix(0, 5, 5))
    ggplot2::autoplot(fit, type = "se", se = matrix(1, 2, 2))
    ggplot2::autoplot(fit, type = "eigen", se = matrix(1, 5, 5))
    ggplot2::autoplot(
      bend(RG, method_jorjani(), type = "R"),
      type = "variances"
    )
  })
  expect_error(
    ggplot2::autoplot(fit, "result", NULL, 1),
    class = "rlib_error_dots_nonempty"
  )
})

test_that("plot() returns the same plot as autoplot()", {
  skip_if_not_installed("ggplot2")
  fit <- bend(V, method_jorjani())
  p <- expect_visible(plot(fit, type = "eigen"))
  expect_s3_class(p, "ggplot")
  expect_equal(p$data, ggplot2::autoplot(fit, type = "eigen")$data)
})
