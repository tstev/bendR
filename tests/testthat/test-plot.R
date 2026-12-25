test_that("autoplot() shows a covariance matrix on the correlation scale", {
  skip_if_not_installed("ggplot2")
  fit <- bend(V)
  p <- ggplot2::autoplot(fit, type = "result")
  expected <- stats::cov2cor(fit$result)
  expect_equal(p$data$value, expected[lower.tri(expected)])
})

test_that("autoplot() draws the lower triangle without the diagonal", {
  skip_if_not_installed("ggplot2")
  p <- ggplot2::autoplot(bend(V), type = "input")
  tiles <- ggplot2::get_layer_data(p)
  expect_equal(nrow(tiles), 5 * 4 / 2)
  expect_all_true(as.integer(p$data$row) > as.integer(p$data$col))
})

test_that("autoplot() shows the change from the input, without filled elements", {
  skip_if_not_installed("ggplot2")
  mat <- RG
  mat["MAS", "MY305"] <- mat["MY305", "MAS"] <- NA
  fit <- suppressMessages(
    bend(mat, fill = fill_mean(), type = "R"),
    classes = "bendR_message_filled"
  )
  p <- ggplot2::autoplot(fit, type = "difference")
  change <- fit$result - mat
  expect_equal(p$data$value, change[lower.tri(change)])
})

test_that("autoplot() shows the input and the result in two facets", {
  skip_if_not_installed("ggplot2")
  fit <- bend(V)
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
    bend(mat, fill = fill_mean()),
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
  fit <- bend(mat, fill = fill_mean())
  p <- ggplot2::autoplot(fit, type = "input")
  y_axis <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y
  expect_equal(y_axis$get_labels(), c("5", "4", "3", "2"))
})

test_that("autoplot() prints values in the tiles of at most 12 traits", {
  skip_if_not_installed("ggplot2")
  small <- ggplot2::autoplot(bend(V), type = "result")
  large <- ggplot2::autoplot(bend(RG, type = "R"), type = "result")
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
  fit <- bend(V)
  p <- ggplot2::autoplot(fit, type = "eigen")
  points <- ggplot2::get_layer_data(p, 3)
  expect_equal(nrow(points), 2 * 5)
  expect_equal(
    split(p$data$value, p$data$stage),
    list(before = fit$eigenvalues$before, after = fit$eigenvalues$after)
  )
})

test_that("autoplot() checks its arguments and the variances", {
  skip_if_not_installed("ggplot2")
  fit <- bend(V)
  mat <- V
  mat[1, 1] <- -5
  negative <- bend(mat)
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    ggplot2::autoplot(fit, type = "trace")
    ggplot2::autoplot(negative)
  })
  expect_error(
    ggplot2::autoplot(fit, "result", 1),
    class = "rlib_error_dots_nonempty"
  )
})

test_that("plot() draws the plot and returns its input invisibly", {
  skip_if_not_installed("ggplot2")
  withr::local_pdf(NULL)
  fit <- bend(V)
  expect_identical(expect_invisible(plot(fit, type = "eigen")), fit)
})
