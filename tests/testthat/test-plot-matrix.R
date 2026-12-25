test_that("plot_matrix() shows the lower triangle and the diagonal as they are", {
  skip_if_not_installed("ggplot2")
  p <- plot_matrix(V)
  tiles <- ggplot2::get_layer_data(p)
  expect_equal(nrow(tiles), 5 * 6 / 2)
  expect_equal(p$data$value, V[lower.tri(V, diag = TRUE)])
  # the first trait is at the top
  y_axis <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y
  expect_equal(y_axis$get_labels(), as.character(5:1))
})

test_that("the colours of plot_matrix() are symmetric around 0", {
  skip_if_not_installed("ggplot2")
  limits <- function(p) p$scales$get_scales("fill")$limits
  x <- matrix(c(9, -2, 1, -2, 8, 0, 1, 0, 7), 3)

  expect_equal(limits(plot_matrix(x)), c(-9, 9))
  expect_equal(limits(plot_matrix(x, limit = 20)), c(-20, 20))
  # the diagonal doesn't affect the scale when it has its own colour
  expect_equal(limits(plot_matrix(x, diag_fill = "grey85")), c(-2, 2))
  # nothing to scale by
  expect_equal(limits(plot_matrix(matrix(0, 2, 2))), c(-1, 1))
  expect_equal(limits(plot_matrix(matrix(5), diag_fill = "grey85")), c(-1, 1))
})

test_that("plot_matrix() gives the diagonal the colour of `diag_fill`", {
  skip_if_not_installed("ggplot2")
  p <- plot_matrix(V, diag_fill = "grey85")
  diagonal <- ggplot2::get_layer_data(p, 2)
  expect_equal(nrow(diagonal), 5)
  expect_all_equal(diagonal$fill, "grey85")

  # and keeps the traits in order, though the first has no tile in the first
  # layer
  y_axis <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y
  expect_equal(y_axis$get_labels(), as.character(5:1))
})

test_that("plot_matrix() outlines missing values and those above `limit`", {
  skip_if_not_installed("ggplot2")
  x <- V
  x[1, 2] <- x[2, 1] <- NA
  p <- plot_matrix(x, limit = 95)
  # the first layer has the known values
  expect_equal(nrow(ggplot2::get_layer_data(p, 2)), 1)
  expect_equal(p$layers[[3]]$data$value, rep(100, 5))
})

test_that("plot_matrix() prints values in the tiles of at most 15 traits", {
  skip_if_not_installed("ggplot2")
  expect_length(plot_matrix(diag(15))$layers, 2)
  expect_length(plot_matrix(diag(16))$layers, 1)
})

test_that("format_tiles() has the decimals that the largest value needs", {
  expect_equal(format_tiles(c(1, 0.444, -0.001)), c("1.00", "0.44", "0.00"))
  expect_equal(format_tiles(c(1.03, 0.5)), c("1.03", "0.50"))
  expect_equal(format_tiles(c(0.05, -0.004)), c("0.050", "-0.004"))
  expect_equal(format_tiles(c(100, 44.4)), c("100", "44"))
  expect_equal(format_tiles(0), "0.00")
  # traits with very different units
  expect_equal(format_tiles(c(250000, 90, 0.4)), c("2.5e+05", "90", "0.4"))
})

test_that("plot_matrix() checks its arguments", {
  skip_if_not_installed("ggplot2")
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    plot_matrix(matrix(1:4, 2))
    plot_matrix(V, diag_fill = 1)
    plot_matrix(V, diag_fill = "gray850")
    plot_matrix(V, limit = -1)
  })
})
