test_that("autoplot() shows the widest ranges of bend_sensitivity() first", {
  skip_if_not_installed("ggplot2")
  sens <- bend_sensitivity(V, method_jorjani(), weights = two_weights())
  p <- ggplot2::autoplot(sens, n = 3)

  range <- sort(sens$range$all[upper.tri(V)], decreasing = TRUE)
  expect_equal(p$data$highest - p$data$lowest, range[1:3])
  # the widest is at the top of the axis
  expect_equal(rev(levels(p$data$label)), as.character(p$data$label))
  expect_equal(as.character(p$data$label[1]), "2, 4")
  expect_equal(p$data$input[1], stats::cov2cor(V)[2, 4])
  expect_equal(
    p$data$reference[1],
    stats::cov2cor(sens$results[[1]]$result)[2, 4]
  )
  expect_equal(
    p$labels$title,
    "Range of the correlations over 2 bends, the 3 widest of 10"
  )
  expect_match(ggplot2::autoplot(sens)$labels$title, "all 10", fixed = TRUE)
})

test_that("autoplot() has no input marker for a filled correlation", {
  skip_if_not_installed("ggplot2")
  sens <- bend_sensitivity(
    with_gaps(RG, cbind(1, 4)),
    method = method_jorjani(),
    fill = trio_places(),
    type = "R"
  )
  p <- ggplot2::autoplot(sens, n = 5)
  markers <- p$layers[[3]]$data

  expect_equal(as.character(p$data$label[1]), "MAS, MY305 (filled)")
  filled <- markers[markers$label == "MAS, MY305 (filled)", ]
  expect_equal(filled$marker, "Reference bend")
  expect_equal(nrow(markers), 2 * 5 - 1)
})

test_that("autoplot() with `bend` draws one of the bends", {
  skip_if_not_installed("ggplot2")
  sens <- bend_sensitivity(
    RG,
    method_jorjani(),
    weights = two_se_weights(),
    type = "R"
  )
  p <- ggplot2::autoplot(sens, bend = 2, type = "se", se = RG_SE)
  alone <- ggplot2::autoplot(sens$results[[2]], type = "se", se = RG_SE)
  expect_equal(p$data, alone$data)
  expect_equal(p$labels$subtitle, "Bend 2, weights: se")
})

test_that("autoplot() of bend_sensitivity() checks its arguments", {
  skip_if_not_installed("ggplot2")
  sens <- bend_sensitivity(V, method_jorjani(), weights = two_weights())
  one_trait <- bend_sensitivity(
    matrix(-1),
    method = list(method_jorjani(), method_jorjani(eps = 1)),
    type = "V"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    ggplot2::autoplot(sens, n = 0)
    ggplot2::autoplot(one_trait)
    ggplot2::autoplot(sens, bend = 3)
    ggplot2::autoplot(sens, n = 5, bend = 1)
  })
  expect_error(
    ggplot2::autoplot(sens, typo = 1),
    class = "rlib_error_dots_nonempty"
  )
})

test_that("plot() of bend_sensitivity() returns the same plot as autoplot()", {
  skip_if_not_installed("ggplot2")
  sens <- bend_sensitivity(V, method_jorjani(), weights = two_weights())
  ranges <- expect_visible(plot(sens))
  expect_s3_class(ranges, "ggplot")
  expect_equal(ranges$data, ggplot2::autoplot(sens)$data)
  one_bend <- plot(sens, bend = 2)
  expect_equal(one_bend$data, ggplot2::autoplot(sens, bend = 2)$data)
})
