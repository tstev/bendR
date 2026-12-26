test_that("fill_within_bounds() moves a fill to the nearest bound", {
  mat <- matrix(c(1, 0.8, NA, 0.8, 1, 0.8, NA, 0.8, 1), nrow = 3)
  bounded <- function(value) {
    fill <- fill_within_bounds(fill_value(value))
    fill_missing(mat, fill = fill, type = "R")[c(3, 7)]
  }

  expect_equal(bounded(0), c(0.28, 0.28))
  expect_equal(bounded(0.5), c(0.5, 0.5))
  expect_equal(bounded(1), c(1, 1))
})

test_that("fill_within_bounds() moves a fill between intervals that don't overlap", {
  gaps <- with_gaps(cov2cor(V))
  bounds <- correlation_bounds(gaps)
  bounded <- function(value) {
    fill <- fill_within_bounds(fill_value(value))
    fill_missing(gaps, fill = fill, type = "R")[1, 3]
  }

  expect_gt(bounds$lower[1, 3], bounds$upper[1, 3])
  expect_equal(bounded(0), bounds$upper[1, 3])
  expect_equal(bounded(0.7), 0.7)
  expect_equal(bounded(0.9), bounds$lower[1, 3])
})

test_that("fill_within_bounds() keeps a fill without a shared known trait", {
  mat <- matrix(c(1, NA, NA, NA, 1, NA, NA, NA, 1), nrow = 3)
  filled <- fill_missing(
    mat,
    fill = fill_within_bounds(fill_value(0.9)),
    type = "R"
  )
  expect_all_equal(filled[is.na(mat)], 0.9)
})

test_that("fill_within_bounds() checks its fill method and what it returns", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    fill_within_bounds("mean")
    fill_within_bounds(fill_none())
    bend(
      with_gaps(V),
      method_jorjani(),
      fill = fill_within_bounds(fill_returning(\(mat) mat))
    )
    bend(
      with_gaps(V),
      method = method_jorjani(),
      fill = fill_within_bounds(fill_returning(\(mat) stop("Not today.")))
    )
  })
})
