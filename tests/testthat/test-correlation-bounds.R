test_that("correlation_bounds() gives the interval of a trio", {
  mat <- matrix(c(1, 0.8, NA, 0.8, 1, 0.8, NA, 0.8, 1), nrow = 3)
  bounds <- correlation_bounds(mat)

  expect_equal(bounds$lower[1, 3], 0.28)
  expect_equal(bounds$upper[1, 3], 1)
  expect_equal(bounds$lower[3, 1], bounds$lower[1, 3])
  expect_equal(bounds$lower[!is.na(mat)], mat[!is.na(mat)])
  expect_equal(bounds$upper[!is.na(mat)], mat[!is.na(mat)])
})

test_that("correlation_bounds() intersects the intervals of all trios", {
  gaps <- with_gaps(RG, cbind(1, 4))
  bounds <- correlation_bounds(gaps)

  shared <- -c(1, 4)
  middle <- RG[1, shared] * RG[4, shared]
  width <- sqrt((1 - RG[1, shared]^2) * (1 - RG[4, shared]^2))
  expect_equal(bounds$lower[1, 4], max(middle - width))
  expect_equal(bounds$upper[1, 4], min(middle + width))
  expect_equal(dimnames(bounds$lower), dimnames(RG))
})

test_that("correlation_bounds() is -1 to 1 without a shared known trait", {
  mat <- matrix(c(1, NA, NA, NA, 1, NA, NA, NA, 1), nrow = 3)
  bounds <- correlation_bounds(mat)

  expect_all_equal(bounds$lower[is.na(mat)], -1)
  expect_all_equal(bounds$upper[is.na(mat)], 1)
})

test_that("correlation_bounds() gives the gap between intervals that don't overlap", {
  bounds <- correlation_bounds(with_gaps(cov2cor(V)))
  expect_gt(bounds$lower[1, 3], bounds$upper[1, 3])
})

test_that("correlation_bounds() checks its input", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    correlation_bounds(1:3)
    correlation_bounds(with_gaps(V))
  })
})

test_that("correlation_bounds() warns about estimates outside [-1, 1]", {
  mat <- RG
  mat[1, 2] <- mat[2, 1] <- 1.2
  mat[1, 3] <- mat[3, 1] <- NA

  expect_snapshot(cnd_class = TRUE, {
    bounds <- correlation_bounds(mat)
  })
})

test_that("correlation_bounds() counts estimates outside [-1, 1] as -1 or 1", {
  # trait 1 counts as perfectly correlated with trait 2, so its correlation
  # with trait 3 must be 0.8
  mat <- matrix(c(1, 1.5, NA, 1.5, 1, 0.8, NA, 0.8, 1), nrow = 3)
  bounds <- suppressWarnings(
    correlation_bounds(mat),
    classes = "bendR_warning_out_of_range"
  )
  expect_equal(bounds$lower[1, 3], 0.8)
  expect_equal(bounds$upper[1, 3], 0.8)
})
