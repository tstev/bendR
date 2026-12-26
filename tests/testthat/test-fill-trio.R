test_that("fill_trio() fills with the midpoint of the bounds", {
  mat <- matrix(c(1, 0.8, NA, 0.8, 1, 0.8, NA, 0.8, 1), nrow = 3)
  filled <- fill_missing(mat, fill = fill_trio(), type = "R")
  expect_equal(filled[1, 3], 0.64)
  expect_equal(filled[3, 1], 0.64)

  gaps <- with_gaps(RG, rbind(c(1, 4), c(2, 9)))
  bounds <- correlation_bounds(gaps)
  filled <- fill_missing(gaps, fill = fill_trio())
  expect_equal(
    filled[is.na(gaps)],
    ((bounds$lower + bounds$upper) / 2)[is.na(gaps)]
  )
})

test_that("fill_trio() fills between intervals that don't overlap", {
  gaps <- with_gaps(V)
  bounds <- correlation_bounds(cov2cor(gaps))
  fit <- bend(gaps, method_jorjani(), fill = fill_trio(), control = no_trace)

  filled <- cov2cor(fit$filled)[1, 3]
  expect_lt(filled, bounds$lower[1, 3])
  expect_gt(filled, bounds$upper[1, 3])
  expect_gt(min(fit$eigenvalues$after), 0)
})

test_that("fill_trio() fills at other places in the interval", {
  gaps <- with_gaps(RG, rbind(c(1, 4), c(2, 9)))
  bounds <- correlation_bounds(gaps)
  filled <- function(at) fill_missing(gaps, fill = fill_trio(at = at))

  expect_equal(filled("lower")[is.na(gaps)], bounds$lower[is.na(gaps)])
  expect_equal(filled("upper")[is.na(gaps)], bounds$upper[is.na(gaps)])

  drawn <- withr::with_seed(1, filled("random"))
  expect_equal(drawn[1, 4], drawn[4, 1])
  expect_all_true(drawn[is.na(gaps)] >= bounds$lower[is.na(gaps)])
  expect_all_true(drawn[is.na(gaps)] <= bounds$upper[is.na(gaps)])
  expect_snapshot(fill_trio(at = "centre"), error = TRUE, cnd_class = TRUE)
})

test_that("fill_lower(), fill_middle() and fill_upper() are fill_trio()", {
  gaps <- with_gaps(RG, cbind(1, 4))
  filled <- function(fill) fill_missing(gaps, fill = fill)

  expect_equal(filled(fill_lower()), filled(fill_trio(at = "lower")))
  expect_equal(filled(fill_middle()), filled(fill_trio()))
  expect_equal(filled(fill_upper()), filled(fill_trio(at = "upper")))
  expect_equal(fill_upper()$call, quote(fill_trio(at = "upper")))
})
