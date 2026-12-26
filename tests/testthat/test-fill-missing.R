test_that("fill_missing() returns the filled matrix and marks what it filled", {
  gaps <- with_gaps(V)
  filled <- fill_missing(gaps, fill = fill_zero())

  expect_equal(attr(filled, "missing"), is.na(gaps))
  expect_equal(filled[1, 3], 0)
  expect_equal(filled[!is.na(gaps)], V[!is.na(gaps)])
})

test_that("fill_missing() returns the matrix that bend() starts from", {
  gaps <- with_gaps(V)
  filled <- fill_missing(gaps, fill = fill_mean())
  fit <- bend(gaps, method_jorjani(), fill = fill_mean(), control = no_trace)

  expect_equal(fit$filled, filled, ignore_attr = "missing")
  expect_equal(fit$missing, attr(filled, "missing"))
})

test_that("fill_missing() returns a matrix without missing elements as it is", {
  expect_equal(fill_missing(V, fill = fill_zero()), V)
})

test_that("fill_missing() detects the type from the known elements", {
  withr::local_options(rlib_message_verbosity = "default")

  gaps <- with_gaps(RG)
  expect_message(
    expect_message(
      filled <- fill_missing(gaps, fill = fill_value(0.5)),
      class = "bendR_message_type"
    ),
    class = "bendR_message_filled"
  )
  expect_equal(filled[1, 3], 0.5)
})

test_that("fill_missing() warns about estimates outside [-1, 1]", {
  mat <- RG
  mat[1, 2] <- mat[2, 1] <- 1.2

  expect_snapshot(cnd_class = TRUE, {
    filled <- fill_missing(mat, fill = fill_zero(), type = "R")
  })
})

test_that("fill_missing() checks its arguments", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    fill_missing(with_gaps(V))
    fill_missing(with_gaps(V), fill = "mean")
    fill_missing(1:3, fill = fill_zero())
    fill_missing(with_gaps(V), fill = fill_zero(), type = "C")
  })
})
