test_that("is_pd correctly identifies PD matrices", {
  expect_true(is_pd(pd_cov_matrix()))
  expect_true(is_pd2(pd_cov_matrix()))

  expect_false(is_pd(V))
  expect_false(is_pd2(V))
})

test_that("is_pd() and is_pd2() need a numeric matrix with finite values", {
  text <- matrix(c("a", "b", "b", "d"), nrow = 2)
  infinite <- matrix(c(1, Inf, Inf, 1), nrow = 2)

  expect_snapshot(error = TRUE, {
    is_pd(text)
    is_pd2(text)
    is_pd(matrix(numeric(), 0, 0))
    is_pd(infinite)
    is_pd2(infinite)
  })
})
