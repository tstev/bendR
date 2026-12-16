test_that("cor2cov is inverse of cov2cor", {
  original <- pd_cov_matrix()

  cor_mat <- stats::cov2cor(original)

  recovered <- expect_no_error(cor2cov(cor_mat, diag(original)))

  expect_equal(recovered, original, tolerance = 1e-10)
})

test_that("cor2cov() checks the variances", {
  expect_snapshot(error = TRUE, {
    cor2cov(diag(2), c(1, -1))
    cor2cov(diag(2), diag(2))
    cor2cov(diag(2), c(1, 2, 3))
  })
})
