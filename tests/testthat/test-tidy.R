test_that("tidy() has one row per pair of traits", {
  fit <- bend(RG, method_jorjani(), type = "R", control = no_trace)
  out <- tidy(fit)

  expect_named(out, c("row", "col", "input", "result", "change", "filled"))
  expect_equal(nrow(out), 14 * 13 / 2)
  expect_equal(levels(out$row), rownames(RG))
  where <- cbind(as.character(out$row), as.character(out$col))
  expect_equal(out$input, RG[where])
  expect_equal(out$result, fit$result[where])
  expect_equal(out$change, (fit$result - RG)[where])
  expect_all_true(is.na(out$filled))
})

test_that("tidy() gives a covariance matrix as correlations or covariances", {
  fit <- bend(V, method_jorjani(), control = no_trace)
  # the pairs of the upper triangle, row by row
  by_row <- \(x) t(x)[lower.tri(x)]

  cors <- tidy(fit)
  expect_equal(cors$input, by_row(stats::cov2cor(V)))
  expect_equal(cors$result, by_row(stats::cov2cor(fit$result)))

  covs <- tidy(fit, "covariances")
  expect_equal(as.character(covs$row[1:5]), c("1", "1", "1", "1", "2"))
  expect_equal(as.character(covs$col[1:5]), c("2", "3", "4", "5", "3"))
  expect_equal(covs$input, by_row(V))
  expect_equal(covs$change, by_row(fit$result - V))
})

test_that("tidy() gives the fill of missing elements, which have no change", {
  fit <- bend(
    with_gaps(V),
    method_jorjani(),
    fill = fill_value(0.5),
    control = no_trace
  )
  is_filled <- \(x) x$row == "1" & x$col == "3"

  cors <- tidy(fit)
  gap <- cors[is_filled(cors), ]
  expect_equal(gap$filled, 0.5)
  expect_equal(gap$result, stats::cov2cor(fit$result)[1, 3])
  expect_equal(c(gap$input, gap$change), c(NA_real_, NA_real_))
  expect_all_true(is.na(cors$filled[!is_filled(cors)]))

  covs <- tidy(fit, "covariances")
  expect_equal(covs$filled[is_filled(covs)], fit$filled[1, 3])
})

test_that("tidy() gives the variances and the eigenvalues", {
  fit <- bend(V, method_jorjani(), control = no_trace)

  expect_equal(
    tidy(fit, "variances"),
    data.frame(
      trait = factor(1:5),
      before = diag(V),
      after = diag(fit$result),
      relative = diag(fit$result) / diag(V) - 1
    )
  )
  expect_equal(
    tidy(fit, "eigen"),
    data.frame(
      rank = 1:5,
      before = fit$eigenvalues$before,
      after = fit$eigenvalues$after
    )
  )
})

test_that("tidy() has NA where a variance isn't positive", {
  mat <- V
  mat[1, 1] <- -5
  fit <- bend(mat, method_jorjani(), control = no_trace)

  cors <- tidy(fit)
  expect_equal(is.na(cors$input), cors$row == "1")
  expect_equal(is.na(tidy(fit, "variances")$relative), 1:5 == 1)
})

test_that("tidy() has one row per pair of traits for each bend", {
  sens <- bend_sensitivity(V, method_jorjani(), weights = two_weights())
  out <- tidy(sens)

  expect_equal(out$bend, rep(1:2, each = 10))
  expect_equal(out$weights, rep(c("none", "records"), each = 10))
  second <- tidy(bend(V, method_jorjani(), weights = weights_hadamard(n = W)))
  expect_equal(out$result[out$bend == 2], second$result)
  expect_equal(out$change[out$bend == 2], second$change)
})

test_that("tidy() checks its arguments", {
  fit <- bend(RG, method_jorjani(), type = "R", control = no_trace)
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    tidy(fit, "variances")
    tidy(fit, "covariances")
    tidy(fit, "trace")
  })
  expect_error(tidy(fit, "eigen", 1), class = "rlib_error_dots_nonempty")
})

test_that("one trait has a variance but no pairs in tidy()", {
  fit <- bend(matrix(-1), method_jorjani(), type = "V", control = no_trace)
  expect_equal(nrow(tidy(fit)), 0)
  expect_equal(nrow(tidy(fit, "variances")), 1)
})

test_that("tidy_matrix() has every pair of a symmetric matrix once", {
  x <- matrix(c(1, 2, NA, 2, 4, 5, NA, 5, 6), 3)
  dimnames(x) <- list(c("b", "a", "c"), c("b", "a", "c"))
  labels <- \(x) factor(x, levels = c("b", "a", "c"))

  expect_equal(
    tidy_matrix(x),
    data.frame(
      row = labels(c("b", "b", "b", "a", "a", "c")),
      col = labels(c("b", "a", "c", "a", "c", "c")),
      value = c(1, 2, NA, 4, 5, 6)
    )
  )
  expect_equal(tidy_matrix(x, diag = FALSE)$value, c(2, NA, 5))
})

test_that("tidy_matrix() checks its input", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    tidy_matrix(matrix(1:4, 2))
    tidy_matrix(bend(V, method_jorjani()))
    tidy_matrix(V, diag = NA)
  })
})
