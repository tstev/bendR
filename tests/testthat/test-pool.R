test_that("the average uses the weights", {
  parts <- contradicting_parts()
  parts[[2]]$line["a", "a"] <- 0.8
  fit <- pool(parts, pool_canonical(), weights = c(100, 300, 50))

  expect_equal(fit$average$line["a", "a"], (100 * 0.4 + 300 * 0.8) / 400)
})

test_that("the units of the traits don't change the correlations", {
  method <- pool_likelihood(line = matrix(1, 3, 3), plot = diag(3))
  parts <- contradicting_parts()
  units <- c(a = 1, b = 100, c = 0.01)
  other <- lapply(parts, \(part) {
    lapply(part, \(m) m * tcrossprod(units[rownames(m)]))
  })

  expect_equal(
    cov2cor(pool(other, method)$result$line),
    cov2cor(pool(parts, method)$result$line),
    tolerance = 1e-3
  )
})

test_that("pool() warns about rows that are never in the same analysis", {
  parts <- contradicting_parts()[-1]
  expect_snapshot(fit <- pool(parts, pool_canonical()), cnd_class = TRUE)

  never <- fit$never_together$line
  expect_identical(sum(never), 2L)
  expect_identical(never["a", "b"], TRUE)
})

test_that("pool() says which rows it can't place", {
  parts <- lapply(contradicting_parts(), \(part) {
    if ("a" %in% rownames(part$line)) {
      names <- c(rownames(part$line), "a_slope")
      part$line <- pd_matrix(names, 0.4, 0.1)
    }
    part
  })

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    pool(parts, pool_canonical())
    pool(parts, pool_likelihood(line = matrix(1, 3, 3), plot = diag(3)))
  })
})

test_that("a trait must have the same effects in all analyses", {
  line <- pool_component(
    K = 1,
    intercept = c(1, 1, 1),
    slope = pool_effect(c(-1, 0, 1), a = "a_slope")
  )
  parts <- contradicting_parts()
  parts[[1]]$line <- pd_matrix(c("a", "b", "a_slope"), 0.4, 0.1)

  expect_snapshot(
    error = TRUE,
    cnd_class = TRUE,
    pool(parts, pool_likelihood(line = line, plot = diag(3)))
  )
})

test_that("pool() checks its input", {
  parts <- contradicting_parts()
  unnamed <- parts
  dimnames(unnamed[[2]]$plot) <- NULL

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    pool(parts)
    pool(parts[[1]], pool_canonical())
    pool(unnamed, pool_canonical())
    pool(parts, pool_canonical(), weights = c(1, 2))
    pool(parts, pool_likelihood(G = matrix(1, 3, 3), E = diag(3)))
  })
})

test_that("pool() has a print method", {
  fit <- pool(contradicting_parts(), pool_canonical())
  expect_snapshot(print(fit))
  expect_invisible(print(fit))
})
