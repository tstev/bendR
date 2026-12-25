test_that("pool_canonical() keeps the sum and gives positive-definite matrices", {
  fit <- pool(contradicting_parts(), pool_canonical())

  expect_lt(min(eigen(fit$average$line)$values), 0)
  expect_gt(min(eigen(fit$result$line)$values), 0)
  expect_gt(min(eigen(fit$result$plot)$values), 0)
  expect_equal(Reduce(`+`, fit$result), Reduce(`+`, fit$average))
})

test_that("pool_likelihood() finds the matrices behind estimates that agree", {
  names <- c("a", "b", "c")
  truth <- list(
    line = pd_matrix(names, c(0.3, 0.2, 0.4), 0.5),
    block = pd_matrix(names, c(0.1, 0.2, 0.1), 0.3),
    plot = pd_matrix(names, c(0.6, 0.6, 0.5), -0.2)
  )
  block <- kronecker(matrix(1, 2, 2), diag(2))
  line <- kronecker(diag(2), matrix(1, 2, 2))
  fit <- pool(
    exact_parts(truth),
    pool_likelihood(line = line, block = block, plot = diag(4))
  )

  expect_equal(fit$result, truth, tolerance = 1e-3)
})

test_that("pool_likelihood() pools several effects per trait", {
  truth <- list(
    line = pd_matrix(
      c("a", "b", "c", "a_slope", "b_slope"),
      c(0.4, 0.3, 0.5, 0.1, 0.1),
      0.3
    ),
    plot = pd_matrix(c("a", "b", "c"), 0.5, 0.2)
  )
  line <- pool_component(
    K = 1,
    intercept = c(1, 1, 1),
    slope = pool_effect(c(-1, 0, 1), a = "a_slope", b = "b_slope")
  )
  fit <- pool(
    exact_parts(truth, \(x) sub("_slope", "", x)),
    pool_likelihood(line = line, plot = diag(3))
  )

  expect_equal(fit$result, truth, tolerance = 1e-3)
})

test_that("pool_likelihood() refuses estimates with negative eigenvalues", {
  parts <- contradicting_parts()
  parts[[2]]$line["a", "c"] <- parts[[2]]$line["c", "a"] <- 2
  method <- pool_likelihood(line = matrix(1, 3, 3), plot = diag(3))

  expect_snapshot(error = TRUE, cnd_class = TRUE, pool(parts, method))
})

test_that("pool_likelihood() warns when it hasn't converged", {
  method <- pool_likelihood(
    line = matrix(1, 3, 3),
    plot = diag(3),
    max_iter = 2
  )
  expect_snapshot(
    fit <- pool(contradicting_parts(), method),
    cnd_class = TRUE
  )
  expect_identical(fit$converged, FALSE)
})

test_that("pool_likelihood() checks the components", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    pool_likelihood(matrix(1, 3, 3))
    pool_likelihood(line = matrix(1, 3, 3), plot = diag(4))
    pool_likelihood(line = matrix(-1, 3, 3), plot = diag(3))
    pool_likelihood(line = 1, plot = 1)
  })
})

test_that("pool_component() checks the effects", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    pool_component(1, intercept = c(1, 1), slope = c(0, 1))
    pool_component(1, slope = pool_effect(c(0, 1), a = "a_slope"))
    pool_component(diag(2), direct = diag(3))
    pool_effect(c(0, 1))
  })
})

test_that("a pool method and a component print their effects", {
  line <- pool_component(
    K = 1,
    intercept = c(1, 1, 1),
    slope = pool_effect(c(-1, 0, 1), a = "a_slope")
  )
  expect_snapshot({
    line
    pool_likelihood(line = line, plot = diag(3), min_eigenvalue = 0.01)
  })
})
