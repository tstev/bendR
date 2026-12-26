test_that("method_scaled_clip() satisfies the bend method contract", {
  expect_bend_method(method_scaled_clip())
})

test_that("method_scaled_clip() floors at eps times the largest eigenvalue", {
  ev <- \(x) eigen(x, symmetric = TRUE, only.values = TRUE)$values
  fit <- bend(V, method = method_scaled_clip(eps = 1e-3), control = no_trace)

  expect_equal(fit$iterations, 1L)
  expect_equal(min(fit$eigenvalues$after), 1e-3 * max(ev(V)))
  expect_equal(max(ev(fit$result)) / min(ev(fit$result)), 1e3)
})

test_that("method_scaled_clip() follows the scale of the matrix", {
  method <- method_scaled_clip()

  expect_equal(
    bend(100 * V, method = method, control = no_trace)$result,
    100 * bend(V, method = method, control = no_trace)$result
  )

  weights <- weights_hadamard(n = W)
  expect_equal(
    bend(
      100 * V,
      method = method,
      weights = weights,
      control = no_trace
    )$result,
    100 * bend(V, method = method, weights = weights, control = no_trace)$result
  )
})

test_that("the floor of method_scaled_clip() comes from the input", {
  ev <- \(x) eigen(x, symmetric = TRUE, only.values = TRUE)$values
  method <- method_scaled_clip(eps = 1e-3)

  floor <- method$init(V)
  expect_equal(floor, 1e-3 * max(ev(V)))

  # a step from another matrix keeps the floor of the input
  out <- method$step(mat = V - 5 * diag(5), state = floor)
  expect_equal(out$state, floor)
  expect_equal(min(ev(out$target)), floor)
})

test_that("method_scaled_clip() reaches max_condition with weights", {
  fit <- bend(
    V,
    method = method_scaled_clip(eps = 2e-3),
    weights = weights_hadamard(n = W),
    control = bend_control(max_condition = 1e3, trace = FALSE)
  )

  ev <- fit$eigenvalues$after
  expect_gt(min(ev), 0)
  expect_lte(max(ev) / min(ev), 1e3)
})

test_that("method_scaled_clip() needs a positive eigenvalue", {
  expect_snapshot(
    bend(-diag(3), method = method_scaled_clip(), type = "V"),
    error = TRUE,
    cnd_class = TRUE
  )
})

test_that("method_scaled_clip() checks its input", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    method_scaled_clip(eps = -1)
    method_scaled_clip(eps = 1)
  })
})
