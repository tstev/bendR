test_that("bend() stops when a step no longer changes the matrix", {
  # Weighted Schaeffer approaches the PD boundary but stalls just below it:
  # the replacement for a negative eigenvalue shrinks with its square.
  # the stall point is rounding noise, so it differs between platforms
  expect_snapshot(
    fit <- bend(
      V,
      method = method_schaeffer(),
      weights = weights_hadamard(n = W),
      control = no_trace
    ),
    cnd_class = TRUE,
    transform = function(x) {
      x <- sub("iteration [0-9]+", "iteration <n>", x)
      sub("eigenvalue is -?[0-9.]+(e[-+]?[0-9]+)?", "eigenvalue is <x>", x)
    }
  )

  expect_false(fit$converged)
  expect_lt(fit$iterations, bend_control()$max_iter)
  expect_lt(abs(min(fit$eigenvalues$after)), 1e-8)
})

test_that("small negative eigenvalues can end up below tol", {
  expect_snapshot(
    fit <- bend(
      tiny_negative_matrix(),
      method = method_schaeffer(),
      type = "V",
      control = no_trace
    ),
    cnd_class = TRUE
  )
  expect_gt(min(fit$eigenvalues$after), 0)
})

test_that("method_schaeffer() needs a positive eigenvalue", {
  expect_snapshot(
    bend(-diag(3), method = method_schaeffer(), type = "V"),
    error = TRUE,
    cnd_class = TRUE
  )
})

test_that("method_schaeffer() reproduces the published results", {
  schaeffer <- bend(V, method = method_schaeffer(), control = no_trace)
  expect_equal(schaeffer$iterations, 1L)
  expect_equal(as.matrix(schaeffer), schaeffer_result(), tolerance = 1e-6)
})
