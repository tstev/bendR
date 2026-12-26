test_that("method_jorjani() reproduces the published results", {
  fit <- bend(V, method_jorjani(), control = no_trace)

  expect_equal(fit$iterations, 1L)
  expect_equal(as.matrix(fit), jorjani_result(), tolerance = 1e-3)

  weighted <- bend(
    V,
    method_jorjani(),
    weights = weights_hadamard(n = W),
    control = no_trace
  )
  expect_equal(
    as.matrix(weighted),
    jorjani_weighted_result(),
    tolerance = 1e-3
  )
})

test_that("bending matches the mbend reference results", {
  weighted <- bend(
    V,
    method_jorjani(),
    weights = weights_hadamard(n = W),
    control = no_trace
  )
  expect_equal(weighted$result, mbend_weighted_result(), tolerance = 1e-8)

  expect_equal(
    bend(V, method_jorjani(), control = no_trace)$result,
    mbend_unweighted_result(),
    tolerance = 1e-8
  )
})

test_that("method_jorjani() floors a correlation matrix at 2 * eps and rescales the trace", {
  eps <- 1e-4
  mat <- unname(RG)
  eig <- eigen(mat, symmetric = TRUE)

  floored <- pmax(eig$values, 2 * eps)
  rescaled <- floored * (sum(eig$values) / sum(floored))
  expected <- eig$vectors %*% diag(rescaled) %*% t(eig$vectors)

  expect_equal(unname(jorjani_target(mat, eps, "R")), expected)
})

test_that("method_jorjani() checks its input", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    method_jorjani(eps = -1)
  })
})
