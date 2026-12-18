test_that("method_higham() satisfies the bend method contract", {
  expect_bend_method(method_higham())
})

test_that("an iteration of method_higham() is one of Higham's algorithm", {
  eps <- 1e-4
  y <- unname(RG)
  correction <- 0 * y
  for (k in 1:3) {
    r <- y - correction
    eig <- eigen(r, symmetric = TRUE)
    x <- eig$vectors %*% diag(pmax(eig$values, eps)) %*% t(eig$vectors)
    correction <- x - r
    y <- x
    diag(y) <- 1
  }

  expect_warning(
    fit <- bend(
      RG,
      method = method_higham(eps = eps),
      type = "R",
      control = bend_control(max_iter = 3, trace = FALSE)
    ),
    class = "bendR_warning_max_iter"
  )
  expect_equal(unname(fit$result), y)
})

test_that("method_higham() runs past the first positive-definite iterate", {
  fit <- bend(RG, method = method_higham(), type = "R")

  first_pd <- min(fit$trace$iteration[fit$trace$min_eigenvalue > 0])
  expect_lt(first_pd, fit$iterations)
  expect_lte(fit$trace$max_change[fit$iterations + 1L], 1e-8)
})

test_that("method_higham() converges to a unit diagonal and the floor", {
  fit <- bend(RG, method = method_higham(eps = 1e-3), type = "R")

  expect_all_equal(diag(fit$result), 1)
  expect_equal(min(fit$eigenvalues$after), 1e-3, tolerance = 1e-4)
})

test_that("method_higham() finds the nearest correlation matrix", {
  fit <- bend(
    RG,
    method = method_higham(eps = 1e-10, conv_tol = 1e-10),
    type = "R",
    control = bend_control(tol = 1e-12, trace = FALSE)
  )

  expect_equal(unname(fit$result), nearpd_rg_result(), tolerance = 1e-8)
})

test_that("method_higham() bends a covariance matrix on its correlation scale", {
  fit <- bend(V, method = method_higham(), type = "V", control = no_trace)
  expect_equal(diag(fit$result), diag(V))

  sd <- sqrt(diag(V))
  on_correlations <- bend(
    stats::cov2cor(V),
    method = method_higham(),
    type = "R",
    control = no_trace
  )
  expect_equal(fit$result, on_correlations$result * outer(sd, sd))
})

test_that("method_higham() refuses weights that don't move fully", {
  expect_snapshot(
    bend(RG, method = method_higham(), weights = weights_hadamard(se = RG_SE)),
    error = TRUE,
    cnd_class = TRUE
  )
})

test_that("method_higham() needs positive variances", {
  mat <- diag(c(1, -1, 2))
  mat[1, 3] <- mat[3, 1] <- 2
  expect_snapshot(
    bend(mat, method = method_higham(), type = "V"),
    error = TRUE,
    cnd_class = TRUE
  )
})

test_that("method_higham() checks its input", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    method_higham(eps = 0)
    method_higham(eps = 1)
    method_higham(conv_tol = -1)
    method_higham(conv_tol = 2)
  })
})
