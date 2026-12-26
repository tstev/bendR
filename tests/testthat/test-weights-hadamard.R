test_that("weighted bending iterates and moves reliable elements less", {
  weighted <- bend(
    V,
    method_jorjani(),
    weights = weights_hadamard(n = W),
    control = no_trace
  )
  unweighted <- bend(V, method_jorjani(), control = no_trace)

  expect_gt(weighted$iterations, 1L)
  expect_true(weighted$converged)

  # V[1, 2] has the most records (500) of the off-diagonal elements
  change <- abs(weighted$result - V)
  change_unweighted <- abs(unweighted$result - V)
  expect_lt(change[1, 2] / change_unweighted[1, 2], 1)
})

test_that("weights_hadamard() converts and scales weights", {
  # scaled (default): largest multiplier is 1
  expect_equal(weights_hadamard(n = W)$init(V, "V"), min(W) / W)
  expect_equal(weights_hadamard(multipliers = 1 / W)$init(V, "V"), min(W) / W)
  expect_equal(
    weights_hadamard(multipliers = W / 1000)$init(V, "V"),
    W / max(W)
  )

  # unscaled: used as given
  expect_equal(weights_hadamard(n = W, scale = FALSE)$init(V, "V"), 1 / W)
  expect_equal(
    weights_hadamard(multipliers = W / 1000, scale = FALSE)$init(V, "V"),
    W / 1000
  )

  # correlation matrices: zero diagonal, scaled over the off-diagonals
  se <- RG_SE
  diag(se) <- 0.5
  w_se <- weights_hadamard(se = se)$init(RG, "R")
  off <- se^2
  diag(off) <- 0
  expect_all_equal(diag(w_se), 0)
  expect_equal(w_se, off / max(off))

  # multipliers give the same bending as the counts they come from
  from_multipliers <- weights_hadamard(multipliers = 1 / W)
  expect_equal(
    bend(
      V,
      method_jorjani(),
      weights = from_multipliers,
      control = no_trace
    )$result,
    bend(
      V,
      method_jorjani(),
      weights = weights_hadamard(n = W),
      control = no_trace
    )$result
  )
})

test_that("the diagonal of n is only needed for covariance matrices", {
  n <- matrix(100, nrow(RG), ncol(RG))
  diag(n) <- 0
  fit <- bend(
    RG,
    method_jorjani(),
    weights = weights_hadamard(n = n),
    control = no_trace
  )
  expect_true(fit$converged)

  n_v <- W
  diag(n_v) <- 0
  expect_snapshot(
    bend(V, method_jorjani(), weights = weights_hadamard(n = n_v), type = "V"),
    error = TRUE,
    cnd_class = TRUE
  )
})

test_that("filled elements get the fill multiplier", {
  missing <- is.na(with_gaps(V))
  n <- with_gaps(W)
  others <- replace(1 / W, missing, 0)

  w <- weights_hadamard(n = n)$init(V, "V", missing)
  expect_all_equal(w[missing], 1)
  expect_equal(w[!missing], (others / max(others))[!missing])

  w <- weights_hadamard(n = replace(n, missing, 0), fill_multiplier = 0.5)
  expect_all_equal(w$init(V, "V", missing)[missing], 0.5)

  fixed <- weights_hadamard(n = n, fill_multiplier = 0)
  fit <- bend(
    with_gaps(V),
    method_jorjani(),
    weights = fixed,
    fill = fill_zero()
  )
  expect_equal(fit$result[1, 3], 0)
})

test_that("the filled elements are matched to the weights by name", {
  gaps <- with_gaps(RG, cbind(1, 4))
  shuffled <- rev(rownames(RG))
  se <- with_gaps(RG_SE, cbind(1, 4))[shuffled, shuffled]

  fit <- bend(
    gaps,
    method_jorjani(),
    weights = weights_hadamard(se = se),
    fill = fill_zero()
  )
  same <- bend(
    gaps,
    method = method_jorjani(),
    weights = weights_hadamard(se = with_gaps(RG_SE, cbind(1, 4))),
    fill = fill_zero()
  )
  expect_equal(fit$result, same$result)
})

test_that("weights can only be missing at the filled elements", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    bend(
      with_gaps(V),
      method = method_jorjani(),
      weights = weights_hadamard(n = with_gaps(W, cbind(2, 5))),
      fill = fill_zero()
    )
  })
})

test_that("weights_hadamard() checks its input", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    weights_hadamard()
    weights_hadamard(multipliers = W, n = W)
    weights_hadamard(n = -W)
    weights_hadamard(n = W, fill_multiplier = 2)
    bend(V, method_jorjani(), weights = weights_hadamard(n = W * 0))
    weights_hadamard(n = W, scale = "yes")
    bend(V, method_jorjani(), weights = weights_hadamard(n = W[1:2, 1:2]))
    bend(V, method_jorjani(), weights = weights_hadamard(multipliers = W * 0))
  })
})
