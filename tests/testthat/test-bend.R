test_that("trace = TRUE keeps the iteration trace", {
  fit <- bend(
    V,
    method = method_jorjani(),
    weights = weights_hadamard(n = W),
    control = bend_control(trace = TRUE)
  )
  h <- fit$trace

  expect_named(
    h,
    c(
      "iteration",
      "min_eigenvalue",
      "condition",
      "max_change",
      "distance",
      "relative_distance",
      "weighted_distance"
    )
  )
  expect_equal(h$iteration, 0:fit$iterations)

  # row 0 describes the input, the last row the result
  expect_equal(h$min_eigenvalue[1], min(fit$eigenvalues$before))
  expect_equal(h$distance[1], 0)
  expect_equal(h$min_eigenvalue[nrow(h)], min(fit$eigenvalues$after))
  expect_equal(h$distance[nrow(h)], sqrt(sum((fit$result - V)^2)))
  expect_all_true(h$max_change[-1] > 0)

  # PD input: only the input row
  pd <- bend(
    pd_cov_matrix(),
    method_jorjani(),
    control = bend_control(trace = TRUE)
  )
  expect_equal(nrow(pd$trace), 1L)
})

test_that("the trace has the condition number", {
  fit <- bend(
    V,
    method = method_jorjani(),
    weights = weights_hadamard(n = W),
    control = bend_control(trace = TRUE)
  )
  h <- fit$trace
  pd <- h$min_eigenvalue > 0

  expect_all_true(is.na(h$condition[!pd]))
  expect_all_true(h$condition[pd] >= 1)
  ev <- fit$eigenvalues$after
  expect_equal(h$condition[nrow(h)], max(ev) / min(ev))

  pd_input <- pd_cov_matrix()
  ev <- eigen(pd_input, symmetric = TRUE, only.values = TRUE)$values
  fit <- bend(pd_input, method_jorjani(), control = bend_control(trace = TRUE))
  expect_equal(fit$trace$condition, max(ev) / min(ev))
})

test_that("the trace has the relative distance", {
  control <- bend_control(trace = TRUE)
  fit <- bend(
    V,
    method_jorjani(),
    weights = weights_hadamard(n = W),
    control = control
  )
  h <- fit$trace
  delta <- fit$result - V

  expect_equal(h$relative_distance[1], 0)
  expect_equal(
    h$relative_distance[nrow(h)],
    sqrt(sum(delta^2)) / sqrt(sum(V^2))
  )
  expect_equal(h$relative_distance, h$distance / sqrt(sum(V^2)))
})

test_that("the eigenvalues before are those of the input, before capping", {
  control <- bend_control(max_correlation = 0.8, trace = FALSE)
  fit <- bend(RG, method_jorjani(), control = control)
  ev <- \(x) eigen(x, symmetric = TRUE, only.values = TRUE)$values

  expect_equal(fit$eigenvalues$before, ev(RG))
  expect_equal(fit$eigenvalues$after, ev(fit$result))
})

test_that("the trace has the weighted distance", {
  unweighted <- bend(V, method_jorjani(), control = bend_control(trace = TRUE))
  expect_equal(unweighted$trace$weighted_distance, unweighted$trace$distance)

  fit <- bend(
    V,
    method = method_jorjani(),
    weights = weights_hadamard(n = W),
    control = bend_control(trace = TRUE)
  )
  w <- min(W) / W
  expect_equal(fit$trace$weighted_distance[1], 0)
  expect_equal(
    fit$trace$weighted_distance[nrow(fit$trace)],
    sqrt(sum((fit$result - V)^2 / w))
  )

  # weights of 0 are fixed and left out
  fixed <- 1 / W
  fixed[1, 2] <- fixed[2, 1] <- 0
  fit <- bend(
    V,
    method = method_jorjani(),
    weights = weights_hadamard(multipliers = fixed),
    control = bend_control(trace = TRUE)
  )
  free <- fixed > 0
  fixed <- fixed / max(fixed)
  expect_equal(fit$result[1, 2], V[1, 2])
  expect_equal(
    fit$trace$weighted_distance[nrow(fit$trace)],
    sqrt(sum((fit$result - V)[free]^2 / fixed[free]))
  )

  custom <- new_weight_method(
    init = \() NULL,
    update = \(mat, target) (mat + target) / 2
  )
  fit <- bend(
    V,
    method_jorjani(),
    weights = custom,
    control = bend_control(trace = TRUE)
  )
  expect_all_true(is.na(fit$trace$weighted_distance))
})

test_that("the result keeps the input, the filled matrix and what was missing", {
  gaps <- with_gaps(V)
  fit <- bend(gaps, method_jorjani(), fill = fill_value(0.5))

  expect_equal(fit$input, gaps)
  expect_equal(fit$missing, is.na(gaps))
  expect_equal(fit$filled[1, 3], 0.5 * sqrt(V[1, 1] * V[3, 3]))
  expect_equal(fit$filled[!fit$missing], V[!fit$missing])
  expect_equal(fit$fill, quote(fill_value(0.5)))
  expect_equal(
    fit$eigenvalues$before,
    eigen(fit$filled, symmetric = TRUE, only.values = TRUE)$values
  )

  complete <- bend(V, method_jorjani())
  expect_equal(complete$input, V)
  expect_null(complete$missing)
  expect_null(complete$filled)
  expect_equal(complete$fill, quote(fill_none()))
})

test_that("the distances of the trace leave out the filled elements", {
  gaps <- with_gaps(V)
  fit <- bend(
    gaps,
    method_jorjani(),
    weights = weights_hadamard(n = W),
    fill = fill_zero()
  )
  last <- fit$trace[nrow(fit$trace), ]
  known <- !fit$missing
  change <- (fit$result - fit$filled)[known]

  expect_gt(abs(fit$result[1, 3] - fit$filled[1, 3]), 1)
  expect_equal(last$distance, sqrt(sum(change^2)))
  expect_equal(
    last$relative_distance,
    last$distance / sqrt(sum(V[known]^2))
  )
  w <- (1 / W) / max(1 / W)
  expect_equal(last$weighted_distance, sqrt(sum(change^2 / w[known])))
})

test_that("type is detected and correlation matrices keep a unit diagonal", {
  fit <- bend(
    RG,
    method = method_jorjani(),
    weights = weights_hadamard(se = pmax(RG_SE, 0.1)),
    control = no_trace
  )

  expect_equal(fit$type, "R")
  expect_true(fit$converged)
  expect_all_equal(diag(fit$result), 1)
})

test_that("correlation matrices with names can be bent", {
  unnamed <- unname(RG)
  named <- unnamed
  dimnames(named) <- rep(list(paste0("t", seq_len(nrow(unnamed)))), 2)

  fit <- bend(named, method_jorjani(), control = no_trace)
  expect_equal(fit$type, "R")
  expect_equal(dimnames(fit$result), dimnames(named))
  expect_equal(
    unname(fit$result),
    bend(unnamed, method_jorjani(), control = no_trace)$result
  )
  expect_equal(
    bend(named, method_jorjani(), type = "R", control = no_trace)$result,
    fit$result
  )
})

test_that("multipliers are matched to the matrix by name", {
  nm <- paste0("t", 1:5)
  named <- V
  dimnames(named) <- list(nm, nm)
  n <- W
  dimnames(n) <- list(nm, nm)
  bend_with <- function(n) {
    bend(
      named,
      method_jorjani(),
      weights = weights_hadamard(n = n),
      control = no_trace
    )$result
  }
  expected <- bend_with(n)

  expect_equal(bend_with(n[5:1, 5:1]), expected)
  # unnamed: matched by position
  expect_equal(bend_with(unname(W)), expected)

  other <- n
  dimnames(other) <- list(paste0("x", 1:5), paste0("x", 1:5))
  expect_snapshot(bend_with(other), error = TRUE, cnd_class = TRUE)
})

test_that("elements with a multiplier of 0 stay fixed in correlation matrices", {
  x <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.6, 0.9, -0.6, 1), nrow = 3)
  keep_12 <- new_weight_method(init = function() {
    w <- matrix(1, 3, 3)
    w[1, 2] <- w[2, 1] <- 0
    w
  })

  fit <- bend(
    x,
    method_jorjani(),
    weights = keep_12,
    type = "R",
    control = no_trace
  )
  expect_true(fit$converged)
  expect_equal(fit$result[1, 2], 0.9)
  expect_equal(diag(fit$result), rep(1, 3))
  fixed <- matrix(FALSE, 3, 3)
  fixed[1, 2] <- fixed[2, 1] <- TRUE
  expect_identical(fit$fixed, fixed)

  # a single number moves the diagonal too, then rescales
  expect_equal(
    bend(RG, method_jorjani(), type = "R", control = no_trace)$iterations,
    1L
  )
})

test_that("no elements are fixed without multipliers of 0, or without multipliers", {
  expect_null(bend(V, method_jorjani(), control = no_trace)$fixed)

  custom <- new_weight_method(
    init = \() NULL,
    update = \(mat, target) (mat + target) / 2
  )
  expect_null(
    bend(V, method_jorjani(), weights = custom, control = no_trace)$fixed
  )
})

test_that("positive_definite and the status use the tolerance of bend()", {
  x <- tiny_negative_matrix()

  # Schaeffer turns -1e-4 into about 1e-8: positive, but below `tol`
  expect_warning(
    fit <- bend(x, method = method_schaeffer(), type = "V", control = no_trace),
    class = "bendR_warning_stalled"
  )
  expect_gt(min(fit$eigenvalues$after), 0)
  expect_false(fit$positive_definite)
  expect_match(
    bend_status(fit$converged, fit$positive_definite, fit$iterations),
    "^Not positive-definite"
  )

  low_tol <- bend(
    x,
    method = method_schaeffer(),
    type = "V",
    control = bend_control(tol = 1e-9, trace = FALSE)
  )
  expect_true(low_tol$positive_definite)
  expect_true(low_tol$converged)
})

test_that("non-convergence is reported", {
  expect_warning(
    fit <- bend(
      V,
      method = method_jorjani(),
      weights = weights_hadamard(multipliers = W * 0, scale = FALSE),
      control = bend_control(max_iter = 5, trace = FALSE)
    ),
    class = "bendR_warning_stalled"
  )

  expect_false(fit$converged)
  expect_lte(fit$iterations, 5L)

  expect_snapshot(
    fit <- bend(
      V,
      method = method_jorjani(),
      weights = weights_hadamard(n = W),
      control = bend_control(max_iter = 2, trace = FALSE)
    ),
    cnd_class = TRUE
  )
  expect_false(fit$converged)
  expect_warning(
    bend(
      V,
      method_jorjani(),
      control = bend_control(max_condition = 2, max_iter = 1)
    ),
    class = "bendR_warning_max_iter"
  )
  expect_warning(
    bend(
      V,
      method_jorjani(),
      control = bend_control(max_condition = 2, max_iter = 1)
    ),
    class = "bendR_warning_not_converged"
  )
})

test_that("the warning points to an outlying weight that dominates", {
  se <- RG_SE
  se["MAS", "MY305"] <- se["MY305", "MAS"] <- 24.1
  expect_snapshot(
    fit <- bend(
      RG,
      method = method_jorjani(),
      weights = weights_hadamard(se = se),
      control = bend_control(max_iter = 20, trace = FALSE)
    ),
    cnd_class = TRUE
  )
  expect_false(fit$converged)
})

test_that("max_condition keeps bending until the matrix is well-conditioned", {
  condition <- function(fit) {
    max(fit$eigenvalues$after) / min(fit$eigenvalues$after)
  }
  control <- bend_control(max_condition = 1e3, trace = FALSE)
  # the largest eigenvalue of V is about 400: eps = 2 * 400 / 1e3
  lambda_max <- max(eigen(V, symmetric = TRUE, only.values = TRUE)$values)

  unweighted <- bend(V, method = method_jorjani(eps = 0.8), control = control)
  expect_true(unweighted$converged)
  expect_equal(condition(unweighted), lambda_max / 0.8)

  method <- method_jorjani(eps = 0.8)
  weights <- weights_hadamard(n = W)
  pd_only <- bend(V, method = method, weights = weights, control = no_trace)
  weighted <- bend(V, method = method, weights = weights, control = control)
  expect_gt(condition(pd_only), 1e3)
  expect_true(weighted$converged)
  expect_gt(weighted$iterations, pd_only$iterations)
  expect_lte(condition(weighted), 1e3)
})

test_that("a method that stops changing the matrix stays above max_condition", {
  condition <- function(fit) {
    max(fit$eigenvalues$after) / min(fit$eigenvalues$after)
  }

  # Schaeffer's method stops changing the matrix once it is PD
  expect_snapshot(
    schaeffer <- bend(
      V,
      method = method_schaeffer(),
      control = bend_control(max_condition = 100, trace = FALSE)
    ),
    cnd_class = TRUE
  )
  expect_false(schaeffer$converged)
  expect_true(is_pd(schaeffer$result))
  expect_lt(schaeffer$iterations, 5L)
  expect_gt(condition(schaeffer), 100)
})

test_that("input that already meets the limits is returned unchanged", {
  pd <- pd_cov_matrix()
  fit <- bend(
    pd,
    method_jorjani(),
    control = bend_control(max_condition = 100, trace = FALSE)
  )

  expect_equal(fit$iterations, 0L)
  expect_equal(fit$result, pd)
})

test_that("digits gives a result that is positive-definite as rounded", {
  smallest <- \(x) min(eigen(x, symmetric = TRUE, only.values = TRUE)$values)
  weights <- weights_hadamard(se = pmax(RP_SE, 0.005))

  # rounding undoes the bend at full precision
  plain <- bend(
    RP,
    method_jorjani(),
    weights = weights,
    type = "R",
    control = no_trace
  )
  expect_lt(smallest(round(plain$result, 4)), 0)

  expect_no_warning(
    fit <- bend(
      RP,
      method = method_jorjani(),
      weights = weights,
      type = "R",
      control = bend_control(digits = 4)
    )
  )
  expect_identical(fit$control$rounding, "decimals")
  expect_equal(fit$result, round(fit$result, 4))
  expect_gt(smallest(fit$result), 0)
  expect_equal(min(fit$eigenvalues$after), smallest(fit$result))
  expect_equal(fit$eigenvalues$before, plain$eigenvalues$before)
  expect_equal(
    fit$trace$min_eigenvalue[nrow(fit$trace)],
    smallest(fit$result)
  )
  # the iterations go on at full precision until the rounded copy passes
  expect_gt(fit$iterations, plain$iterations)
})

test_that("digits are significant digits for a (co)variance matrix", {
  method <- method_scaled_clip()

  fit <- bend(
    V,
    method = method,
    control = bend_control(digits = 4, trace = FALSE)
  )
  expect_identical(fit$control$rounding, "significant")
  expect_equal(fit$result, signif(fit$result, 4))
  expect_gt(min(fit$eigenvalues$after), 0)

  decimals <- bend_control(digits = 1, rounding = "decimals", trace = FALSE)
  fit <- bend(V, method = method, control = decimals)
  expect_equal(fit$result, round(fit$result, 1))
  expect_gt(min(fit$eigenvalues$after), 0)

  # input that needs no bending is rounded too
  pd <- pd_cov_matrix()
  fit <- bend(
    pd,
    method_jorjani(),
    control = bend_control(digits = 3, trace = FALSE)
  )
  expect_equal(fit$iterations, 0L)
  expect_equal(fit$result, signif(pd, 3))

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    bend(V, method_jorjani(), control = bend_control(digits = 0))
  })
})

test_that("digits needs a bend method with a floor that fits", {
  # the default floor of 1e-4 is below what rounding changes
  decimals <- bend_control(digits = 2, rounding = "decimals", trace = FALSE)
  expect_snapshot(cnd_class = TRUE, {
    fit_decimals <- bend(V, method_jorjani(), control = decimals)
    fit_significant <- bend(
      V,
      method = method_jorjani(),
      control = bend_control(digits = 4, trace = FALSE)
    )
  })
  expect_lt(min(fit_decimals$eigenvalues$after), 0)
  expect_lt(min(fit_significant$eigenvalues$after), 0)

  # the floor that the warning gives
  expect_no_warning(
    fit <- bend(
      V,
      method = method_scaled_clip(eps = 1e-4),
      control = bend_control(digits = 4, trace = FALSE)
    )
  )
  expect_gt(min(fit$eigenvalues$after), 0)
})

test_that("max_correlation caps absolute correlations", {
  off <- \(x) x[upper.tri(x)]
  control <- bend_control(max_correlation = 0.8, trace = FALSE)

  expect_gt(max(abs(off(RG))), 0.8)
  fit <- bend(RG, method_jorjani(), control = control)
  expect_true(fit$converged)
  expect_true(is_pd(fit$result))
  expect_lte(max(abs(off(fit$result))), 0.8 + 1e-8)
  expect_all_equal(diag(fit$result), 1)
  expect_equal(fit$control$max_correlation, 0.8)

  fit <- bend(
    V,
    method_jorjani(),
    weights = weights_hadamard(n = W),
    control = control
  )
  expect_true(fit$converged)
  expect_lte(max(abs(off(stats::cov2cor(fit$result)))), 0.8 + 1e-8)

  # NULL (the default) doesn't cap
  expect_equal(
    bend(
      V,
      method = method_jorjani(),
      control = bend_control(max_correlation = NULL, trace = FALSE)
    )$result,
    bend(V, method_jorjani(), control = no_trace)$result
  )
})

test_that("max_correlation caps PD input, keeping signs and variances", {
  r <- matrix(c(1, 0.9, -0.5, 0.9, 1, -0.6, -0.5, -0.6, 1), nrow = 3)
  expect_true(is_pd(r))

  fit <- bend(
    r,
    method_jorjani(),
    control = bend_control(max_correlation = 0.55, trace = FALSE)
  )
  expect_equal(fit$iterations, 0L)
  expect_true(fit$converged)
  expected <- r
  expected[1, 2] <- expected[2, 1] <- 0.55
  expected[2, 3] <- expected[3, 2] <- -0.55
  expect_equal(fit$result, expected)

  sd <- c(1, 10, 100)
  v <- r * outer(sd, sd)
  fit <- bend(
    v,
    method_jorjani(),
    control = bend_control(max_correlation = 0.55, trace = FALSE)
  )
  expect_equal(fit$iterations, 0L)
  expect_equal(diag(fit$result), diag(v))
  expect_equal(stats::cov2cor(fit$result), expected)
})

test_that("capping can prevent convergence", {
  expect_true(
    bend(RG, method = method_schaeffer(), control = no_trace)$converged
  )

  # capping undoes the steps of Schaeffer's method until it stalls
  expect_warning(
    fit <- bend(
      RG,
      method = method_schaeffer(),
      control = bend_control(max_correlation = 0.5, trace = FALSE)
    ),
    class = "bendR_warning_stalled"
  )
  expect_false(fit$converged)
  expect_lt(fit$iterations, bend_control()$max_iter)
  expect_lte(max(abs(fit$result[upper.tri(fit$result)])), 0.5 + 1e-8)
})

test_that("max_correlation can't cap fixed elements", {
  fixed <- 1 / W
  fixed[1, 2] <- fixed[2, 1] <- 0
  named <- V
  dimnames(named) <- list(paste0("t", 1:5), paste0("t", 1:5))
  control <- bend_control(max_correlation = 0.8)

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    bend(
      V,
      method_jorjani(),
      weights = weights_hadamard(multipliers = fixed),
      control = control
    )
    bend(
      named,
      method = method_jorjani(),
      weights = weights_hadamard(multipliers = 0 * W, scale = FALSE),
      control = control
    )
    bend(-V, method_jorjani(), control = control)
  })

  # a fixed element below the limit is fine
  fit <- bend(
    V,
    method = method_jorjani(),
    weights = weights_hadamard(multipliers = fixed),
    control = bend_control(max_correlation = 0.96, trace = FALSE)
  )
  expect_equal(fit$result[1, 2], V[1, 2])
})

test_that("capping leaves fixed elements unchanged", {
  r <- matrix(c(1, 0.78, 0.9, 0.78, 1, 0.75, 0.9, 0.75, 1), nrow = 3)
  w <- matrix(1, 3, 3)
  w[1, 2] <- w[2, 1] <- 0

  fit <- bend(
    r,
    method = method_jorjani(),
    weights = weights_hadamard(multipliers = w),
    control = bend_control(max_correlation = 0.8, trace = FALSE)
  )
  expect_equal(fit$result[1, 2], 0.78)
  expect_lte(fit$result[1, 3], 0.8 + 1e-8)
  expect_true(fit$converged)
})

test_that("fixed elements can't go over the limit during bending", {
  # floors the eigenvalues, then rescales to keep the total variance, so
  # variances can go down
  method_keep_total <- new_bend_method(
    step = function(mat) {
      eig <- eigen(mat, symmetric = TRUE)
      target <- reconstruct(eig, pmax(eig$values, 0.5))
      target * sum(diag(mat)) / sum(diag(target))
    }
  )
  v <- diag(4)
  v[1, 2] <- v[2, 1] <- 0.78
  v[1, 3] <- v[3, 1] <- 0.7
  v[1, 4] <- v[4, 1] <- -0.7
  v[3, 4] <- v[4, 3] <- 0.8
  w <- matrix(1, 4, 4)
  w[1, 2] <- w[2, 1] <- 0
  weights <- weights_hadamard(multipliers = w)

  expect_false(is_pd(v))

  # without a limit, the fixed covariance stays but its correlation rises
  fit <- bend(
    v,
    method = method_keep_total,
    weights = weights,
    type = "V",
    control = no_trace
  )
  expect_true(fit$converged)
  expect_equal(fit$result[1, 2], 0.78)
  expect_gt(stats::cov2cor(fit$result)[1, 2], 0.8)

  fit <- bend(
    v,
    method = method_keep_total,
    weights = weights,
    type = "V",
    control = bend_control(max_correlation = 0.85, trace = FALSE)
  )
  expect_true(fit$converged)
  expect_equal(fit$result[1, 2], 0.78)

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    bend(
      v,
      method = method_keep_total,
      weights = weights,
      type = "V",
      control = bend_control(max_correlation = 0.8)
    )
  })
})

test_that("the symmetry check ignores attributes other than the names", {
  noted <- structure(V, note = "from three analyses")
  fit <- bend(noted, method_jorjani(), control = no_trace)

  expect_equal(fit$input, noted)
  expect_equal(
    fit$result,
    bend(V, method_jorjani(), control = no_trace)$result,
    ignore_attr = "note"
  )

  other_names <- V
  dimnames(other_names) <- list(letters[1:5], LETTERS[1:5])
  expect_snapshot(
    error = TRUE,
    cnd_class = TRUE,
    bend(other_names, method_jorjani())
  )
})

test_that("helpful errors for invalid input", {
  method_only_v <- function() {
    new_bend_method(supports = "V", step = \(mat) mat)
  }

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    bend(V[, 1:2], method_jorjani())
    bend(non_symmetric_matrix(), method_jorjani())
    bend(V + upper.tri(V) * 1e-10, method_jorjani())
    bend(V, method = "jorjani")
    bend(V, method_jorjani(), weights = W)
    bend(V, method_jorjani(), control = list(max_iter = 10))
    bend(RG, method = method_only_v())
    bend(V, method_jorjani(), type = "R")
    bend(replace(V, c(1, 2), NaN), method_jorjani())
    bend(V, method_jorjani(), bogus = 1)
  })
})

test_that("type = \"R\" bends correlations outside [-1, 1] into range", {
  out_of_range <- RG
  out_of_range[1, 2] <- out_of_range[2, 1] <- 1.05

  expect_snapshot(
    fit <- bend(out_of_range, method_jorjani(), type = "R", control = no_trace),
    cnd_class = TRUE
  )

  expect_equal(fit$type, "R")
  expect_all_equal(diag(fit$result), 1)
  expect_lte(max(abs(fit$result)), 1 + 1e-8)
})

test_that("type is a single string or NULL", {
  expect_equal(
    bend(V, method_jorjani(), type = NULL, control = no_trace)$type,
    "V"
  )
  expect_equal(
    bend(RG, method_jorjani(), type = "R", control = no_trace)$type,
    "R"
  )

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    bend(V, method_jorjani(), type = c("V", "R"))
    bend(V, method_jorjani(), type = c("R", "V"))
    bend(V, method_jorjani(), type = "C")
    bend(V, method_jorjani(), type = "auto")
  })
})

test_that("results of user-supplied functions are checked", {
  step_returning <- function(value) {
    new_bend_method(step = \(mat) value)
  }
  weights_returning <- function(init = 1, update = NULL) {
    new_weight_method(init = \() init, update = update)
  }

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    bend(V, method = step_returning(list(target = V)))
    bend(V, method = step_returning(list(target = V, states = NULL)))
    bend(V, method = step_returning(list(target = V[1:2, 1:2], state = NULL)))
    bend(V, method = step_returning(list(target = V * NA, state = NULL)))
    bend(V, method = step_returning(list(target = "V", state = NULL)))
    bend(V, method = step_returning(V[1:2, 1:2]))
    bend(V, method_jorjani(), weights = weights_returning(init = W[1:2, 1:2]))
    bend(V, method_jorjani(), weights = weights_returning(init = -1))
    bend(
      V,
      method_jorjani(),
      weights = weights_returning(update = \(mat, target) mat[1, ])
    )
  })
})

test_that("the result of step() is checked at every call", {
  method_drops_state <- function() {
    new_bend_method(
      init = \() 0,
      step = function(mat, state) {
        eig <- eigen(mat, symmetric = TRUE)
        target <- reconstruct(eig, pmax(eig$values, 1e-3))
        if (state == 0) {
          list(target = target, state = state + 1)
        } else {
          target
        }
      }
    )
  }

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    bend(V, method = method_drops_state(), weights = weights_hadamard(n = W))
  })
})

test_that("bend() refuses updates that could diverge", {
  method_negative <- function() {
    new_bend_method(
      step = \(mat) -mat
    )
  }

  se <- matrix(2, nrow = 5, ncol = 5)
  over <- matrix(1, nrow = 5, ncol = 5)
  over[1, 2] <- over[2, 1] <- 1.1

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    bend(
      V,
      method_jorjani(),
      weights = weights_hadamard(se = se, scale = FALSE)
    )
    bend(
      V,
      method_jorjani(),
      weights = weights_hadamard(multipliers = over, scale = FALSE)
    )
    bend(RG, method = method_negative(), type = "R")
  })
})

test_that("errors inside user-supplied functions name the method", {
  method_broken <- function() {
    new_bend_method(step = \(mat) stop("something went wrong"))
  }

  expect_snapshot(
    bend(V, method = method_broken()),
    error = TRUE,
    cnd_class = TRUE
  )
})

test_that("a stack overflow inside a user-supplied function names the method", {
  # stack overflows have a class of their own from R 4.4
  skip_if(getRversion() < "4.4.0")
  withr::local_options(expressions = 500)
  recurse <- function(x) recurse(x) + 1
  method_recursive <- function() {
    new_bend_method(step = \(mat) recurse(mat))
  }

  expect_snapshot(
    bend(V, method = method_recursive()),
    error = TRUE,
    cnd_class = TRUE,
    # the message of the overflow is base R's
    transform = \(lines) {
      sub("^(\\s*! )evaluation nested.*$", "\\1<base R>", lines)
    }
  )
})

test_that("names for error messages are only formatted when an error occurs", {
  # plugin_name() formats "`step()` of the bend method" for an error, which is
  # too slow to do in every iteration. It must run only when an error occurs,
  # so a successful bend() never calls it; this guards that speed-up.
  local_mocked_bindings(plugin_name = function(...) stop("name was formatted"))

  expect_no_error(
    bend(
      V,
      method_jorjani(),
      weights = weights_hadamard(n = W),
      control = no_trace
    )
  )
  expect_no_error(
    bend(
      RG,
      method = method_jorjani(),
      weights = weights_hadamard(se = pmax(RG_SE, 0.1)),
      control = no_trace
    )
  )
})

test_that("bend() guesses a correlation matrix from its diagonal", {
  withr::local_options(rlib_message_verbosity = "default")

  expect_snapshot(
    fit <- bend(RG, method_jorjani(), control = no_trace),
    cnd_class = TRUE
  )
  expect_equal(fit$type, "R")

  # an estimate outside [-1, 1] doesn't change the guess: the diagonal is 1
  out_of_range <- RG
  out_of_range[1, 2] <- out_of_range[2, 1] <- 1.05
  expect_snapshot(
    fit <- bend(out_of_range, method_jorjani(), control = no_trace),
    cnd_class = TRUE
  )
  expect_equal(fit$type, "R")

  # a diagonal that is 1 up to rounding is still a unit diagonal
  nearly <- RG
  diag(nearly) <- 1 + 1e-10
  fit <- suppressMessages(bend(nearly, method_jorjani(), control = no_trace))
  expect_equal(fit$type, "R")

  expect_no_message(bend(RG, method_jorjani(), type = "R", control = no_trace))
  expect_no_message(bend(V, method_jorjani(), control = no_trace))
  expect_no_message(bend(V, method_jorjani(), type = "V", control = no_trace))
})

test_that("bend() says when elements won't move", {
  withr::local_options(rlib_message_verbosity = "default")
  one_fixed <- 1 / W
  one_fixed[1, 2] <- one_fixed[2, 1] <- 0
  weights <- weights_hadamard(multipliers = one_fixed)

  expect_snapshot(cnd_class = TRUE, {
    fit <- bend(
      RP,
      method_jorjani(),
      weights = weights_hadamard(se = RP_SE),
      type = "R"
    )
    fit <- bend(V, method_jorjani(), weights = weights)
  })

  # nothing to say when the matrix needs no bending or every element moves
  expect_no_message(bend(pd_cov_matrix(), method_jorjani(), weights = weights))
  expect_no_message(bend(
    V,
    method_jorjani(),
    weights = weights_hadamard(n = W)
  ))
})

test_that("bend() and bend_sensitivity() ask for a method, as there is no default", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    bend(V)
    bend_sensitivity(V, weights = list(weights_none(), weights_hadamard(n = W)))
  })
})
