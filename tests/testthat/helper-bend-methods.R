# Contract every bend method must satisfy when run through `bend()`.
expect_bend_method <- function(method, weights = weights_none()) {
  supports <- method$supports

  if ("V" %in% supports) {
    fit <- bend(V, method = method, weights = weights, control = no_trace)
    expect_s3_class(fit, "bend")
    expect_true(isSymmetric(fit$result))
    expect_equal(dim(fit$result), dim(V))
    expect_true(fit$converged)
    expect_true(is_pd(fit$result))

    # PD input is returned unchanged, without iterating
    pd <- pd_cov_matrix()
    unchanged <- bend(
      pd,
      method = method,
      weights = weights_none(),
      control = no_trace
    )
    expect_equal(unchanged$iterations, 0L)
    expect_equal(unchanged$result, pd)
  }

  if ("R" %in% supports) {
    fit <- bend(RG, method = method, type = "R", control = no_trace)
    expect_all_equal(diag(fit$result), 1)
    expect_true(fit$converged)
  }

  invisible(method)
}

# A self-weighting method: moves halfway to the clipped target each time
method_halfway <- function() {
  new_bend_method(step = function(mat) {
    eig <- eigen(mat, symmetric = TRUE)
    target <- reconstruct(eig, pmax(eig$values, 1e-3))
    (mat + target) / 2
  })
}

# Floors the eigenvalues at `eps` times the largest eigenvalue of the input,
# computed once in `init()` and passed on as the state
method_relative_clip <- function(eps = 1e-3) {
  force(eps)
  new_bend_method(
    init = function(mat) {
      eps * max(eigen(mat, symmetric = TRUE, only.values = TRUE)$values)
    },
    step = function(mat, state) {
      eig <- eigen(mat, symmetric = TRUE)
      list(target = reconstruct(eig, pmax(eig$values, state)), state = state)
    }
  )
}

# Floors the eigenvalues at 1e-3 times `growth` to the power of the number of
# steps so far, counted in the state, and says it is done only after `steps`
# steps. With `growth = 1` the target of a positive-definite result is the
# result itself, so bending stalls
method_done_after <- function(steps, growth = 2) {
  force(steps)
  force(growth)
  new_bend_method(
    init = \() 0L,
    step = function(mat, state) {
      eig <- eigen(mat, symmetric = TRUE)
      target <- reconstruct(eig, pmax(eig$values, 1e-3 * growth^state))
      list(target = target, state = state + 1L, done = state + 1L >= steps)
    }
  )
}
