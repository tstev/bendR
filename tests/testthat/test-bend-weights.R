test_that("user-supplied functions are checked when weight methods are created", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    new_weight_method(init = \(x) 1)
    new_weight_method(init = \() 1, update = \(x) x)
  })
})

test_that("custom weight methods work with the default and a custom update", {
  halfway <- new_weight_method(init = \() 0.5)
  fit <- bend(V, method_jorjani(), weights = halfway, control = no_trace)
  expect_true(fit$converged)
  expect_gt(fit$iterations, 1L)

  same <- new_weight_method(
    init = \() 0.5,
    update = \(mat, target, state) mat - (mat - target) * state
  )
  expect_equal(
    bend(V, method_jorjani(), weights = same, control = no_trace)$result,
    fit$result
  )
})

test_that("init() of a weight method is told which elements were filled", {
  seen <- NULL
  spy <- new_weight_method(
    init = function(missing) {
      seen <<- missing
      1
    }
  )

  bend(V, method_jorjani(), weights = spy, control = no_trace)
  expect_equal(seen, is.na(V))

  gaps <- with_gaps(V)
  bend(
    gaps,
    method_jorjani(),
    weights = spy,
    fill = fill_zero(),
    control = no_trace
  )
  expect_equal(seen, is.na(gaps))
})

test_that("weight methods store the call that created them", {
  weights_half <- \() new_weight_method(init = \() 0.5)
  expect_equal(weights_half()$call, quote(weights_half()))
  expect_equal(weights_hadamard(n = W)$call, quote(weights_hadamard(n = W)))

  # at the top level, where there is no calling function: its own call
  top <- new_weight_method(init = \() 1, call = NULL)
  expect_equal(rlang::call_name(top$call), "new_weight_method")

  in_lapply <- lapply(1:2, function(i) {
    new_weight_method(init = \() 1)
  })
  expect_s3_class(in_lapply[[2]], "bendR_weights")
})
