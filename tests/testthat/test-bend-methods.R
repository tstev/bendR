test_that("package methods satisfy the bend method contract", {
  expect_bend_method(method_jorjani())
  expect_bend_method(method_schaeffer())
})

test_that("user-defined methods work", {
  method_clip <- function(floor = 1e-6) {
    force(floor)
    new_bend_method(
      step = function(mat) {
        eig <- eigen(mat, symmetric = TRUE)
        reconstruct(eig, pmax(eig$values, floor))
      }
    )
  }

  expect_bend_method(method_clip(floor = 1e-3))
  expect_equal(
    bend(V, method = method_clip(), control = no_trace)$method,
    quote(method_clip())
  )
})

test_that("bend() symmetrises a target that isn't symmetric", {
  asymmetric <- new_bend_method(
    step = function(mat) {
      target <- schaeffer_target(mat)
      target[1, 2] <- target[1, 2] + 0.1
      target
    }
  )

  fit <- bend(V, method = asymmetric, control = no_trace)

  expect_equal(fit$result, t(fit$result))
})

test_that("step() gets only the arguments it has", {
  seen <- NULL
  method_record <- \(step) new_bend_method(step = step)
  record <- function(...) {
    seen <<- names(list(...))
    mat <- list(...)$mat
    eig <- eigen(mat, symmetric = TRUE)
    list(target = reconstruct(eig, pmax(eig$values, 1e-3)), state = NULL)
  }

  bend(V, method = method_record(record), control = no_trace)
  expect_equal(seen, c("mat", "type", "state"))

  bend(V, method = method_record(\(mat) record(mat = mat)), control = no_trace)
  expect_equal(seen, "mat")
})

test_that("a step() without `state` can return the target itself", {
  floor_target <- function(mat) {
    eig <- eigen(mat, symmetric = TRUE)
    reconstruct(eig, pmax(eig$values, 1e-3))
  }
  as_list <- new_bend_method(step = \(mat) {
    list(target = floor_target(mat), state = NULL)
  })
  as_matrix <- new_bend_method(step = floor_target)

  expect_equal(
    bend(V, method = as_matrix, weights = weights_hadamard(n = W)),
    bend(V, method = as_list, weights = weights_hadamard(n = W)),
    ignore_attr = TRUE,
    ignore_function_env = TRUE
  )
})

test_that("a step() with `...` can return the target itself", {
  floor_target <- function(mat) {
    eig <- eigen(mat, symmetric = TRUE)
    reconstruct(eig, pmax(eig$values, 1e-3))
  }
  with_dots <- new_bend_method(step = \(mat, ...) floor_target(mat))
  without <- new_bend_method(step = floor_target)

  expect_equal(
    bend(V, method = with_dots, control = no_trace)$result,
    bend(V, method = without, control = no_trace)$result
  )
})

test_that("a step() with `state` must return it", {
  method_no_state <- function() {
    new_bend_method(step = \(mat, state) mat)
  }

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    bend(V, method = method_no_state())
  })
})

test_that("each step() gets the state the previous one returned", {
  received <- list()
  method_counting <- function(next_state) {
    new_bend_method(
      init = \(mat) 0L,
      step = function(mat, state) {
        received[length(received) + 1L] <<- list(state)
        eig <- eigen(mat, symmetric = TRUE)
        target <- reconstruct(eig, pmax(eig$values, 1e-3))
        list(target = target, state = next_state(state))
      }
    )
  }
  bend_counting <- function(next_state) {
    received <<- list()
    bend(
      V,
      method = method_counting(next_state),
      weights = weights_hadamard(n = W),
      control = no_trace
    )
  }

  fit <- bend_counting(\(state) state + 1L)
  expect_gt(fit$iterations, 1L)
  expect_equal(unlist(received), seq_len(fit$iterations) - 1L)

  # NULL: the next call gets nothing
  fit <- bend_counting(\(state) NULL)
  expect_equal(received[[1]], 0L)
  expect_null(received[[2]])
})

test_that("a step() that isn't done keeps bend() going", {
  fit <- bend(V, method = method_done_after(3L), control = no_trace)
  expect_identical(fit$iterations, 3L)
  expect_identical(fit$converged, TRUE)

  # a step() without `state` can say it too
  stateless <- new_bend_method(step = function(mat) {
    list(target = schaeffer_target(mat), state = NULL, done = TRUE)
  })
  fit <- bend(V, method = stateless, control = no_trace)
  expect_identical(fit$iterations, 1L)
})

test_that("`done` of a step() must be TRUE or FALSE", {
  method_bad_done <- function() {
    new_bend_method(step = function(mat) {
      list(target = schaeffer_target(mat), state = NULL, done = NA)
    })
  }

  expect_snapshot(
    bend(V, method = method_bad_done()),
    error = TRUE,
    cnd_class = TRUE
  )
})

test_that("bend() warns when it stops before the method is done", {
  expect_snapshot(
    fit <- bend(
      V,
      method = method_done_after(5L),
      control = bend_control(max_iter = 3, trace = FALSE)
    ),
    cnd_class = TRUE
  )
  expect_identical(fit$positive_definite, TRUE)
  expect_identical(fit$converged, FALSE)

  expect_snapshot(
    fit <- bend(
      V,
      method = method_done_after(Inf, growth = 1),
      control = no_trace
    ),
    cnd_class = TRUE
  )
})

test_that("a method with `weights = \"none\"` only takes full steps", {
  method_full <- function() {
    new_bend_method(step = schaeffer_target, weights = "none")
  }

  expect_identical(
    bend(V, method = method_full(), control = no_trace)$iterations,
    1L
  )
  equal_counts <- weights_hadamard(n = matrix(10, 5, 5))
  expect_identical(
    bend(
      V,
      method = method_full(),
      weights = equal_counts,
      control = no_trace
    )$iterations,
    1L
  )

  weights_own <- function() {
    new_weight_method(init = \() NULL, update = \(mat, target) target)
  }
  expect_snapshot(
    bend(V, method = method_full(), weights = weights_own()),
    error = TRUE,
    cnd_class = TRUE
  )
})

test_that("init() of a bend method is told which elements were filled", {
  seen <- NULL
  spy <- new_bend_method(
    init = function(missing) {
      seen <<- missing
      NULL
    },
    step = \(mat) schaeffer_target(mat)
  )

  gaps <- with_gaps(V)
  bend(gaps, method = spy, fill = fill_zero(), control = no_trace)
  expect_equal(seen, is.na(gaps))
})

test_that("init() computes a value once that step() passes on", {
  calls <- 0L
  method_counting <- function() {
    new_bend_method(
      init = function(mat) {
        calls <<- calls + 1L
        1e-3 * max(eigen(mat, symmetric = TRUE, only.values = TRUE)$values)
      },
      step = function(mat, state) {
        eig <- eigen(mat, symmetric = TRUE)
        target <- reconstruct(eig, pmax(eig$values, state))
        list(target = target, state = state)
      }
    )
  }

  fit <- bend(
    V,
    method = method_counting(),
    weights = weights_hadamard(n = W),
    control = no_trace
  )
  expect_gt(fit$iterations, 1L)
  expect_equal(calls, 1L)
  expect_equal(
    fit$result,
    bend(
      V,
      method = method_relative_clip(),
      weights = weights_hadamard(n = W),
      control = no_trace
    )$result
  )

  unweighted <- bend(V, method = method_relative_clip(), control = no_trace)
  ev <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  expect_equal(min(unweighted$eigenvalues$after), 1e-3 * max(ev))
})

test_that("self-weighting methods work with weights_none()", {
  fit <- bend(V, method = method_halfway(), control = no_trace)
  expect_true(fit$converged)
  expect_gt(fit$iterations, 1L)
})

test_that("a method declares elements as fixed with `fixed`", {
  fixed <- matrix(FALSE, 5, 5)
  fixed[1, 2] <- fixed[2, 1] <- TRUE
  method <- new_bend_method(
    init = \(mat) fixed,
    step = function(mat, state) {
      eig <- eigen(mat, symmetric = TRUE)
      list(target = reconstruct(eig, pmax(eig$values, 1e-3)), state = state)
    },
    fixed = \(state) state
  )

  fit <- bend(V, method = method, control = no_trace)

  expect_identical(fit$fixed, fixed)
  expect_equal(summary(fit)$fixed, 1L)
})

test_that("methods created in a loop keep their own arguments", {
  methods <- list()
  for (eps in c(1e-3, 0.5)) {
    methods[[length(methods) + 1L]] <- method_relative_clip(eps)
  }
  first <- bend(V, method = methods[[1]], control = no_trace)
  ev <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  expect_equal(min(first$eigenvalues$after), 1e-3 * max(ev))
})

test_that("bend() rescales a correlation matrix after each update", {
  clip <- function(mat) {
    eig <- eigen(mat, symmetric = TRUE)
    reconstruct(eig, pmax(eig$values, 1e-3))
  }
  method_clip <- function() new_bend_method(step = clip)
  weights_half <- function() new_weight_method(init = \() 0.5)

  expect_warning(
    fit <- bend(
      RG,
      method = method_clip(),
      weights = weights_half(),
      type = "R",
      control = bend_control(max_iter = 1, trace = FALSE)
    ),
    class = "bendR_warning_max_iter"
  )
  updated <- RG - (RG - clip(RG)) * 0.5
  expect_equal(fit$result, stats::cov2cor(updated), ignore_attr = TRUE)
  expect_all_equal(diag(fit$result), 1)
})

test_that("targets with a unit diagonal keep it through the update", {
  clip <- function(mat) {
    eig <- eigen(mat, symmetric = TRUE)
    reconstruct(eig, pmax(eig$values, 1e-3))
  }
  method_unit_target <- function() {
    new_bend_method(step = \(mat) stats::cov2cor(clip(mat)))
  }
  fit <- bend(
    RG,
    method = method_unit_target(),
    weights = weights_hadamard(se = pmax(RG_SE, 0.1)),
    control = no_trace
  )
  expect_all_equal(diag(fit$result), 1)
})

test_that("bend method constructors check their input", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    new_bend_method(step = "not a function")
    new_bend_method(step = \(mat) NULL, supports = "C")
    new_bend_method(step = \(mat) NULL, weights = "some")
  })
})

test_that("bend methods only support the declared types", {
  both <- new_bend_method(step = \(mat) NULL)
  expect_equal(both$supports, c("V", "R"))

  only_r <- new_bend_method(step = \(mat) NULL, supports = "R")
  expect_equal(only_r$supports, "R")

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    new_bend_method(step = \(mat) NULL, supports = character())
    new_bend_method(step = \(mat) NULL, supports = 1)
  })
})

test_that("user-supplied functions are checked when methods are created", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    new_bend_method(step = \(x) x)
    new_bend_method(step = \(mat, type, state, extra) mat)
    new_bend_method(step = \(...) NULL, init = \(x) NULL)
    new_bend_method(step = \(mat) NULL, fixed = \(x) x)
  })

  # `...` satisfies the required arguments
  expect_s3_class(new_bend_method(step = \(...) NULL), "bendR_method")
})

test_that("bend methods store the call that created them", {
  method_noop <- function(x = 1) {
    new_bend_method(step = \(mat) mat)
  }
  expect_equal(method_noop(x = 2)$call, quote(method_noop(x = 2)))
  expect_equal(method_jorjani()$call, quote(method_jorjani()))

  # at the top level, where there is no calling function: its own call
  top <- new_bend_method(step = \(mat) NULL, call = NULL)
  expect_equal(rlang::call_name(top$call), "new_bend_method")

  in_lapply <- lapply(1:2, function(i) {
    new_bend_method(step = \(mat) NULL)
  })
  expect_s3_class(in_lapply[[2]], "bendR_method")

  # the result keeps the call as written, without a source reference
  for (i in 1:3) {
    fit <- bend(
      V,
      method = method_jorjani(eps = 0.1),
      type = "V",
      control = no_trace
    )
  }
  expect_identical(fit$method, quote(method_jorjani(eps = 0.1)))
})
