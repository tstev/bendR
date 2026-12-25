test_that("a list is one bend per entry, and lists are crossed", {
  methods <- list(method_jorjani(), method_schaeffer())
  sens <- bend_sensitivity(V, method = methods, weights = two_weights())

  expect_equal(sens$varied, c("method", "weights"))
  expect_equal(
    sens$bends[c("method", "weights")],
    data.frame(
      method = rep(c("method_jorjani()", "method_schaeffer()"), 2),
      weights = rep(c("none", "records"), each = 2)
    )
  )
  expect_equal(sens$results[[1]]$result, bend(V, method_jorjani())$result)
  expect_equal(
    sens$results[[3]]$result,
    bend(V, method_jorjani(), weights = weights_hadamard(n = W))$result
  )
  expect_equal(sens$bends$iterations[1], 1L)
})

test_that("the results are those of bend(), with the fill method", {
  gaps <- with_gaps(RG)
  sens <- bend_sensitivity(
    gaps,
    method = method_jorjani(),
    fill = list(zero = fill_zero(), mean = fill_mean()),
    type = "R"
  )
  fit <- bend(
    gaps,
    method_jorjani(),
    fill = fill_mean(),
    type = "R",
    control = no_trace
  )
  second <- sens$results[[2]]

  expect_s3_class(second, "bend")
  expect_equal(second$fill, quote(fill_mean()))
  expect_equal(second$result, fit$result)
  expect_equal(second$filled, fit$filled)
  expect_equal(second$missing, fit$missing)
})

test_that("the ranges are those of the bent correlations", {
  sens <- bend_sensitivity(
    V,
    method = list(method_jorjani(), method_jorjani(eps = 1)),
    weights = two_weights()
  )
  cors <- lapply(sens$results, \(fit) cov2cor(fit$result))
  span <- function(i) {
    stack <- simplify2array(cors[i])
    apply(stack, c(1, 2), max) - apply(stack, c(1, 2), min)
  }

  expect_named(sens$range, c("all", "method", "weights"))
  expect_equal(sens$range$all, span(1:4))
  expect_equal(sens$range$method, span(1:2))
  expect_equal(sens$range$weights, span(c(1, 3)))
})

test_that("the variances of a (co)variance matrix are compared", {
  sens <- bend_sensitivity(
    V,
    method = list(method_jorjani(), method_jorjani(eps = 1)),
    weights = two_weights()
  )
  variances <- vapply(sens$results, \(fit) diag(fit$result), numeric(5))
  span <- function(i) {
    part <- variances[, i]
    (apply(part, 1, max) - apply(part, 1, min)) / variances[, 1]
  }

  expect_named(sens$variances, c("reference", "all", "method", "weights"))
  expect_equal(sens$variances$reference, variances[, 1])
  expect_equal(sens$variances$all, span(1:4))
  expect_equal(sens$variances$weights, span(c(1, 3)))

  correlations <- bend_sensitivity(
    with_gaps(RG, cbind(1, 4)),
    method = method_jorjani(),
    fill = trio_places()
  )
  expect_null(correlations$variances)
})

test_that("the bends of a 1x1 matrix are compared", {
  methods <- list(method_jorjani(), method_schaeffer())
  sens <- bend_sensitivity(matrix(2), method = methods)
  expect_equal(sens$range$all, matrix(0))
  expect_equal(sens$variances$reference, 2)
  expect_equal(sens$variances$all, 0)
})

test_that("missing elements are filled by each fill method", {
  gaps <- with_gaps(RG, cbind(1, 4))
  bounds <- correlation_bounds(gaps)
  sens <- bend_sensitivity(gaps, method_jorjani(), fill = trio_places())

  expect_equal(sens$bends$fill, c("middle", "lower", "upper"))
  expect_equal(sens$missing, is.na(gaps))
  expect_equal(sens$fills$lower, bounds$lower[1, 4])
  expect_equal(
    sens$fills$fill[1, ],
    c(
      middle = (bounds$lower[1, 4] + bounds$upper[1, 4]) / 2,
      lower = bounds$lower[1, 4],
      upper = bounds$upper[1, 4]
    )
  )
  expect_equal(
    sens$results[[2]]$result,
    bend(gaps, method_jorjani(), fill = fill_trio(at = "lower"))$result
  )
})

test_that("a single fill method is held constant", {
  gaps <- with_gaps(V)
  sens <- bend_sensitivity(
    gaps,
    method_jorjani(),
    weights = two_weights(),
    fill = fill_trio()
  )

  expect_equal(sens$varied, "weights")
  expect_equal(
    sens$results[[2]]$result,
    bend(
      gaps,
      method_jorjani(),
      weights = weights_hadamard(n = W),
      fill = fill_trio()
    )$result
  )
})

test_that("fill_mix = TRUE bends every combination of fills", {
  gaps <- with_gaps(RG, rbind(c(1, 4), c(2, 9)))
  sens <- bend_sensitivity(
    gaps,
    method_jorjani(),
    fill = trio_places(),
    fill_mix = TRUE
  )

  expect_equal(nrow(sens$bends), 9L)
  expect_equal(sens$mix$combinations, 9)
  expect_equal(sens$mix$sampled, FALSE)
  expect_equal(nrow(unique(sens$mix$methods)), 9L)
  expect_equal(unname(sens$mix$methods[1, ]), c("middle", "middle"))

  mixed <- which(
    sens$mix$methods[, 1] == "lower" & sens$mix$methods[, 2] == "upper"
  )
  prior <- RG
  prior[1, 4] <- prior[4, 1] <- sens$fills$fill[1, "lower"]
  prior[2, 9] <- prior[9, 2] <- sens$fills$fill[2, "upper"]
  expect_equal(
    sens$results[[mixed]]$result,
    bend(gaps, method_jorjani(), fill = fill_value(prior))$result
  )
})

test_that("fill_mix = TRUE samples when there are too many combinations", {
  gaps <- with_gaps(RG, rbind(c(1, 4), c(2, 9), c(3, 5)))
  sens <- withr::with_seed(
    1,
    bend_sensitivity(
      gaps,
      method = method_jorjani(),
      fill = trio_places(),
      fill_mix = TRUE,
      max_bends = 12
    )
  )

  expect_equal(nrow(sens$bends), 12L)
  expect_equal(sens$mix$combinations, 27)
  expect_equal(sens$mix$sampled, TRUE)
  expect_equal(nrow(unique(sens$mix$methods)), 12L)
  # the reference, then one missing element at a time
  expect_all_equal(sens$mix$methods[1, ], "middle")
  expect_all_equal(rowSums(sens$mix$methods[2:7, ] != "middle"), 1)
})

test_that("fill_mix = TRUE says when there is nothing to mix", {
  withr::local_options(rlib_message_verbosity = "default")
  expect_snapshot({
    sens <- bend_sensitivity(
      with_gaps(V),
      method = method_jorjani(),
      fill = trio_places(),
      fill_mix = TRUE
    )
    sens <- bend_sensitivity(
      with_gaps(V, rbind(c(1, 3), c(2, 5))),
      method = method_jorjani(),
      weights = two_weights(),
      fill = fill_trio(),
      fill_mix = TRUE
    )
  })
  expect_null(sens$mix)
})

test_that("bend_sensitivity() reports the elements it filled", {
  withr::local_options(rlib_message_verbosity = "default")
  gaps <- with_gaps(RG, cbind(1, 4))

  expect_message(
    bend_sensitivity(gaps, method_jorjani(), fill = trio_places()),
    "Filled 1 missing element with each of 3 fill methods",
    class = "bendR_message_filled"
  )
  expect_message(
    bend_sensitivity(
      with_gaps(V),
      method = list(method_jorjani(), method_jorjani(eps = 0.01)),
      fill = fill_value(0)
    ),
    "Filled 1 missing element with",
    class = "bendR_message_filled"
  )
})

test_that("bend_sensitivity() says once for which weights elements won't move", {
  withr::local_options(rlib_message_verbosity = "default")
  one_fixed <- 1 / W
  one_fixed[1, 2] <- one_fixed[2, 1] <- 0

  expect_snapshot(
    sens <- bend_sensitivity(
      V,
      method = list(method_jorjani(), method_jorjani(eps = 1)),
      weights = list(
        none = weights_none(),
        fixed = weights_hadamard(multipliers = one_fixed)
      )
    ),
    cnd_class = TRUE
  )
})

test_that("a list of controls is labelled by its calls", {
  sens <- bend_sensitivity(
    V,
    method = method_jorjani(),
    control = list(
      bend_control(max_condition = 100, trace = FALSE),
      no_trace
    )
  )
  expect_equal(
    sens$bends$control,
    c(
      "bend_control(max_condition = 100, trace = FALSE)",
      "bend_control(trace = FALSE)"
    )
  )
})

test_that("names given in a list are kept next to generated labels", {
  sens <- bend_sensitivity(
    V,
    method = method_jorjani(),
    weights = list(none = weights_none(), weights_hadamard(n = W))
  )
  expect_equal(sens$bends$weights, c("none", "weights_hadamard(n = W)"))
})

test_that("bend_sensitivity() checks what it is asked to compare", {
  gaps <- with_gaps(RG, rbind(c(1, 4), c(2, 9), c(3, 5)))
  failing <- new_bend_method(step = \(mat) stop("Not today."))

  expect_snapshot(error = TRUE, {
    bend_sensitivity(V, method_jorjani())
    bend_sensitivity(V, method_jorjani(), fill = trio_places())
    bend_sensitivity(V, method_jorjani(), weights = "none")
    bend_sensitivity(V, method_jorjani(), weights = list())
    bend_sensitivity(
      V,
      method_jorjani(),
      weights = list(weights_none(), method_jorjani())
    )
    bend_sensitivity(with_gaps(V), method_jorjani(), weights = two_weights())
    bend_sensitivity(
      V,
      method_jorjani(),
      weights = two_weights(),
      max_bends = 1
    )
    bend_sensitivity(
      V,
      method_jorjani(),
      weights = rep(two_weights(), 3),
      max_bends = 5
    )
    bend_sensitivity(
      gaps,
      method_jorjani(),
      fill = trio_places(),
      fill_mix = TRUE,
      max_bends = 5
    )
    bend_sensitivity(V, method = list(method_jorjani(), failing))
  })
})

test_that("print() checks the number of ranges to show", {
  sens <- bend_sensitivity(V, method_jorjani(), weights = two_weights())
  expect_snapshot(error = TRUE, cnd_class = TRUE, print(sens, n = 0))
})

test_that("print() shows what was varied and the largest ranges", {
  gaps <- with_gaps(RG, rbind(c(1, 4), c(2, 9)))
  stalled <- weights_hadamard(multipliers = W * 0, scale = FALSE)

  expect_snapshot({
    bend_sensitivity(V, method_jorjani(), weights = two_weights())
    print(
      bend_sensitivity(
        gaps,
        method = list(method_jorjani(), method_jorjani(eps = 0.01)),
        fill = trio_places(),
        fill_mix = TRUE
      ),
      n = 3
    )
    bend_sensitivity(
      V,
      method_jorjani(),
      weights = list(weights_none(), stalled)
    )
    bend_sensitivity(
      matrix(2),
      method = list(method_jorjani(), method_schaeffer())
    )
  })
})

test_that("the bends run on the workers of mirai when there are any", {
  serial <- bend_sensitivity(V, method_jorjani(), weights = two_weights())

  used <- 0L
  local_mocked_bindings(
    parallel_ready = \() TRUE,
    parallel_map = function(x, f, args) {
      used <<- length(x)
      lapply(x, \(job) do.call(f, c(list(job), args)))
    }
  )
  expect_equal(
    bend_sensitivity(V, method_jorjani(), weights = two_weights()),
    serial
  )
  expect_equal(used, 2L)
})

test_that("the bends give the same result on real workers", {
  skip_if_not_installed("mirai")
  skip_on_cran()
  # the workers need bendR installed, as in R CMD check
  skip_if_not(testthat::is_checking())

  serial <- bend_sensitivity(V, method_jorjani(), weights = two_weights())
  mirai::daemons(2)
  withr::defer(mirai::daemons(0))
  expect_equal(
    bend_sensitivity(V, method_jorjani(), weights = two_weights()),
    serial
  )
})

test_that("a method of your own works on the workers of mirai", {
  skip_if_not_installed("mirai")
  skip_on_cran()
  skip_if_not(testthat::is_checking())

  # a method as a user writes it after `library(bendR)`: its closure has
  # globalenv() as its parent, where the package's functions are on the
  # search path, not in the closure
  method_clip <- function(floor = 1e-6) {
    frame <- new.env(parent = globalenv())
    frame$floor <- floor
    step <- function(mat) {
      eig <- eigen(mat, symmetric = TRUE)
      reconstruct(eig, pmax(eig$values, floor))
    }
    environment(step) <- frame
    new_bend_method(step = step)
  }
  methods <- function() {
    list(a = method_clip(), b = method_clip(1e-3))
  }

  serial <- bend_sensitivity(RG, method = methods(), type = "R")
  mirai::daemons(2)
  withr::defer(mirai::daemons(0))
  expect_equal(bend_sensitivity(RG, method = methods(), type = "R"), serial)
})
