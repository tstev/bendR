test_that("print() summarises the result", {
  # both stall; the stall warnings are tested with the stalls themselves
  unchanged <- suppressWarnings(
    bend(
      V,
      method = method_jorjani(),
      weights = weights_hadamard(multipliers = W * 0, scale = FALSE),
      control = no_trace
    )
  )
  one_fixed <- 1 / W
  one_fixed[1, 2] <- one_fixed[2, 1] <- 0
  ill_conditioned <- suppressWarnings(bend(
    V,
    method = method_schaeffer(),
    control = bend_control(max_condition = 100, trace = FALSE)
  ))

  expect_snapshot({
    print(
      bend(
        V,
        method_jorjani(),
        weights = weights_hadamard(n = W),
        control = no_trace
      ),
      digits = 3
    )
    print(
      bend(V, method_jorjani(), control = bend_control(trace = TRUE)),
      digits = 3
    )
    print(unchanged, digits = 3)
    print(
      bend(
        V,
        method = method_jorjani(),
        weights = weights_hadamard(multipliers = one_fixed),
        control = no_trace
      ),
      digits = 3
    )
    print(ill_conditioned, digits = 3)
    print(
      bend(
        V,
        method_jorjani(),
        control = bend_control(max_correlation = 0.8, trace = FALSE)
      ),
      digits = 3
    )
    print(
      bend(
        with_gaps(V),
        method_jorjani(),
        fill = fill_trio(),
        control = no_trace
      ),
      digits = 3
    )
    print(
      bend(
        V,
        method = method_scaled_clip(),
        control = bend_control(digits = 4, trace = FALSE)
      ),
      digits = 3
    )
    # wider than the console, and a correlation matrix has no variances
    print(bend(RG, method_jorjani(), type = "R", control = no_trace))
  })
})

test_that("print() describes a method or the control settings", {
  expect_snapshot({
    method_scaled_clip(eps = 2e-3)
    new_bend_method(
      step = \(mat) mat,
      supports = "R",
      weights = "none",
      call = quote(my_method())
    )
    weights_hadamard(n = W)
    new_weight_method(
      init = \() 1,
      update = \(mat, target) target,
      call = quote(my_weights())
    )
    fill_within_bounds(fill_mean())
    bend_control()
    bend_control(max_iter = 1e5, max_condition = 1000, digits = 4)
    bend_control(max_correlation = 0.8, digits = 1, rounding = "decimals")
  })
})

test_that("the rounding is labelled in the singular and the plural", {
  expect_equal(rounding_label(1L, "decimals"), "1 decimal")
  expect_equal(rounding_label(2L, "decimals"), "2 decimals")
  expect_equal(rounding_label(1L, "significant"), "1 significant digit")
  expect_equal(rounding_label(4L, "significant"), "4 significant digits")
})

test_that("print() returns its input invisibly", {
  fit <- bend(V, method_jorjani(), control = no_trace)
  sens <- bend_sensitivity(V, method_jorjani(), weights = two_weights())
  objects <- list(
    fit,
    summary(fit),
    sens,
    summary(sens),
    method_jorjani(),
    weights_none(),
    fill_trio(),
    bend_control()
  )

  for (x in objects) {
    capture.output(out <- expect_invisible(print(x)))
    expect_identical(out, x)
  }
})

test_that("the functions in the footers link to their help pages", {
  withr::local_options(
    cli.num_colors = 256L,
    cli.hyperlink = TRUE,
    cli.hyperlink_help = TRUE
  )
  topics <- function(x) {
    footer <- grep("# ", capture.output(print(x)), value = TRUE)
    links <- regmatches(
      footer,
      gregexpr("(?<=bendR::)[a-z._]+", footer, perl = TRUE)
    )
    unlist(links)
  }

  expect_equal(
    topics(bend(RG, method_jorjani(), type = "R", control = no_trace)),
    c("bend", "summary.bend", "autoplot.bend")
  )
  expect_equal(topics(method_jorjani()), "bend")
  expect_equal(topics(weights_none()), "bend")
  expect_equal(topics(fill_trio()), c("bend", "fill_missing"))
})
