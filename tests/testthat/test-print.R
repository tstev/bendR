test_that("print() summarises the result", {
  # both stall; the stall warnings are tested with the stalls themselves
  unchanged <- suppressWarnings(
    bend(
      V,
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
      bend(V, weights = weights_hadamard(n = W), control = no_trace),
      digits = 3
    )
    print(bend(V, control = bend_control(trace = TRUE)), digits = 3)
    print(unchanged, digits = 3)
    print(
      bend(
        V,
        weights = weights_hadamard(multipliers = one_fixed),
        control = no_trace
      ),
      digits = 3
    )
    print(ill_conditioned, digits = 3)
    print(
      bend(V, control = bend_control(max_correlation = 0.8, trace = FALSE)),
      digits = 3
    )
    print(
      bend(with_gaps(V), fill = fill_trio(), control = no_trace),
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
  })
})

test_that("the rounding is labelled in the singular and the plural", {
  expect_equal(rounding_label(1L, "decimals"), "1 decimal")
  expect_equal(rounding_label(2L, "decimals"), "2 decimals")
  expect_equal(rounding_label(1L, "significant"), "1 significant digit")
  expect_equal(rounding_label(4L, "significant"), "4 significant digits")
})
