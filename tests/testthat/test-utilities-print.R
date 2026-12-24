test_that("a number is scientific only below 0.0001 or from 100,000", {
  expect_equal(
    format_number(c(-18.5235, 1e-4, 9.94e-5, -5.1e-11, 0, 99900, 1e5, NA), 3),
    c(
      "-18.5",
      "0.0001",
      "9.94e-05",
      "-5.10e-11",
      "0",
      "99900",
      "1.00e+05",
      "NA"
    )
  )
  # an eigenvalue floored at 1e-4 can end up just below it
  expect_equal(format_number(1e-4 - 1e-16, 3), "0.0001")
})

test_that("a condition number is written in full", {
  expect_equal(
    format_condition(c(1, 3.24, 998.6, 1004.2, 26612345, 1e16, NA)),
    c("1", "3.2", "999", "1,004", "26,600,000", "10,000,000,000,000,000", "NA")
  )
})

test_that("thousands are marked with a comma for any decimal mark", {
  withr::local_options(OutDec = ",")

  expect_no_warning(status <- bend_status(TRUE, TRUE, 2453L))
  expect_equal(status, "Positive-definite after 2,453 iterations")
})

test_that("a change shows enough digits to see it", {
  expect_equal(
    format_change(0.66, 0.124, 3, format_correlation),
    "0.660 -> 0.124"
  )
  expect_equal(format_change(-0.46324, -0.46312, 3), "-0.4632 -> -0.4631")
  expect_equal(format_change(2, 2, 3), "2")
})

test_that("a percentage that isn't zero doesn't look like zero", {
  expect_equal(
    format_percent(c(0.0948, 0, 4e-6), 3, flag = "+"),
    c("+9.5%", "+0.0%", "+0.0004%")
  )
})

test_that("only the functions of bendR link to a help page", {
  own <- quote(weights_hadamard(se = m[1:3, 1:3]))
  # no links in tests, as in a terminal without support
  expect_equal(call_link(own), "weights_hadamard(se = m[1:3, 1:3])")

  withr::local_options(
    cli.num_colors = 256L,
    cli.hyperlink = TRUE,
    cli.hyperlink_help = TRUE
  )
  link <- call_link(own)
  expect_match(link, "help:bendR::weights_hadamard", fixed = TRUE)
  expect_equal(cli::ansi_strip(link), "weights_hadamard(se = m[1:3, 1:3])")

  expect_equal(call_link(quote(my_method(k = 2))), "my_method(k = 2)")
  expect_equal(call_link(quote(pkg::bend(1))), "pkg::bend(1)")
})
