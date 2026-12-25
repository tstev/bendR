test_that("write_matrix() writes the lower triangle in two forms", {
  file <- withr::local_tempfile()
  x <- matrix(c(1, 0.41, 0, 0.41, 1, 0.73, 0, 0.73, 1), nrow = 3)

  write_matrix(x, file, digits = 2)
  expect_equal(readLines(file), c("1.00", "0.41 1.00", "0.00 0.73 1.00"))

  write_matrix(x, file, form = "sparse", digits = 2)
  expect_equal(
    readLines(file),
    c("1 1 1.00", "2 1 0.41", "2 2 1.00", "3 2 0.73", "3 3 1.00")
  )
})

test_that("write_matrix() takes the digits of the bend", {
  file <- withr::local_tempfile()
  fit <- bend(
    V,
    method = method_scaled_clip(),
    control = bend_control(digits = 4, trace = FALSE)
  )

  expect_no_message(write_matrix(fit, file))
  written <- as.matrix(read.table(file, fill = TRUE, col.names = 1:5))
  expect_equal(
    written[lower.tri(written, diag = TRUE)],
    fit$result[lower.tri(fit$result, diag = TRUE)]
  )

  # and its rounding, also for another number of digits
  decimals <- bend(
    V,
    method = method_scaled_clip(),
    control = bend_control(digits = 4, rounding = "decimals", trace = FALSE)
  )
  write_matrix(decimals, file, digits = 1)
  expect_equal(readLines(file)[1], "103.3")

  # no exponents, also for small and large values
  write_matrix(diag(c(1.23456e-7, 1.23456e7)), file, digits = 3)
  expect_equal(readLines(file), c("0.000000123", "0 12300000"))
})

test_that("write_matrix() chooses 6 digits when none are given", {
  withr::local_options(rlib_message_verbosity = "default")
  file <- withr::local_tempfile()
  fit <- bend(V, method = method_scaled_clip(), control = no_trace)

  expect_snapshot(write_matrix(fit, file))
  expect_equal(readLines(file)[1], "103.25")

  expect_message(write_matrix(diag(2), file), class = "bendR_message_digits")
  expect_equal(readLines(file), c("1.000000", "0.000000 1.000000"))
})

test_that("write_matrix() warns when rounding undoes the bend", {
  file <- withr::local_tempfile()
  fit <- bend(V, method_jorjani(), control = no_trace)

  expect_snapshot(write_matrix(fit, file, digits = 4))
  expect_warning(
    write_matrix(fit, file, digits = 4),
    class = "bendR_warning_not_pd_as_written"
  )
  expect_length(readLines(file), 5)
})

test_that("write_matrix() writes the digits it checked", {
  file <- withr::local_tempfile()
  x <- matrix(c(1, 0.12345678901234567, 0.12345678901234567, 1), 2)

  write_matrix(x, file, digits = 18, rounding = "significant")
  line <- readLines(file)[2]
  # the last digits differ between platforms, so only count them
  expect_match(line, "^0[.][0-9]{18} 1$")
  expect_equal(as.numeric(sub(" .*", "", line)), x[2, 1])
})

test_that("write_matrix() checks its input", {
  file <- withr::local_tempfile()
  expect_snapshot(error = TRUE, {
    write_matrix(matrix(1:6, 2), file)
    write_matrix(diag(2), file, form = "upper")
    write_matrix(diag(2), file, digits = -1)
    write_matrix(2 * diag(2), file, digits = 0)
    write_matrix(diag(2), file, digits = 23, rounding = "significant")
    write_matrix(diag(2), file, digits = 325)
  })
})
