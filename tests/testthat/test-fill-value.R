test_that("fill_value() fills with a constant", {
  gaps <- with_gaps(RG, rbind(c(1, 3), c(2, 5)))
  filled <- fill_missing(gaps, fill = fill_value(0.25))

  expect_all_equal(filled[is.na(gaps)], 0.25)
  expect_equal(filled[!is.na(gaps)], RG[!is.na(gaps)])
})

test_that("fill_value() takes values from a matrix, only at missing elements", {
  gaps <- with_gaps(RG, cbind(1, 4))
  prior <- RG
  prior[] <- NA
  prior[1, 4] <- prior[4, 1] <- -0.3

  filled <- fill_missing(gaps, fill = fill_value(prior), type = "R")
  expect_equal(filled[1, 4], -0.3)
  expect_equal(filled[!is.na(gaps)], RG[!is.na(gaps)])
})

test_that("fill_value() matches a matrix of values by name", {
  gaps <- with_gaps(RG, cbind(1, 4))
  shuffled <- rev(rownames(RG))
  prior <- RG[shuffled, shuffled]

  filled <- fill_missing(gaps, fill = fill_value(prior), type = "R")
  expect_equal(filled, RG, ignore_attr = "missing")
})

test_that("fill_value() accepts an edited result of fill_missing()", {
  gaps <- with_gaps(RG, cbind(1, 4))
  edited <- fill_missing(gaps, fill = fill_mean(), type = "R")
  edited[1, 4] <- edited[4, 1] <- 0.1

  fit <- bend(
    gaps,
    method = method_jorjani(),
    fill = fill_value(edited),
    type = "R",
    control = no_trace
  )
  expect_equal(fit$filled[1, 4], 0.1)
})

test_that("fill_value() checks its value", {
  gaps <- with_gaps(RG, cbind(1, 4))
  other_names <- RG
  rownames(other_names)[1] <- colnames(other_names)[1] <- "other"
  one_sided_na <- RG
  one_sided_na[1, 2] <- NA

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    fill_value(2)
    fill_value("a")
    fill_value(non_symmetric_matrix())
    bend(gaps, method_jorjani(), fill = fill_value(one_sided_na), type = "R")
    bend(gaps, method_jorjani(), fill = fill_value(RG[1:5, 1:5]), type = "R")
    bend(gaps, method_jorjani(), fill = fill_value(gaps), type = "R")
    bend(gaps, method_jorjani(), fill = fill_value(other_names), type = "R")
    bend(
      gaps,
      method_jorjani(),
      fill = fill_value(replace(RG, TRUE, 1.5)),
      type = "R"
    )
  })
})
