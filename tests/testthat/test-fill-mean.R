test_that("fill_mean() fills with the mean of the known correlations", {
  gaps <- with_gaps(RG, rbind(c(1, 3), c(2, 5)))
  filled <- fill_missing(gaps, fill = fill_mean())

  known <- !is.na(gaps) & row(RG) != col(RG)
  expect_all_equal(filled[is.na(gaps)], mean(RG[known]))
})

test_that("fill_mean() uses the pair of groups of a missing element", {
  # traits 1 and 2 are group a, traits 3 and 4 group b
  # fmt: skip
  mat <- matrix(c(
    1.0, 0.8,  NA, 0.2,
    0.8, 1.0, 0.4, 0.6,
     NA, 0.4, 1.0,  NA,
    0.2, 0.6,  NA, 1.0
  ), nrow = 4)
  groups <- c("a", "a", "b", "b")

  filled <- fill_missing(mat, fill = fill_mean(groups = groups), type = "R")
  # between a and b: the mean of 0.2, 0.4 and 0.6
  expect_equal(filled[1, 3], 0.4)
  # within b nothing is known: the mean of all known correlations
  expect_equal(filled[3, 4], mean(c(0.8, 0.2, 0.4, 0.6)))
  expect_equal(filled[4, 3], filled[3, 4])
})

test_that("fill_mean() matches named groups to the row names", {
  gaps <- with_gaps(RG, cbind(1, 4))
  groups <- stats::setNames(ren_traits$group, ren_traits$trait)

  by_position <- fill_missing(gaps, fill = fill_mean(unname(groups)))
  by_name <- fill_missing(gaps, fill = fill_mean(rev(groups)))
  expect_equal(by_name, by_position)

  disease <- groups == "disease"
  milk <- groups == "milk production"
  expect_equal(by_name[1, 4], mean(gaps[disease, milk], na.rm = TRUE))
})

test_that("fill_mean() checks its groups", {
  gaps <- with_gaps(RG, cbind(1, 4))
  all_missing <- matrix(c(1, NA, NA, 1), nrow = 2)
  other_names <- stats::setNames(1:14, c("other", rownames(RG)[-1]))

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    fill_mean(groups = list(1, 2))
    fill_mean(groups = c("a", NA))
    bend(gaps, method_jorjani(), fill = fill_mean(groups = 1:3))
    bend(gaps, method_jorjani(), fill = fill_mean(groups = other_names))
    bend(all_missing, method_jorjani(), fill = fill_mean(), type = "R")
  })
})
