test_that("summary() has the changes of each bend of bend_sensitivity()", {
  sens <- bend_sensitivity(
    RG,
    method_jorjani(),
    weights = two_se_weights(),
    type = "R"
  )
  bends <- summary(sens, se = RG_SE)$bends
  second <- summary(sens$results[[2]], se = RG_SE)

  expect_equal(bends$bend, 1:2)
  expect_equal(bends$weights, c("none", "se"))
  expect_equal(bends$relative_distance[2], second$distance[["relative"]])
  expect_equal(bends$max_change[2], second$deviation$max_change)
  expect_equal(bends$se_rmsd[2], second$se$rmsd)
  expect_equal(bends$se_over_2[2], second$se$over_2)
  expect_equal(bends$se_max_change[2], second$se$max_change)
  expect_equal(bends$condition[2], second$condition[["after"]])

  # without standard errors there is nothing in standard errors
  columns <- names(summary(sens)$bends)
  expect_disjoint(columns, c("se_rmsd", "se_over_2", "se_max_change"))
})

test_that("summary() compares the bends of a (co)variance matrix", {
  sens <- bend_sensitivity(V, method_jorjani(), weights = two_weights())
  bends <- summary(sens)$bends
  first <- summary(sens$results[[1]])
  expect_equal(bends$max_change[1], first$correlation$max_change)
  expect_equal(
    bends$max_variance_change[1],
    max(abs(first$variances$relative))
  )

  # no correlations or percentages for a variance that isn't positive
  mat <- V
  mat[1, 1] <- -5
  negative <- summary(bend_sensitivity(
    mat,
    method_jorjani(),
    weights = two_weights()
  ))$bends
  expect_all_true(is.na(negative$max_change))
  expect_all_true(is.na(negative$max_variance_change))
})

test_that("best_bends() marks the lowest printed value that converged", {
  expect_equal(
    best_bends(c(3, 1, 2), c("3", "1", "2"), c(TRUE, FALSE, TRUE)),
    c(FALSE, FALSE, TRUE)
  )
  # a tie as printed
  expect_equal(
    best_bends(c(1.01, 1.02, 2), c("1", "1", "2"), rep(TRUE, 3)),
    c(TRUE, TRUE, FALSE)
  )
  expect_equal(
    best_bends(c(NA, 1, 2), c("NA", "1", "2"), rep(TRUE, 3)),
    c(FALSE, TRUE, FALSE)
  )
  # nothing to choose
  expect_all_false(best_bends(c(1, 1), c("1", "1"), c(TRUE, TRUE)))
  expect_all_false(best_bends(c(1, 2), c("1", "2"), c(FALSE, FALSE)))
})

test_that("summary() of bend_sensitivity() checks its arguments", {
  sens <- bend_sensitivity(V, method_jorjani(), weights = two_weights())
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    summary(sens, se = matrix(1, 2, 2))
    summary(sens, SE = W)
    print(summary(sens), n = "all")
  })
})

test_that("print() of the comparison shows the bends and marks the best", {
  withr::local_options(width = 80)
  few <- bend_control(max_iter = 20)
  expect_snapshot({
    sens <- bend_sensitivity(
      RG,
      method_jorjani(),
      weights = two_se_weights(),
      type = "R"
    )
    summary(sens, se = RG_SE)
    # with a bend that didn't converge, and one row
    print(
      summary(bend_sensitivity(
        V,
        method_jorjani(),
        weights = two_weights(),
        control = few
      )),
      n = 1
    )
    # with a constant fill method
    summary(bend_sensitivity(
      with_gaps(RG),
      method = list(low = method_jorjani(), high = method_jorjani(eps = 0.1)),
      fill = fill_trio(),
      type = "R"
    ))
  })
})
