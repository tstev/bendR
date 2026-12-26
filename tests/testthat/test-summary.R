test_that("summary() compares the result to the input", {
  fit <- bend(
    V,
    method_jorjani(),
    weights = weights_hadamard(n = W),
    control = no_trace
  )
  s <- summary(fit)

  expect_s3_class(s, "summary.bend")
  ev <- fit$eigenvalues$after
  expect_equal(
    s$min_eigenvalue,
    c(before = min(fit$eigenvalues$before), after = min(ev))
  )
  expect_equal(s$condition, c(before = NA, after = max(ev) / min(ev)))

  change <- (fit$result - V)[upper.tri(V, diag = TRUE)]
  expect_equal(s$deviation$aad, mean(abs(change)))
  expect_equal(s$deviation$rmsd, sqrt(mean(change^2)))
  expect_equal(s$deviation$max_change, max(abs(change)))
  expect_equal(
    abs(fit$result - V)[s$deviation$row, s$deviation$col],
    max(abs(change))
  )

  delta <- fit$result - V
  expect_equal(
    s$distance,
    c(
      total = sqrt(sum(delta^2)),
      relative = sqrt(sum(delta^2)) / sqrt(sum(V^2)),
      spectral = norm(delta, type = "2")
    )
  )

  r_change <- (stats::cov2cor(fit$result) - stats::cov2cor(V))[upper.tri(V)]
  expect_equal(s$correlation$aad, mean(abs(r_change)))
  expect_equal(s$correlation$rmsd, sqrt(mean(r_change^2)))
  expect_equal(s$correlation$max_change, max(abs(r_change)))
})

test_that("summary() has no correlation scale for a correlation matrix", {
  # correlation matrices: no correlation scale
  expect_null(
    summary(
      bend(RG, method = method_schaeffer(), control = no_trace)
    )$correlation
  )

  # nor without positive variances
  negative <- V
  diag(negative)[1] <- -1
  expect_null(
    summary(bend(negative, method_jorjani(), control = no_trace))$correlation
  )
})

test_that("summary() reports the locations with dimnames or by position", {
  named <- V
  dimnames(named) <- list(paste0("t", 1:5), paste0("t", 1:5))
  s <- summary(bend(named, method_jorjani(), control = no_trace))

  expect_equal(c(s$deviation$row, s$deviation$col), c("t2", "t2"))
  expect_equal(c(s$correlation$row, s$correlation$col), c("t2", "t4"))
  expect_equal(
    summary(bend(V, method_jorjani(), control = no_trace))$deviation[c(
      "row",
      "col"
    )],
    list(row = 2L, col = 2L)
  )
})

test_that("summary() leaves out the filled elements", {
  gaps <- with_gaps(V)
  fit <- bend(gaps, method_jorjani(), fill = fill_zero())
  s <- summary(fit)

  delta <- fit$result - fit$filled
  delta[fit$missing] <- 0
  keep <- upper.tri(V, diag = TRUE) & !fit$missing
  last <- fit$trace[nrow(fit$trace), ]

  expect_equal(s$deviation$aad, mean(abs(delta[keep])))
  expect_equal(s$distance[["total"]], last$distance)
  expect_equal(s$distance[["relative"]], last$relative_distance)
  expect_equal(
    s$distance[["spectral"]],
    max(abs(eigen(delta, symmetric = TRUE, only.values = TRUE)$values))
  )
})

test_that("summary() reports the filled elements as correlations", {
  gaps <- with_gaps(V)
  fit <- bend(gaps, method_jorjani(), fill = fill_value(0.5))
  bounds <- correlation_bounds(cov2cor(gaps))

  expect_equal(
    summary(fit)$filled,
    data.frame(
      row = 1L,
      col = 3L,
      filled = 0.5,
      result = cov2cor(fit$result)[1, 3],
      lower = bounds$lower[1, 3],
      upper = bounds$upper[1, 3]
    )
  )
  expect_null(summary(bend(V, method_jorjani()))$filled)
})

test_that("summary() reports the change in the variances", {
  fit <- bend(
    V,
    method_jorjani(),
    weights = weights_hadamard(n = W),
    control = no_trace
  )
  after <- diag(fit$result)

  expect_equal(
    summary(fit)$variances,
    data.frame(
      before = diag(V),
      after = after,
      relative = (after - diag(V)) / diag(V)
    )
  )

  # the rows are named after the traits when the matrix has names
  named <- V
  dimnames(named) <- list(paste0("t", 1:5), paste0("t", 1:5))
  expect_equal(
    rownames(
      summary(bend(named, method_jorjani(), control = no_trace))$variances
    ),
    paste0("t", 1:5)
  )

  # correlation matrices have no variances to report
  expect_null(
    summary(
      bend(RG, method = method_schaeffer(), control = no_trace)
    )$variances
  )

  # nor is there a relative change without positive variances
  negative <- V
  diag(negative)[1] <- -1
  expect_null(
    summary(bend(negative, method_jorjani(), control = no_trace))$variances
  )
})

test_that("summary() counts the fixed elements once per pair of traits", {
  w <- 1 / W
  w[1, 2] <- w[2, 1] <- 0
  fit <- bend(
    V,
    method = method_jorjani(),
    weights = weights_hadamard(multipliers = w),
    control = no_trace
  )

  expect_equal(summary(fit)$fixed, 1L)
  expect_equal(summary(bend(V, method_jorjani(), control = no_trace))$fixed, 0L)
})

test_that("summary() compares the changes with the standard errors", {
  fit <- bend(RG, method_jorjani(), type = "R", control = no_trace)
  s <- summary(fit, se = RG_SE)$se

  positive <- upper.tri(RG) & RG_SE > 0
  zero <- upper.tri(RG) & RG_SE == 0
  change <- abs(fit$result - RG)
  ratio <- change[positive] / RG_SE[positive]
  expect_equal(s$n, sum(positive))
  expect_equal(s$over_1, sum(ratio > 1))
  expect_equal(s$over_2, sum(ratio > 2))
  expect_equal(s$max_change, max(ratio))
  expect_equal(change[s$row, s$col] / RG_SE[s$row, s$col], max(ratio))
  expect_equal(s$n_zero, sum(zero))
  expect_equal(s$n_zero_moved, sum(zero))
  expect_equal(s$max_zero_change, max(change[zero]))

  expect_null(summary(fit)$se)
})

test_that("summary() compares (co)variances with their standard errors", {
  fit <- bend(V, method_jorjani(), control = no_trace)
  se <- matrix(2, 5, 5)
  se[1, 1] <- 0.1
  s <- summary(fit, se = se)$se

  change <- abs(fit$result - V)
  expect_equal(s$n, 15L)
  expect_equal(s$max_change, change[1, 1] / 0.1)
  expect_equal(c(s$row, s$col), c(1L, 1L))
})

test_that("summary() matches the standard errors by name", {
  fit <- bend(RG, method_jorjani(), type = "R", control = no_trace)
  reverse <- rev(rownames(RG))

  expect_equal(
    summary(fit, se = RG_SE[reverse, reverse])$se,
    summary(fit, se = RG_SE)$se
  )
  expect_equal(
    summary(fit, se = unname(RG_SE))$se,
    summary(fit, se = RG_SE)$se
  )
})

test_that("summary() ignores standard errors that it doesn't need", {
  gaps <- with_gaps(RG)
  fit <- bend(
    gaps,
    method_jorjani(),
    fill = fill_zero(),
    type = "R",
    control = no_trace
  )
  expected <- summary(fit, se = RG_SE)$se
  expect_equal(expected$n + expected$n_zero, sum(!is.na(gaps[upper.tri(gaps)])))

  se <- RG_SE
  se[is.na(gaps)] <- NA
  diag(se) <- NA
  expect_equal(summary(fit, se = se)$se, expected)
})

test_that("a change of exactly 2 standard errors isn't more than 2", {
  from <- diag(3)
  to <- from
  # 0.3 - 0.1 is just above 2 * 0.1 in floating-point numbers
  from[1, 2] <- 0.1
  to[1, 2] <- 0.3
  s <- se_stats(from, to, matrix(0.1, 3, 3), diag = FALSE)

  expect_equal(s$over_1, 1L)
  expect_equal(s$over_2, 0L)
})

test_that("summary() checks its arguments", {
  fit <- bend(RG, method_jorjani(), type = "R", control = no_trace)
  missing <- negative <- renamed <- RG_SE
  missing[1, 2] <- missing[2, 1] <- NA
  negative[1, 2] <- negative[2, 1] <- -0.1
  rownames(renamed)[1] <- colnames(renamed)[1] <- "other"

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    summary(fit, se = 0.1)
    summary(fit, se = RG_SE[1:3, 1:3])
    summary(fit, se = missing)
    summary(fit, se = negative)
    summary(fit, se = renamed)
    summary(fit, SE = RG_SE)
  })
})

test_that("print() of summary() describes the changes in standard errors", {
  weighted <- weights_hadamard(se = RG_SE)
  only_zero <- matrix(0, 14, 14)

  expect_snapshot({
    fit <- bend(RG, method_jorjani(), type = "R", control = no_trace)
    summary(fit, se = RG_SE)
    # the summary itself is tested above
    print_se(summary(fit, se = only_zero)$se, digits = 3)
    fit_w <- bend(
      RG,
      method_jorjani(),
      weights = weighted,
      type = "R",
      control = no_trace
    )
    print_se(summary(fit_w, se = RG_SE)$se, digits = 3)
  })
})

test_that("print() of summary() describes the changes", {
  named <- V
  dimnames(named) <- list(paste0("t", 1:5), paste0("t", 1:5))
  fixed <- 1 / W
  fixed[1, 2] <- fixed[2, 1] <- fixed[1, 3] <- fixed[3, 1] <- 0

  expect_snapshot({
    summary(bend(
      V,
      method_jorjani(),
      weights = weights_hadamard(n = W),
      control = no_trace
    ))
    summary(
      bend(
        V,
        method = method_jorjani(),
        weights = weights_hadamard(multipliers = fixed),
        control = no_trace
      )
    )
    summary(bend(RG, method = method_schaeffer(), control = no_trace))
    print(
      summary(bend(named, method_jorjani(), control = no_trace)),
      digits = 3
    )
    summary(
      bend(
        RG,
        method_jorjani(),
        control = bend_control(max_correlation = 0.8, trace = FALSE)
      )
    )
    print(
      summary(bend(
        with_gaps(RG, rbind(c(1, 4), c(2, 9))),
        method = method_jorjani(),
        fill = fill_trio(),
        control = no_trace
      )),
      digits = 3
    )
  })
})
