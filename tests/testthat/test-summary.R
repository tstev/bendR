test_that("summary() compares the result to the input", {
  fit <- bend(V, weights = weights_hadamard(n = W), control = no_trace)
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

  # correlation matrices: no correlation scale
  expect_null(
    summary(
      bend(RG, method = method_schaeffer(), control = no_trace)
    )$correlation
  )

  # locations use dimnames when present
  named <- V
  dimnames(named) <- list(paste0("t", 1:5), paste0("t", 1:5))
  s <- summary(bend(named, control = no_trace))
  expect_equal(c(s$deviation$row, s$deviation$col), c("t2", "t2"))
  expect_equal(c(s$correlation$row, s$correlation$col), c("t2", "t4"))
  expect_equal(
    summary(bend(V, control = no_trace))$deviation[c("row", "col")],
    list(row = 2L, col = 2L)
  )

  # no correlation scale without positive variances
  negative <- V
  diag(negative)[1] <- -1
  expect_null(summary(bend(negative, control = no_trace))$correlation)
})

test_that("summary() leaves out the filled elements", {
  gaps <- with_gaps(V)
  fit <- bend(gaps, fill = fill_zero())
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
  fit <- bend(gaps, fill = fill_value(0.5))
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
  expect_null(summary(bend(V))$filled)
})

test_that("summary() reports the change in the variances", {
  fit <- bend(V, weights = weights_hadamard(n = W), control = no_trace)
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
    rownames(summary(bend(named, control = no_trace))$variances),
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
  expect_null(summary(bend(negative, control = no_trace))$variances)
})

test_that("summary() counts the fixed elements once per pair of traits", {
  w <- 1 / W
  w[1, 2] <- w[2, 1] <- 0
  fit <- bend(
    V,
    weights = weights_hadamard(multipliers = w),
    control = no_trace
  )

  expect_equal(summary(fit)$fixed, 1L)
  expect_equal(summary(bend(V, control = no_trace))$fixed, 0L)
})

test_that("print() of summary() describes the changes", {
  named <- V
  dimnames(named) <- list(paste0("t", 1:5), paste0("t", 1:5))
  fixed <- 1 / W
  fixed[1, 2] <- fixed[2, 1] <- fixed[1, 3] <- fixed[3, 1] <- 0

  expect_snapshot({
    summary(bend(V, weights = weights_hadamard(n = W), control = no_trace))
    summary(
      bend(
        V,
        weights = weights_hadamard(multipliers = fixed),
        control = no_trace
      )
    )
    summary(bend(RG, method = method_schaeffer(), control = no_trace))
    print(summary(bend(named, control = no_trace)), digits = 3)
    summary(
      bend(RG, control = bend_control(max_correlation = 0.8, trace = FALSE))
    )
    print(
      summary(bend(
        with_gaps(RG, rbind(c(1, 4), c(2, 9))),
        fill = fill_trio(),
        control = no_trace
      )),
      digits = 3
    )
  })
})
