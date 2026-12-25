test_that("method_weighted_nearest() satisfies the bend method contract", {
  equal <- function(n) matrix(1, n, n)
  fit <- bend(V, method_weighted_nearest(equal(nrow(V))), control = no_trace)
  expect_identical(fit$converged, TRUE)
  expect_identical(is_pd(fit$result), TRUE)

  pd <- pd_cov_matrix()
  unchanged <- bend(pd, method_weighted_nearest(equal(nrow(pd))))
  expect_identical(unchanged$iterations, 0L)
  expect_equal(unchanged$result, pd)
})

test_that("method_weighted_nearest() equals method_higham() for equal errors", {
  se <- matrix(0.1, nrow(RG), nrow(RG))
  expect_equal(
    bend(RG, method_weighted_nearest(se))$result,
    bend(RG, method_higham())$result,
    tolerance = 1e-6
  )
})

test_that("no positive-definite matrix nearby is closer to the estimates", {
  se <- rg_se()
  eps <- 1e-4
  fit <- bend(RG, method_weighted_nearest(se, eps = eps))
  off <- upper.tri(RG)
  distance <- function(x) sum(((x - RG)[off] / se[off])^2)
  expect_equal(min(fit$eigenvalues$after), eps, tolerance = 1e-3)

  # mixtures with other matrices with the same floor have the floor as well
  withr::local_seed(1)
  others <- replicate(50, simplify = FALSE, {
    x <- stats::cov2cor(crossprod(matrix(rnorm(14 * 20), 20)))
    mixed <- 0.999 * fit$result + 0.001 * ((1 - eps) * x + eps * diag(14))
    distance(mixed)
  })
  expect_gt(min(unlist(others)), distance(fit$result))
})

test_that("the result is the exact solution of a published example", {
  # Example 2.3 of Qi and Sun (2011), doi:10.1093/imanum/drp031. Their weight of
  # 0 is a missing element here. They print t2 as 1 - t1^2, but the eigenvalues
  # they give, 2.9505 and 1.0495, are those of 1 - 2 * t1^2
  mat <- matrix(
    c(1, NA, 1, -1, NA, 1, -1, 1, 1, -1, 1, 0.5, -1, 1, 0.5, 1),
    nrow = 4
  )
  fit <- bend(
    mat,
    method_weighted_nearest(matrix(1, 4, 4), eps = 1e-7),
    type = "R",
    fill = fill_value(0),
    control = bend_control(tol = 1e-9)
  )

  root <- sqrt(109 / 108)
  t1 <- ((root + 1) / 4)^(1 / 3) - ((root - 1) / 4)^(1 / 3)
  t2 <- 1 - 2 * t1^2
  solution <- matrix(
    c(1, -1, t1, -t1, -1, 1, -t1, t1, t1, -t1, 1, t2, -t1, t1, t2, 1),
    nrow = 4
  )
  expect_equal(fit$result, solution, tolerance = 1e-5)
  expect_equal(fit$eigenvalues$after[1:2], c(2.9505, 1.0495), tolerance = 1e-4)
})

test_that("a precise estimate moves less than with method_higham()", {
  se <- rg_se()
  moved <- function(fit) abs(fit$result - RG)
  precise <- upper.tri(se) & se <= 0.01

  expect_lt(
    max(moved(bend(RG, method_weighted_nearest(se)))[precise]),
    max(moved(bend(RG, method_higham()))[precise])
  )
})

test_that("a diagonal of 0 in `se` keeps the variances", {
  scale <- sqrt(outer(diag(V), diag(V)))
  se <- sqrt(2 / W)
  diag(se) <- 0
  fit <- bend(V, method_weighted_nearest(se * scale))
  on_correlations <- bend(stats::cov2cor(V), method_weighted_nearest(se))

  expect_equal(diag(fit$result), diag(V))
  expect_equal(fit$result, on_correlations$result * scale)
})

test_that("each variance and covariance counts once in the distance", {
  # with variances a and covariance b > a, the closest singular matrix has all
  # elements x: the smallest 2 * (x - a)^2 / s^2 + (x - b)^2 / t^2
  a <- 1
  b <- 1.3
  s <- 0.2
  t <- 0.1
  mat <- matrix(c(a, b, b, a), 2)
  se <- matrix(c(s, t, t, s), 2)
  fit <- bend(
    mat,
    method_weighted_nearest(se, eps = 1e-7),
    type = "V",
    control = bend_control(tol = 1e-9)
  )

  x <- (2 * a / s^2 + b / t^2) / (2 / s^2 + 1 / t^2)
  expect_equal(fit$result, matrix(x, 2, 2), tolerance = 1e-5)
})

test_that("the units don't change how a covariance matrix is bent", {
  se <- sqrt(2 / W) * sqrt(outer(diag(V), diag(V)))
  units <- outer(10^(seq_len(nrow(V)) - 3), 10^(seq_len(nrow(V)) - 3))
  fit <- bend(V, method_weighted_nearest(se))

  expect_equal(
    bend(V * units, method_weighted_nearest(se * units))$result,
    fit$result * units,
    tolerance = 1e-6
  )
})

test_that("standard errors are matched by name", {
  se <- rg_se()
  other <- rev(rownames(se))
  expect_equal(
    bend(RG, method_weighted_nearest(se[other, other]))$result,
    bend(RG, method_weighted_nearest(se))$result
  )
})

test_that("an element with a standard error of 0 keeps its value", {
  mat <- matrix(c(1, 0.9, 0.2, 0.9, 1, 0.8, 0.2, 0.8, 1), 3)
  se <- matrix(0.1, 3, 3)
  se[1, 2] <- se[2, 1] <- 0
  fit <- bend(mat, method_weighted_nearest(se))

  expect_identical(fit$converged, TRUE)
  expect_equal(fit$result[1, 2], 0.9)
  expect_identical(which(fit$fixed), c(2L, 4L))

  # all three can't be kept
  expect_warning(
    fit <- bend(mat, method_weighted_nearest(0 * se)),
    class = "bendR_warning_not_converged"
  )
  expect_equal(fit$result, mat)
})

test_that("bend() says when a standard error of 0 keeps elements fixed", {
  withr::local_options(rlib_message_verbosity = "default")
  expect_snapshot(
    cnd_class = TRUE,
    {
      fit <- bend(RG, method_weighted_nearest(RG_SE), type = "R")
      sens <- bend_sensitivity(
        RG,
        method = list(
          published = method_weighted_nearest(RG_SE),
          floored = method_weighted_nearest(pmax(RG_SE, 0.005))
        ),
        type = "R"
      )
      bend(
        RG,
        method_weighted_nearest(RG_SE),
        type = "R",
        control = bend_control(max_correlation = 0.8)
      )
    },
    error = TRUE
  )
  expect_identical(summary(fit)$fixed, 2L)

  # a variance that is kept is a choice, and an element without an estimate
  # isn't fixed
  se <- sqrt(2 / W) * 100
  diag(se) <- 0
  gap <- V
  gap[1, 2] <- gap[2, 1] <- NA
  expect_no_message(bend(V, method_weighted_nearest(se)))
  expect_no_message(
    fit <- bend(gap, method_weighted_nearest(se), fill = fill_value(0)),
    class = "bendR_message_fixed"
  )
  expect_null(fit$fixed)
})

test_that("print() shows the elements that the method keeps fixed", {
  mat <- matrix(c(1, 0.9, 0.2, 0.9, 1, 0.8, 0.2, 0.8, 1), 3)
  se <- matrix(0.1, 3, 3)
  se[1, 2] <- se[2, 1] <- 0
  expect_snapshot(print(bend(mat, method_weighted_nearest(se), type = "R")))
})

test_that("the filled value of a missing element doesn't change the others", {
  se <- rg_se()
  mat <- RG
  mat["MAS", "CI"] <- mat["CI", "MAS"] <- NA
  se["MAS", "CI"] <- se["CI", "MAS"] <- NA
  low <- bend(mat, method_weighted_nearest(se), fill = fill_value(-0.5))
  high <- bend(mat, method_weighted_nearest(se), fill = fill_value(0.5))

  expect_equal(
    low$result[!is.na(mat)],
    high$result[!is.na(mat)],
    tolerance = 1e-6
  )
})

test_that("method_weighted_nearest() checks the matrix against `se`", {
  se <- rg_se()
  gap <- se
  gap[1, 2] <- gap[2, 1] <- NA
  renamed <- se
  rownames(renamed)[1] <- colnames(renamed)[1] <- "other"
  negative <- diag(c(1, -1))

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    bend(RG, method_weighted_nearest(se[1:3, 1:3]))
    bend(RG, method_weighted_nearest(renamed))
    bend(RG, method_weighted_nearest(gap))
    bend(negative, method_weighted_nearest(diag(2)), type = "V")
    bend(RG, method_weighted_nearest(se), weights = weights_hadamard(se = se))
  })
})

test_that("method_weighted_nearest() checks its input", {
  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    method_weighted_nearest()
    method_weighted_nearest(se = matrix(1:4, 2))
    method_weighted_nearest(se = -diag(2))
    method_weighted_nearest(se = diag(2), eps = 1)
    method_weighted_nearest(se = diag(2), conv_tol = 2)
  })
})
