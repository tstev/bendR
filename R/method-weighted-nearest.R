#' Nearest matrix weighted by standard errors
#'
#' Finds the positive-definite matrix that is closest to the estimates, with
#' every change measured in standard errors. An element with a small standard
#' error changes less than one with a large standard error. The idea comes from
#' \insertCite{henshall2002;textual}{bendR}; see "Origin".
#'
#' Like [method_higham()], it doesn't stop at the first positive-definite matrix
#' but runs until the matrix no longer changes, because only then is it the
#' closest one. If all correlations have the same standard error, the two give
#' the same correlation matrix. The standard errors belong to the method, so use
#' it without `weights`.
#'
#' @param se The standard errors, a symmetric matrix the size of the matrix
#'   being bent and on its scale. An element with a standard error of 0 keeps
#'   its value. See "Standard errors".
#' @param eps The floor for the eigenvalues of the result on the correlation
#'   scale, a number between 0 and 1. It must be above `bend_control(tol = )`.
#' @param conv_tol The convergence tolerance on the correlation scale, a number
#'   between 0 and 1.
#'
#' @inherit new_bend_method return
#' @section Standard errors:
#'
#' * For a correlation matrix, give the standard errors of the correlations. The
#'   diagonal isn't used.
#' * For a covariance matrix, give those of the covariances, with those of the
#'   variances on the diagonal. The variances can change as far as their
#'   standard errors allow. A diagonal of 0 keeps them.
#' * An element with a standard error of 0 keeps its value, and [bend()] says
#'   how many covariances or correlations that are. If such elements contradict
#'   each other, no positive-definite matrix has them all, and [bend()] doesn't
#'   converge.
#' * An element that was missing and has been filled has no estimate, so it can
#'   take any value. Its standard error isn't used and can be `NA`.
#'
#' If `se` and the matrix both have row and column names, they are matched by
#' name, otherwise by position.
#'
#' ```{r child = "man/rmd/se-zero.Rmd"}
#' ```
#'
#' @section Covariance matrices:
#'
#' A correlation can also change because its variances do. This is strongest for
#' a precise covariance between traits with imprecise variances.
#'
#' The method works on the matrix divided by the standard deviations of the
#' estimates, so the units of the traits don't matter. The variances must be
#' positive.
#'
#' If you have correlations and variances separately, combine them with
#' [cor2cov()], and multiply the standard errors of the correlations by the
#' standard deviations of the two traits, as in the examples. To keep the
#' variances, you can also bend the correlation matrix and convert the result.
#'
#' @section Algorithm:
#'
#' With \eqn{a} the estimates and \eqn{s} their standard errors, the result is
#' the matrix \eqn{x} with the smallest
#'
#' \deqn{\sum_{i \ge j} (x_{ij} - a_{ij})^2 / s_{ij}^2}{sum((x - a)^2 / s^2)}
#'
#' of all matrices with eigenvalues of at least `eps`, and with a unit diagonal
#' for a correlation matrix. If every element has a standard error, there is
#' only one such matrix.
#'
#' The method finds it with the alternating direction method of multipliers
#' \insertCite{boyd2011}{bendR}. Each iteration floors the eigenvalues at `eps`,
#' and then moves each element to a weighted mean of its estimate and its value
#' in the floored matrix. It also keeps track of the difference between the two,
#' so that they become equal.
#'
#' Rounding with `bend_control(digits = )` or capping with
#' `bend_control(max_correlation = )` changes the matrix after the method has
#' calculated it, so the result is then no longer exactly the closest matrix,
#' and a capped matrix may not become positive-definite.
#'
#' @section Origin:
#'
#' \insertCite{henshall2002;textual}{bendR} proposed to look for the
#' positive-definite matrix at the smallest distance from the estimates,
#' weighted by their standard errors. John Henshall's program FLBEND does this.
#' It is part of PDMATRIX, which is available from
#' [Karin Meyer's website](http://didgeridoo.une.edu.au/km/pdmatrix.php).
#'
#' `method_weighted_nearest()` is a separate implementation of that idea and
#' doesn't use the code of FLBEND. The results differ, because:
#'
#' * FLBEND always measures the distance on the variances and covariances.
#'   `method_weighted_nearest()` measures it on the scale of the matrix it is
#'   given.
#' * FLBEND searches at random, so its result depends on the seeds of the random
#'   numbers. `method_weighted_nearest()` always gives the same result.
#' * The floor `eps` and the treatment of fixed and missing elements are
#'   additions of bendR.
#'
#' @references
#' \insertAllCited{}
#'
#' @family bend methods
#'
#' @examples
#' # Two standard errors are 0 because they are rounded to two decimals
#' se <- pmax(RG_SE, 0.005)
#' fit <- bend(RG, method = method_weighted_nearest(se = se))
#' fit
#'
#' # The change of each element in standard errors
#' summary(fit, se = se)
#'
#' # A covariance matrix, with approximate standard errors from the numbers of
#' # records. The variances can change
#' se <- sqrt((outer(diag(V), diag(V)) + V^2) / W)
#' fit <- bend(V, method = method_weighted_nearest(se = se))
#' diag(fit$result)
#'
#' # Keep the variances
#' diag(se) <- 0
#' fit <- bend(V, method = method_weighted_nearest(se = se))
#' diag(fit$result)
#'
#' # Correlations with separate variances: make a covariance matrix. The
#' # standard errors here are examples, 10% of each variance
#' variances <- seq(10, 140, by = 10)
#' sd <- sqrt(variances)
#' se <- pmax(RG_SE, 0.005) * outer(sd, sd)
#' diag(se) <- 0.1 * variances
#' fit <- bend(
#'   cor2cov(RG, variances),
#'   method = method_weighted_nearest(se = se)
#' )
#' diag(fit$result)
#' cov2cor(fit$result)[1:3, 1:3]
#'
#' # Keep one correlation as it is
#' se <- pmax(RG_SE, 0.005)
#' se[1, 2] <- se[2, 1] <- 0
#' fit <- bend(RG, method = method_weighted_nearest(se = se))
#' fit$result[1, 2] - RG[1, 2]
#'
#' @export
method_weighted_nearest <- function(se, eps = 1e-4, conv_tol = 1e-8) {
  rlang::check_required(se)
  check_symmetric_matrix(se, allow_na = TRUE)
  check_numeric(se, allow_na = TRUE)
  if (any(se < 0, na.rm = TRUE)) {
    cli::cli_abort("{.arg se} can't contain negative values.")
  }
  check_fraction(eps)
  check_fraction(conv_tol, allow_one = TRUE)

  method <- new_bend_method(
    init = function(mat, type, missing) {
      weighted_nearest_init(mat, type, missing, se, eps)
    },
    step = function(mat, state) {
      weighted_nearest_step(mat, state, eps, conv_tol)
    },
    weights = "none",
    # the standard errors keep elements fixed, as a weight method would
    fixed = \(state) state$fixed
  )
  method
}

# The state of the algorithm, on the correlation scale. `w` are the weights
# 1 / se^2, Inf for a fixed element and 0 for one without an estimate. `z` is
# the matrix with the floor, `u` the sum of the differences with it so far, and
# `rho` how strongly the two are pulled together.
weighted_nearest_init <- function(mat, type, missing, se, eps) {
  se <- unname(match_names(se, mat, "{.arg se}"))
  check_positive_variances(mat)
  variances <- diag(mat)
  # the unit diagonal of a correlation matrix is fixed
  if (identical(type, "R")) {
    diag(se) <- 0
  }
  se[missing] <- Inf
  n_na <- sum(is.na(se) & upper.tri(se, diag = TRUE))
  if (n_na > 0L) {
    abort_input(
      c(
        "{.arg se} can't contain NA values, except at the missing elements of {.arg mat}.",
        "x" = "It is NA at {n_na} element{?s} that {?isn't/aren't} missing in {.arg mat}."
      )
    )
  }

  sd <- sqrt(variances)
  scale <- outer(sd, sd)
  a <- unname(mat) / scale
  w <- (scale / se)^2
  # the algorithm sums over the whole matrix, so it has each covariance twice
  diag(w) <- 2 * diag(w)
  estimated <- w > 0 & is.finite(w)
  if (any(estimated)) {
    w <- w / exp(mean(log(w[estimated])))
  }

  z <- floor_eigenvalues(a, eps)
  list(
    a = a,
    w = w,
    fixed = is.infinite(w),
    scale = scale,
    z = z,
    u = a - z,
    rho = 1,
    iteration = 0L
  )
}

floor_eigenvalues <- function(x, eps) {
  eig <- eigen(x, symmetric = TRUE)
  reconstruct(eig, pmax(eig$values, eps))
}

# One iteration of the algorithm, with the over-relaxation (section 3.4.3) and
# the varying penalty (section 3.4.1) of Boyd et al. (2011). The penalty stops
# varying at some point, because only then is convergence certain.
weighted_nearest_step <- function(mat, state, eps, conv_tol) {
  relax <- 1.6
  z <- state$z
  u <- state$u
  rho <- state$rho

  x <- (state$w * state$a + rho * (z - u)) / (state$w + rho)
  x[state$fixed] <- state$a[state$fixed]

  relaxed <- relax * x + (1 - relax) * z
  state$z <- floor_eigenvalues(relaxed + u, eps)
  state$u <- u + relaxed - state$z
  state$iteration <- state$iteration + 1L

  apart <- x - state$z
  moved <- rho * (state$z - z)
  done <- max(abs(apart)) <= conv_tol && max(abs(moved)) <= conv_tol

  if (state$iteration %% 25L == 0L && state$iteration < 2000L) {
    ratio <- sqrt(sum(apart^2)) / sqrt(sum(moved^2))
    change <- if (ratio > 5) {
      2
    } else if (ratio < 1 / 5) {
      1 / 2
    } else {
      1
    }
    state$rho <- rho * change
    state$u <- state$u / change
  }

  list(target = x * state$scale, state = state, done = done)
}
