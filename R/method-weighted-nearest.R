#' Nearest matrix weighted by standard errors
#'
#' Finds the positive-definite matrix that is closest to the estimates, with
#' every change measured in standard errors. An element with a small standard
#' error changes less than one with a large standard error. The idea comes from
#' \insertCite{henshall2002;textual}{bendR}; see "Origin".
#'
#' Like [method_higham()], it doesn't stop at the first positive-definite
#' matrix but runs until the matrix no longer changes, because only then is it
#' the closest one. If all correlations have the same standard error, the two
#' give the same correlation matrix. The standard errors belong to the method, so
#' use it with the default `weights = weights_none()`.
#'
#' @param se The standard error of each element, on the scale of the matrix
#'   being bent: of the correlations for a correlation matrix, and of the
#'   covariances for a covariance matrix. A symmetric non-negative matrix of the
#'   same size. If both have row and column names they are matched by name,
#'   otherwise by position. For a covariance matrix the diagonal has the standard
#'   errors of the variances, or 0 to keep them. For a correlation matrix it
#'   isn't used. See "Fixed and missing elements" for 0 and `NA`.
#' @param eps The floor for the eigenvalues of the result on the
#'   correlation scale, a number between 0 and 1. It must be above
#'   `bend_control(tol = )`, or the result isn't positive-definite by the rule
#'   of [bend()].
#' @param conv_tol The convergence tolerance, on the correlation scale. A
#'   positive number of at most 1.
#'
#' @inherit new_bend_method return
#' @section Algorithm:
#'
#' With \eqn{a} the estimates and \eqn{s} their standard errors, the result is
#' the matrix \eqn{x} with the smallest
#'
#' \deqn{\sum_{i \ge j} (x_{ij} - a_{ij})^2 / s_{ij}^2}{sum((x - a)^2 / s^2)}
#'
#' of all matrices with eigenvalues of at least `eps`, and with a unit diagonal
#' for a correlation matrix. Each estimate counts once. If every element has a
#' standard error, there is only one such matrix.
#'
#' The method finds it with the alternating direction method of multipliers
#' \insertCite{boyd2011}{bendR}. One iteration of [bend()] is one iteration of
#' that algorithm. It floors the eigenvalues at `eps`, and then moves each
#' element to a weighted mean of its estimate and its value in the floored
#' matrix. It also keeps track of the difference between the two, so that they
#' become equal. A matrix on the way can already be positive-definite, but it
#' isn't the closest one yet.
#'
#' Rounding with `bend_control(digits = )` or capping with
#' `bend_control(max_correlation = )` changes the matrix after the method has
#' calculated it, so the result is then no longer exactly the closest matrix.
#' The method doesn't know the cap, so a capped matrix may not become
#' positive-definite.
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
#' * FLBEND always measures the distance on the covariances and variances, also
#'   when the input has correlations. `method_weighted_nearest()` measures it on
#'   the scale of the matrix it is given.
#' * FLBEND searches at random, so its result depends on the seeds of the random
#'   numbers and is near the smallest distance. `method_weighted_nearest()`
#'   always gives the same result, at the smallest distance.
#' * The floor `eps` is an addition of bendR, and so is the treatment of fixed
#'   and missing elements.
#'
#' @section Covariance matrices:
#'
#' The variances are estimates as well, so they can change, as far as their
#' standard errors allow. To keep them, set the diagonal of `se` to 0. The method
#' then bends the correlations, with the standard error of a covariance divided
#' by the standard deviations of the two traits.
#'
#' If the variances can change, a correlation can also change because its
#' variances do. This is strongest for a precise covariance between traits with
#' imprecise variances.
#'
#' The floor `eps` applies to the matrix after dividing it by the standard
#' deviations of the estimates. Measuring a trait in other units therefore
#' doesn't change how the matrix is bent. The variances must be positive.
#'
#' If you have correlations and variances separately, combine them with
#' [cor2cov()], and multiply the standard errors of the correlations by the
#' standard deviations of the two traits, as in the examples. To keep the
#' variances, you can also bend the correlation matrix and convert the result
#' with [cor2cov()].
#'
#' @section Fixed and missing elements:
#'
#' * An element with a standard error of 0 keeps its value. [bend()] gives a
#'   message when that is a covariance or correlation, and `print()` and
#'   [summary()][summary.bend()] of the result say how many stayed fixed. If the
#'   elements with a standard error of 0 contradict each other, no
#'   positive-definite matrix has them all, and [bend()] warns that it hasn't
#'   converged.
#' * A missing element that was filled with `bend(fill = )` has no estimate, so
#'   it doesn't count in the distance and can take any value. Its standard error
#'   isn't used and can be `NA`. The filled value is only where the search
#'   starts.
#'
#' ```{r child = "man/rmd/se-zero.Rmd"}
#' ```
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
  check_positive_scalar(eps)
  if (eps >= 1) {
    cli::cli_abort("{.arg eps} must be less than 1, not {eps}.")
  }
  check_positive_scalar(conv_tol)
  if (conv_tol > 1) {
    cli::cli_abort("{.arg conv_tol} must be at most 1, not {conv_tol}.")
  }

  method <- new_bend_method(
    init = function(mat, type, missing) {
      weighted_nearest_init(mat, type, missing, se, eps)
    },
    step = function(mat, state) {
      weighted_nearest_step(mat, state, eps, conv_tol)
    },
    weights = "none"
  )
  # tells `bend()` which elements the standard errors keep fixed
  method$fixed <- \(state) state$fixed
  method
}

# The state of the algorithm, on the correlation scale. `w` are the weights
# 1 / se^2, Inf for a fixed element and 0 for one without an estimate. `z` is
# the matrix with the floor, `u` the sum of the differences with it so far, and
# `rho` how strongly the two are pulled together.
weighted_nearest_init <- function(mat, type, missing, se, eps) {
  if (!identical(dim(mat), dim(se))) {
    cli::cli_abort(
      c(
        "{.arg mat} must have the same dimensions as {.arg se}.",
        "i" = "{.arg se} is a {nrow(se)}x{ncol(se)} matrix.",
        "x" = "{.arg mat} is a {nrow(mat)}x{ncol(mat)} matrix."
      )
    )
  }
  se <- match_names(se, mat, rlang::current_env(), what = "{.arg se}")
  se <- unname(se)

  variances <- diag(mat)
  if (!all(variances > 0)) {
    cli::cli_abort(
      c(
        "This method needs positive variances.",
        "x" = "The diagonal of {.arg mat} isn't positive."
      )
    )
  }
  # the unit diagonal of a correlation matrix is fixed
  if (identical(type, "R")) {
    diag(se) <- 0
  }
  se[missing] <- Inf
  n_na <- sum(is.na(se) & upper.tri(se, diag = TRUE))
  if (n_na > 0L) {
    cli::cli_abort(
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
