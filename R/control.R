#' Iteration settings for `bend()`
#'
#' Settings for [bend()]: how many iterations to run, how strict the result
#' must be (the tolerance for positive-definiteness and, optionally, a limit on
#' the condition number), an optional cap on correlations, and whether to keep
#' the iteration trace.
#'
#' @section Choosing max_condition:
#'
#' A matrix can be positive-definite and still be nearly singular, which makes
#' it unstable to invert, e.g. for the mixed model equations. The condition
#' number \eqn{\kappa}, the largest eigenvalue divided by the smallest,
#' measures this; `vignette("condition-number")` explains why it matters. A
#' value of `max_condition = 1000` is a common rule of thumb for covariance
#' matrices used in mixed model equations. [bend()] then keeps bending until
#' the matrix is both positive-definite and has a condition number of at most
#' `max_condition`.
#'
#' Whether that is reachable depends on the bend method, because the method
#' decides how well-conditioned the target of each step is. Weighted bending
#' stops before it reaches the target, so the result has a larger condition
#' number than the target. Choose the method's settings so that the condition
#' number of its target is about half of `max_condition`. This is a rule of
#' thumb and not a guarantee: if [bend()] reports `converged = FALSE`, tighten
#' the setting. A method can only be steered this way if it has a setting that
#' bounds its target's condition number, usually a floor under the
#' eigenvalues. How to set it depends on the method:
#'
#' * [method_jorjani()] floors the eigenvalues at `eps`, in the units of the
#'   matrix, so the condition number of its target is about
#'   \eqn{\lambda_1 / \varepsilon}{lambda_1 / eps}, where
#'   \eqn{\lambda_1}{lambda_1} is the largest eigenvalue of the matrix. For a
#'   (co)variance matrix choose `eps` around
#'   \eqn{2 \lambda_1 / \kappa}{2 * lambda_1 / kappa}, where
#'   \eqn{\kappa}{kappa} is the `max_condition` you want. For a correlation
#'   matrix choose `eps` around \eqn{\lambda_1 / \kappa}{lambda_1 / kappa},
#'   because the method floors the eigenvalues at `2 * eps` for correlation
#'   matrices, which gives the same target. See the example.
#' * [method_scaled_clip()] floors the eigenvalues at `eps` times the largest
#'   eigenvalue of the input, so the condition number of its target is about
#'   `1 / eps` for any matrix, whatever its units. Choose `eps` around
#'   \eqn{2 / \kappa}{2 / kappa}; you don't need the largest eigenvalue.
#' * [method_schaeffer()] has no such setting. It only changes negative
#'   eigenvalues, so it can't lower the condition number of a matrix that is
#'   already positive-definite. [bend()] reports `converged = FALSE` if the
#'   condition number is still too large; use a method with a floor, or a
#'   larger `max_condition`.
#' * For a method of your own, apply the same rule to the setting that bounds
#'   its target's condition number. Without one, it behaves like
#'   [method_schaeffer()].
#'
#' The condition number depends on the units of the traits, which
#' `vignette("covariance-or-correlation")` shows.
#'
#' @section Maximum absolute correlation:
#'
#' Correlations close to -1 or 1 make the matrix nearly singular
#' (ill-conditioned), which mixed model software struggles to solve. Genetic
#' correlations can be 1 or -1 for biologically very similar or identical
#' traits, so a cap trades some fidelity for a better-conditioned matrix; it
#' doesn't say that larger correlations are implausible. With
#' `max_correlation`, [bend()] caps every off-diagonal correlation at that
#' absolute value, keeping its sign: with `max_correlation = 0.8`, 0.9
#' becomes 0.8 and -0.9 becomes -0.8.
#'
#' For a (co)variance matrix the limit applies to the implied correlation:
#' a covariance \eqn{c_{ij}} is capped at
#' \eqn{\pm} `max_correlation` \eqn{\sqrt{c_{ii} c_{jj}}}. This needs positive
#' variances, because the implied correlation
#' \eqn{c_{ij} / \sqrt{c_{ii} c_{jj}}}{c_ij / sqrt(c_ii * c_jj)} isn't defined
#' otherwise, so [bend()] stops with an error if the input has a variance that
#' isn't positive. Capping never changes the variances. For a correlation
#' matrix the off-diagonal elements are capped directly.
#'
#' The input is capped before the first iteration and the matrix again after
#' every iteration, so the result always satisfies the limit, also when the
#' input needs no bending. Positive-definiteness and the condition number are
#' checked on the capped matrix. Capping can undo part of each bending step;
#' if it undoes all of it, [bend()] stops and reports `converged = FALSE`.
#'
#' Elements that the weight method keeps fixed, with a multiplier of 0, are
#' never capped; see "Fixed elements and capping" in [bendR-extending].
#'
#' @section Rounding the result:
#'
#' A bent matrix is used with a limited number of digits: it is printed in a
#' report, or written to the parameter file of other software. Rounding can
#' undo the bend. The smallest eigenvalue of a bent matrix is small, about
#' `eps` with [method_jorjani()], and rounding the elements can make it
#' negative again.
#'
#' With `digits`, [bend()] makes rounding part of the bending. After every
#' iteration it rounds a copy of the matrix, and checks positive-definiteness
#' and `max_condition` on that copy. The result is the rounded copy, so it is
#' positive-definite exactly as it is written with those digits. The
#' iterations themselves continue at full precision, so that the small steps
#' of weighted bending add up. Weighted bending then takes a few more
#' iterations than without `digits`.
#'
#' `rounding` says what `digits` counts:
#'
#' * `"decimals"`: decimals, as in [round()]. Every element gets the same
#'   absolute precision. This suits a correlation matrix, whose elements are
#'   all on one scale.
#' * `"significant"`: significant digits, as in [signif()]. Every element gets
#'   the same relative precision, whatever the units of the traits. This suits
#'   a (co)variance matrix: with traits in different units, a number of
#'   decimals that is right for a large variance wipes out a small one.
#'
#' With `rounding = NULL` (the default), [bend()] rounds a correlation matrix
#' to decimals and a (co)variance matrix to significant digits, so
#' `digits = 4` means something else for each. The result says which was
#' used, in `control$rounding`.
#'
#' Rounding never helps convergence. It adds a condition, so `digits` and the
#' bend method must fit together: the floor that the method puts under the
#' eigenvalues must be well above what rounding changes. As rules of thumb:
#'
#' * For decimals, a floor of at least `10^-digits`. [method_jorjani()] with
#'   its default `eps = 1e-4` needs `digits = 4` or more, and `digits = 2`
#'   needs `eps = 0.01` or more.
#' * For significant digits, a floor of at least `10^-digits` times the
#'   largest eigenvalue, which is what [method_scaled_clip()] with
#'   `eps = 10^-digits` gives. The floor of [method_jorjani()] is absolute and
#'   rarely fits: for `V`, with variances of about 100, its default `eps`
#'   needs 7 significant digits.
#'
#' If the matrix is positive-definite at full precision but not when rounded,
#' [bend()] reports `converged = FALSE` and says which floor to use.
#'
#' All elements are rounded, also those that the weight method keeps fixed and
#' correlations capped with `max_correlation`, which can then end slightly
#' above the limit.
#'
#' Write the matrix with the same digits. A matrix that is derived from the
#' result, such as a (co)variance matrix made with [cor2cov()] from a bent
#' correlation matrix, is another matrix: check it with [is_pd()] after
#' rounding it.
#'
#' @param max_iter Maximum number of iterations, a whole number of at least 1.
#'   Weighted bending can need thousands of iterations, e.g. with standard
#'   errors from published estimates (see [matrices_ren]), so the default is
#'   high. An iteration of a small matrix takes well under a millisecond.
#' @param tol Tolerance for positive-definiteness, as in [is_pd()]: the
#'   result is positive-definite when all its eigenvalues are above `tol`.
#' @param max_condition `NULL` (the default) for no limit, or a number
#'   greater than 1: the maximum condition number (largest / smallest
#'   eigenvalue) of the result. `Inf` also means no limit. See "Choosing
#'   max_condition".
#' @param max_correlation `NULL` (the default) for no limit, or a number
#'   between 0 and 1: the maximum absolute correlation between two variables.
#'   See "Maximum absolute correlation".
#' @param digits `NULL` (the default) for no rounding, or a whole number of at
#'   least 0: the number of digits of the result, which is then
#'   positive-definite as rounded. See "Rounding the result".
#' @param rounding What `digits` counts: `"decimals"` or `"significant"`
#'   digits. With `NULL` (the default), decimals for a correlation matrix and
#'   significant digits for a (co)variance matrix. Significant digits need
#'   `digits` of at least 1 and at most 22. `rounding` is only used together
#'   with `digits`.
#' @param trace If `TRUE` (the default), keep the iteration trace in the
#'   result's `trace` element. `FALSE` saves time when it isn't needed.
#'
#' @return An object of class `bendR_control`.
#'
#' @family bending functions
#'
#' @examples
#' # Stop after at most 1000 iterations, without the iteration trace
#' bend(
#'   V,
#'   weights = weights_hadamard(n = W),
#'   control = bend_control(max_iter = 1000, trace = FALSE)
#' )
#'
#' # Keep bending until the condition number is at most 1000; the largest
#' # eigenvalue of V is about 400, so eps = 2 * 400 / 1000
#' fit <- bend(
#'   V,
#'   method = method_jorjani(eps = 0.8),
#'   weights = weights_hadamard(n = W),
#'   control = bend_control(max_condition = 1000)
#' )
#' fit
#'
#' # Cap correlations at 0.8 in absolute value
#' fit <- bend(RG, control = bend_control(max_correlation = 0.8))
#' max(abs(fit$result[upper.tri(fit$result)]))
#'
#' # A correlation matrix that is positive-definite as written with 2
#' # decimals. The floor of the bend method must fit the rounding: eps of at
#' # least 10^-2
#' fit <- bend(
#'   RG,
#'   method = method_jorjani(eps = 0.01),
#'   control = bend_control(digits = 2)
#' )
#' is_pd(round(as.matrix(fit), 2))
#'
#' # A (co)variance matrix is rounded to significant digits, which fit a
#' # floor relative to the largest eigenvalue
#' fit <- bend(
#'   V,
#'   method = method_scaled_clip(eps = 1e-4),
#'   control = bend_control(digits = 4)
#' )
#' fit
#'
#' @export
bend_control <- function(
  max_iter = 10000L,
  tol = sqrt(.Machine$double.eps),
  max_condition = NULL,
  max_correlation = NULL,
  digits = NULL,
  rounding = NULL,
  trace = TRUE
) {
  # one below the largest integer, so that counting one past it can't
  # overflow
  rlang::check_number_whole(max_iter, min = 1, max = .Machine$integer.max - 1)
  check_positive_scalar(tol)
  max_condition <- check_condition_limit(max_condition)
  check_correlation_limit(max_correlation)
  # a single string first: `arg_match()` takes the first of several values
  rlang::check_string(rounding, allow_null = TRUE)
  if (!is.null(rounding)) {
    rounding <- rlang::arg_match(rounding, c("decimals", "significant"))
  }
  if (!is.null(rounding) && is.null(digits)) {
    cli::cli_abort(
      c(
        "{.arg rounding} says what {.arg digits} counts, so it needs {.arg digits}.",
        "i" = "Give both, e.g. {.code bend_control(digits = 4, rounding = \"{rounding}\")}."
      )
    )
  }
  digits <- check_digits(digits, rounding)
  rlang::check_bool(trace)

  structure(
    list(
      max_iter = as.integer(max_iter),
      tol = tol,
      max_condition = max_condition,
      max_correlation = max_correlation,
      digits = digits,
      rounding = rounding,
      trace = trace
    ),
    class = "bendR_control"
  )
}

# `digits` of `bend_control()` and `write_matrix()` as an integer: `NULL`, or
# a whole number of decimals or, with `rounding = "significant"`, of
# significant digits. Without `rounding` it may still count decimals, so only
# their limit applies; `bend()` checks again once it has chosen the rounding
# for the matrix type.
#
# A double has no decimals beyond the 324th: the smallest is about 5e-324.
# `signif()` treats 0 digits as 1, so 0 can only mean decimals. A double holds
# at most 22 significant digits, and `format()` won't write more.
check_digits <- function(
  digits,
  rounding = NULL,
  arg = rlang::caller_arg(digits),
  call = rlang::caller_env()
) {
  rlang::check_number_whole(
    digits,
    min = 0,
    allow_null = TRUE,
    arg = arg,
    call = call
  )
  if (is.null(digits)) {
    return(NULL)
  }
  if (!identical(rounding, "significant")) {
    if (digits > 324) {
      cli::cli_abort(
        c(
          "{.arg {arg}} must be at most 324 decimals, not {digits}.",
          "i" = "A double has no decimals beyond the 324th."
        ),
        call = call
      )
    }
    return(as.integer(digits))
  }
  if (digits == 0) {
    cli::cli_abort(
      c(
        "{.arg {arg}} must be at least 1 to round to significant digits, not 0.",
        "i" = "Use {.code rounding = \"decimals\"} to round to 0 decimals."
      ),
      call = call
    )
  }
  if (digits > 22) {
    cli::cli_abort(
      c(
        "{.arg {arg}} must be at most 22 to round to significant digits, not {digits}.",
        "i" = "A double holds about 16 significant digits, and {.fn write_matrix} writes at most 22."
      ),
      call = call
    )
  }
  as.integer(digits)
}
