#' Iteration settings for `bend()`
#'
#' Sets how many iterations [bend()] runs and when a matrix counts as
#' positive-definite. Three optional limits are on the condition number, the
#' size of the correlations and the number of digits of the result.
#'
#' @section Choosing max_condition:
#'
#' With `max_condition`, [bend()] goes on until the condition number of the
#' matrix, its largest eigenvalue divided by its smallest, is at most that
#' limit. `vignette("condition-number")` explains what a suitable limit depends
#' on. For a covariance matrix it also depends on the units of the traits.
#'
#' The bend method must be able to reach the limit, so choose its floor for the
#' eigenvalues with it. Weighted bending stops before it reaches the target, so
#' aim for a target with half of `max_condition`, and raise the floor if
#' [bend()] hasn't converged.
#'
#' ```{r child = "man/rmd/eps-jorjani.Rmd"}
#' ```
#'
#' ```{r child = "man/rmd/eps-scaled-clip.Rmd"}
#' ```
#'
#' ```{r child = "man/rmd/eps-schaeffer.Rmd"}
#' ```
#'
#' @section Maximum absolute correlation:
#'
#' With `max_correlation = 0.8`, a correlation of 0.9 becomes 0.8 and one of
#' -0.9 becomes -0.8. [bend()] caps the input and the matrix after every
#' iteration, so the result always meets the limit. Genetic correlations can be
#' 1 or -1 for very similar traits, so a cap trades some fidelity for a
#' better-conditioned matrix.
#'
#' In a (co)variance matrix the implied correlations are capped, which needs
#' positive variances and doesn't change them. Elements that the weights or
#' [method_weighted_nearest()] keep fixed aren't capped. [bend()] stops with an
#' error if one of them is above the limit.
#'
#' If capping undoes a bending step, [bend()] can't converge and warns.
#'
#' @section Rounding the result:
#'
#' The smallest eigenvalue of a bent matrix is small, so rounding the matrix,
#' for example for the parameter file of other software, can make it negative
#' again. With `digits`, [bend()] checks the rounded matrix in every iteration
#' and returns it, so the result is positive-definite as written with those
#' digits.
#'
#' `rounding` says what `digits` counts:
#'
#' * `"decimals"`, as in [round()], suits a correlation matrix and is its
#'   default.
#' * `"significant"`, as in [signif()], suits a (co)variance matrix and is its
#'   default. A number of decimals that is right for a large variance can wipe
#'   out a small one.
#'
#' The floor that the bend method puts under the eigenvalues must be well above
#' what rounding changes. As rules of thumb:
#'
#' * For decimals, use a floor of at least `10^-digits`. [method_jorjani()] with
#'   its default `eps = 1e-4` needs `digits = 4` or more, and `digits = 2` needs
#'   `eps = 0.01` or more.
#' * For significant digits, use a floor of at least `10^-digits` times the
#'   largest eigenvalue, which is `method_scaled_clip(eps = 10^-digits)`.
#'
#' If the matrix is positive-definite but its rounded copy isn't, [bend()] warns
#' and says which floor to use. All elements are rounded, so a capped
#' correlation can end slightly above `max_correlation`.
#'
#' Write the matrix with the same digits, for example with [write_matrix()].
#' Check a matrix that you derive from the result, for example with [cor2cov()],
#' again with [is_pd()] after rounding.
#'
#' @param max_iter The maximum number of iterations. The default is high,
#'   because weighted bending can need thousands of them. An iteration of a
#'   small matrix takes well under a millisecond.
#' @param tol The tolerance for positive-definiteness. All eigenvalues must be
#'   above `tol`, as in [is_pd()].
#' @param max_condition The maximum condition number of the result, a number
#'   greater than 1. `NULL`, the default, and `Inf` mean no limit. See "Choosing
#'   max_condition".
#' @param max_correlation The maximum absolute correlation, a number between 0
#'   and 1. `NULL`, the default, means no limit. See "Maximum absolute
#'   correlation".
#' @param digits The number of digits of the result. `NULL`, the default, means
#'   no rounding. See "Rounding the result".
#' @param rounding What `digits` counts, `"decimals"` or `"significant"` digits.
#'   `NULL`, the default, uses decimals for a correlation matrix and significant
#'   digits, at most 22, for a (co)variance matrix.
#' @param trace If `TRUE`, the default, keep the progress of each iteration in
#'   `trace` of the result; see [bend-result].
#'
#' @return An object of class `bendR_control`.
#'
#' @family bending functions
#'
#' @examples
#' # Stop after at most 1000 iterations, without the iteration trace
#' bend(
#'   V,
#'   method = method_jorjani(),
#'   weights = weights_hadamard(n = W),
#'   control = bend_control(max_iter = 1000, trace = FALSE),
#'   type = "V"
#' )
#'
#' # Keep bending until the condition number is at most 1000; the largest
#' # eigenvalue of V is about 400, so eps = 2 * 400 / 1000
#' fit <- bend(
#'   V,
#'   method = method_jorjani(eps = 0.8),
#'   weights = weights_hadamard(n = W),
#'   control = bend_control(max_condition = 1000),
#'   type = "V"
#' )
#' fit
#'
#' # Cap correlations at 0.8 in absolute value
#' fit <- bend(
#'   RG,
#'   method = method_jorjani(),
#'   control = bend_control(max_correlation = 0.8),
#'   type = "R"
#' )
#' max(abs(fit$result[upper.tri(fit$result)]))
#'
#' # A correlation matrix that is positive-definite as written with 2
#' # decimals. The floor of the bend method must fit the rounding, with eps of
#' # at least 10^-2
#' fit <- bend(
#'   RG,
#'   method = method_jorjani(eps = 0.01),
#'   control = bend_control(digits = 2),
#'   type = "R"
#' )
#' is_pd(round(as.matrix(fit), 2))
#'
#' # A (co)variance matrix is rounded to significant digits, which fit a
#' # floor relative to the largest eigenvalue
#' fit <- bend(
#'   V,
#'   method = method_scaled_clip(eps = 1e-4),
#'   control = bend_control(digits = 4),
#'   type = "V"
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
  check_positive_number(tol)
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
