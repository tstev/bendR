#' Iteration settings for `bend()`
#'
#' Sets how many iterations [bend()] runs, the tolerance for
#' positive-definiteness, and three optional limits: on the condition number,
#' on the size of correlations and on the digits of the result. It also sets
#' whether to keep the iteration trace.
#'
#' @section Choosing max_condition:
#'
#' With `max_condition`, [bend()] keeps bending until the matrix is
#' positive-definite and has a condition number of at most `max_condition`.
#' `vignette("condition-number")` explains what a suitable limit depends on.
#'
#' [bend()] can only reach the limit if the bend method proposes a
#' well-conditioned target. Weighted bending stops before it reaches the
#' target, so set the method's floor for a target with a condition number of
#' about half of `max_condition`, and raise it if [bend()] reports
#' `converged = FALSE`.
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
#' The condition number of a covariance matrix depends on the units of the
#' traits; see `vignette("covariance-or-correlation")`.
#'
#' @section Maximum absolute correlation:
#'
#' With `max_correlation`, [bend()] caps every off-diagonal correlation at
#' that absolute value and keeps its sign. With `max_correlation = 0.8`, 0.9
#' becomes 0.8 and -0.9 becomes -0.8. Genetic correlations can be 1 or -1 for
#' very similar traits, so a cap trades some fidelity for a better-conditioned
#' matrix. It doesn't say that larger correlations are implausible.
#'
#' For a (co)variance matrix the limit applies to the implied correlation, so
#' a covariance \eqn{c_{ij}} is capped at \eqn{\pm} `max_correlation`
#' \eqn{\sqrt{c_{ii} c_{jj}}}. This needs positive variances, so [bend()] stops
#' with an error if a variance of the input isn't positive. Capping never
#' changes the variances.
#'
#' [bend()] caps the input before the first iteration and the matrix after
#' every iteration, so the result always meets the limit, also when the input
#' needs no bending, and checks positive-definiteness on the capped matrix.
#' If capping undoes all of a bending step, [bend()] stops and reports
#' `converged = FALSE`. Elements that the weights or
#' [method_weighted_nearest()] keep fixed are never capped.
#'
#' @section Rounding the result:
#'
#' A bent matrix is often used with a limited number of digits, for example in
#' the parameter file of other software. Its smallest eigenvalue is small, so
#' rounding can make it negative again.
#'
#' With `digits`, [bend()] rounds a copy of the matrix after every iteration
#' and checks positive-definiteness and `max_condition` on that copy. The
#' result is the rounded copy, so it is positive-definite exactly as written
#' with those digits. The iterations continue at full precision, so that the
#' small steps of weighted bending add up, which takes a few more iterations.
#'
#' `rounding` says what `digits` counts:
#'
#' * `"decimals"`, as in [round()], gives every element the same absolute
#'   precision. This suits a correlation matrix.
#' * `"significant"`, as in [signif()], gives every element the same relative
#'   precision, whatever the units of the traits. This suits a (co)variance
#'   matrix, where a number of decimals that is right for a large variance
#'   wipes out a small one.
#'
#' With `rounding = NULL` (the default), [bend()] rounds a correlation matrix
#' to decimals and a (co)variance matrix to significant digits. The result
#' says which it used, in `control$rounding`.
#'
#' Rounding never helps convergence, so the floor that the bend method puts
#' under the eigenvalues must be well above what rounding changes. As rules of
#' thumb:
#'
#' * For decimals, use a floor of at least `10^-digits`. [method_jorjani()]
#'   with its default `eps = 1e-4` needs `digits = 4` or more, and
#'   `digits = 2` needs `eps = 0.01` or more.
#' * For significant digits, use a floor of at least `10^-digits` times the
#'   largest eigenvalue, which [method_scaled_clip()] with `eps = 10^-digits`
#'   gives. The absolute floor of [method_jorjani()] rarely fits. For `V`, with
#'   variances of about 100, its default `eps` needs 7 significant digits.
#'
#' If the matrix is positive-definite at full precision but not when rounded,
#' [bend()] reports `converged = FALSE` and says which floor to use. All
#' elements are rounded, including fixed elements and capped correlations,
#' which can then end slightly above `max_correlation`.
#'
#' Write the matrix with the same digits, for example with [write_matrix()].
#' A matrix derived from the result, such as a (co)variance matrix made with
#' [cor2cov()], is another matrix, so check it with [is_pd()] after rounding.
#'
#' @param max_iter The maximum number of iterations, a whole number of at
#'   least 1. Weighted bending can need thousands of iterations, for example
#'   with standard errors from published estimates (see [matrices_ren]), so the
#'   default is high. An iteration of a small matrix takes well under a
#'   millisecond.
#' @param tol The tolerance for positive-definiteness, as in [is_pd()]. The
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
#'   method = method_jorjani(),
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
#' fit <- bend(
#'   RG,
#'   method = method_jorjani(),
#'   control = bend_control(max_correlation = 0.8)
#' )
#' max(abs(fit$result[upper.tri(fit$result)]))
#'
#' # A correlation matrix that is positive-definite as written with 2
#' # decimals. The floor of the bend method must fit the rounding, with eps of
#' # at least 10^-2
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
