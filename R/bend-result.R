#' The result of `bend()`
#'
#' [bend()] returns an object of class `bend`, a list with the bent matrix, the
#' input and how the bend went. `as.matrix()` gives the bent matrix, and
#' [summary()][summary.bend()], [plot()][autoplot.bend()] and
#' [tidy()][tidy.bend()] show what changed.
#'
#' @section Matrices:
#'
#' * `result`: the bent matrix, rounded with `bend_control(digits = )`.
#' * `input`: the matrix as you gave it.
#' * `filled`: the input with its missing elements filled, where bending
#'   started. `NULL` without missing elements.
#' * `missing`: a logical matrix that is `TRUE` at the missing elements of the
#'   input. `NULL` when there are none.
#' * `fixed`: a logical matrix that is `TRUE` at the off-diagonal elements that
#'   bending kept, because their multiplier or standard error is 0. `NULL` when
#'   there are none, or when the weight method has its own `update()`.
#'
#' @section Outcome:
#'
#' * `converged`: whether the bend finished. The result is then
#'   positive-definite, meets `bend_control(max_condition = )`, and a method
#'   that runs to convergence, such as [method_higham()], has converged.
#' * `positive_definite`: whether all eigenvalues of `result` are above
#'   `bend_control(tol = )`, the rule of [is_pd()].
#' * `iterations`: the number of iterations.
#' * `eigenvalues`: a list with the eigenvalues `before` and `after` bending.
#'   Those before are of the input, or of the filled matrix, before any capping
#'   and rounding.
#' * `trace`: a data frame with one row per iteration; see "Iteration trace".
#'   `NULL` with `bend_control(trace = FALSE)`.
#'
#' @section Settings:
#'
#' * `type`: `"V"` or `"R"`, as given or detected.
#' * `method`, `weights`, `fill`: the calls that created the methods, such as
#'   `method_jorjani()`.
#' * `control`: the settings from [bend_control()]. `rounding` is the one that
#'   was used, also when you left the choice to `bend()`.
#'
#' @section Iteration trace:
#'
#' Row 0 is the matrix before the first iteration. The columns are:
#'
#' * `iteration`: the iteration number.
#' * `min_eigenvalue`: the smallest eigenvalue, which is negative until the
#'   matrix is positive-definite.
#' * `condition`: the largest eigenvalue divided by the smallest, `NA` until the
#'   matrix is positive-definite. See `vignette("condition-number")`.
#' * `max_change`: the largest absolute change of an element in this iteration.
#' * `distance`: the change from the input so far, as the Frobenius norm of the
#'   difference.
#' * `relative_distance`: `distance` as a fraction of the Frobenius norm of the
#'   input. A value of 0.02 means that the matrix changed by 2%.
#' * `weighted_distance`: `distance` with more weight on the reliable elements;
#'   see "Weighted distance".
#'
#' Filled elements are left out of the three distances. With
#' `bend_control(digits = )` all columns but `max_change` describe the rounded
#' matrix.
#'
#' @section Weighted distance:
#'
#' The weighted distance is \eqn{\sqrt{\sum (m_{ij} - a_{ij})^2 /
#' w_{ij}}}{sqrt(sum((m - a)^2 / w))}, where \eqn{m} is the current matrix,
#' \eqn{a} the input and \eqn{w} the multipliers of the weight method. The
#' multipliers are proportional to the sampling variances of the elements (see
#' [weights_hadamard()]), so a change in a reliable element counts more. Fixed
#' elements, with a multiplier of 0, are left out.
#'
#' Compare it only between bends with the same weights, because the multipliers
#' are known up to a constant. Without weights it equals `distance`, and with a
#' custom `update()` it is `NA`.
#'
#' @seealso [bend()], and [bend_control()] for the settings.
#'
#' @examples
#' fit <- bend(
#'   V,
#'   method_jorjani(),
#'   weights = weights_hadamard(n = W),
#'   type = "V"
#' )
#' as.matrix(fit)
#' fit$eigenvalues
#' tail(fit$trace, 3)
#'
#' @name bend-result
NULL

#' @export
as.matrix.bend <- function(x, ...) {
  x$result
}

# The stopping rule of bend(), kept in one place. Bending stops when the
# result is done, when a step stalls, or after `control$max_iter` iterations.
# A bend method can ask for more with `done` in the result of its `step()`,
# for example to run to convergence. It can only add a condition, because a
# result that isn't positive-definite is never done.
