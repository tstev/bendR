#' Messages, warnings and errors of bendR
#'
#' bendR gives its messages and warnings a class of their own, so that your code
#' can silence one of them or respond to it. You don't need this page to read
#' the messages.
#'
#' @section Messages:
#'
#' * `bendR_message_type`: a correlation matrix was detected, because `type`
#'   wasn't given.
#' * `bendR_message_filled`: missing elements were filled.
#' * `bendR_message_fixed`: elements won't move, because their multiplier or
#'   standard error is 0.
#' * `bendR_message_nothing_to_mix`: `fill_mix = TRUE` of [bend_sensitivity()]
#'   has no effect.
#' * `bendR_message_digits`: [write_matrix()] chose the number of digits.
#'
#' @section Warnings:
#'
#' * `bendR_warning_not_converged`: [bend()] stopped before the result had
#'   converged. It also has the class `bendR_warning_max_iter` when it ran out
#'   of iterations, or `bendR_warning_stalled` when a step no longer changed the
#'   matrix.
#' * `bendR_warning_out_of_range`: a correlation matrix has estimates outside
#'   \[-1, 1\].
#' * `bendR_warning_not_pd_as_written`: the matrix that [write_matrix()] wrote
#'   isn't positive-definite after rounding.
#'
#' [bend_sensitivity()] doesn't warn about each bend that hasn't converged. The
#' column `converged` of `bends` in its result has that.
#'
#' @section Errors:
#'
#' Errors don't have a documented class, and their text can change. An error
#' inside a bend, weight or fill method of your own is the `parent` of the error
#' that [bend()] gives.
#'
#' @examples
#' # Silence one message, and keep the others
#' fit <- suppressMessages(
#'   bend(RG, method_jorjani()),
#'   classes = "bendR_message_type"
#' )
#'
#' # Respond to a bend that hasn't converged
#' fit <- withCallingHandlers(
#'   bend(
#'     V,
#'     method = method_jorjani(),
#'     weights = weights_hadamard(n = W),
#'     control = bend_control(max_iter = 5),
#'     type = "V"
#'   ),
#'   bendR_warning_not_converged = function(cnd) {
#'     message("Not converged, so this matrix is skipped.")
#'     invokeRestart("muffleWarning")
#'   }
#' )
#' fit$converged
#'
#' @family extending bendR
#'
#' @name bendR-conditions
NULL
