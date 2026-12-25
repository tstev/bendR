#' @section Glossary:
#'
#' * **Positive-definite**: a symmetric matrix whose eigenvalues are all
#'   positive, or, in bendR, all above a small tolerance; see [is_pd()].
#' * **Bending**: changing a matrix that isn't positive-definite as little as
#'   possible to make it positive-definite; see [bend()].
#' * **Type**: `"V"` for a (co)variance matrix or `"R"` for a correlation
#'   matrix, which keeps its unit diagonal.
#' * **Iteration**: one round of bending, in which the bend method proposes a
#'   target and the weight method moves the matrix towards it. A correlation
#'   matrix is then rescaled to a unit diagonal. [bend()] repeats it until the
#'   matrix has converged.
#' * **Bend method**: how a target is proposed, such as [method_jorjani()].
#' * **Target**: the positive-definite matrix that a bend method proposes in
#'   an iteration.
#' * **Weight method**: how far each element moves towards the target, such as
#'   [weights_hadamard()].
#' * **Multiplier**: the fraction of the way an element moves towards the
#'   target in an iteration, from 0 (keep it) to 1 (move it fully).
#' * **Converged**: positive-definite and, with
#'   `bend_control(max_condition = )`, a condition number of at most that
#'   limit.
#' * **Condition number**: the largest eigenvalue divided by the smallest; see
#'   `vignette("condition-number")`.
#' * **State**: what a method computes once, or carries from one iteration to
#'   the next; only needed to write your own methods, see [bendR-extending].
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom Rdpack reprompt
#' @importFrom rlang %||%
#' @importFrom rlang .data
#' @importFrom rlang .env
#' @importFrom rlang abort
#' @importFrom rlang caller_arg
#' @importFrom rlang caller_env
#' @importFrom rlang env_get_list
#' @importFrom rlang ffi_standalone_check_number_1.0.7
#' @importFrom rlang is_call
#' @importFrom rlang is_character
#' @importFrom rlang is_closure
#' @importFrom rlang is_environment
#' @importFrom rlang is_formula
#' @importFrom rlang is_function
#' @importFrom rlang is_list
#' @importFrom rlang is_logical
#' @importFrom rlang is_missing
#' @importFrom rlang is_na
#' @importFrom rlang is_null
#' @importFrom rlang is_string
#' @importFrom rlang is_symbol
#' @importFrom rlang is_vector
#' @importFrom rlang stop_input_type
## usethis namespace: end
NULL
