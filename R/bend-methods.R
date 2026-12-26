#' Create a bend method
#'
#' Use `new_bend_method()` to add your own way of making a matrix
#' positive-definite. In each iteration, [bend()] calls `step()` to propose a
#' *target* from the current matrix, usually a positive-definite one, and
#' moves the matrix towards it with the weight method. A correlation matrix is
#' then rescaled to a unit diagonal by [bend()] itself, so one method works for
#' both matrix types. The built-in methods, [method_jorjani()],
#' [method_scaled_clip()], [method_schaeffer()], [method_higham()] and
#' [method_weighted_nearest()], are built the same way.
#'
#' [bendR-extending] has the full contract for `step()` and `init()`, and
#' `vignette("extending-bendR")` writes methods step by step.
#'
#' @param step A function proposing the target. It has the argument `mat`,
#'   the current matrix, and can have `type` and `state`. It returns the
#'   target matrix, or, if it has `state`, `list(target = , state = )` with
#'   the state for the next call. The list can also have `done`, `TRUE` or
#'   `FALSE`. With `FALSE`, [bend()] goes on even when the matrix is
#'   positive-definite, for example to run the method to convergence.
#' @param init `NULL`, or a function computing the state of the first call of
#'   `step()`. It is called once, before the first iteration, and can have
#'   `mat`, the input matrix, `type`, and `missing`, a logical matrix that is
#'   `TRUE` at the elements of `mat` that were missing and have been filled.
#' @param supports Matrix types the method supports: `"V"` (covariance),
#'   `"R"` (correlation) or both. If `NULL` (the default), both. This
#'   declares what the method can bend, unlike the `type` argument of
#'   [bend()], which is the type of one matrix.
#' @param weights The weight methods the method works with, `"any"` (the
#'   default) or `"none"`. With `"none"`, [bend()] stops with an error unless
#'   the weights move every element fully to the target, as
#'   [weights_none()] does. Use it for a method that weights the change
#'   itself, as [method_weighted_nearest()] does, or whose algorithm needs full
#'   steps, as [method_higham()] does.
#' @param fixed `NULL`, or a function returning the off-diagonal elements that
#'   [bend()] keeps fixed, as a logical vector or matrix. It has the argument
#'   `state`, the result of `init()`. A self-weighting method, which carries
#'   the standard errors itself, uses it to say which elements have a standard
#'   error of 0; see [method_weighted_nearest()].
#' @param call The call shown in messages about the method and stored in the
#'   result of [bend()]. The default, the call that created the method, such as
#'   `method_clip(floor = 0.001)`, rarely needs changing.
#'
#' @return An object of class `bendR_method`.
#'
#' @family extending bendR
#'
#' @examples
#' # The smallest possible method, for (co)variance matrices: floor the
#' # eigenvalues. Force the arguments, so that each method keeps its own value
#' method_floor <- function(floor = 1e-6) {
#'   force(floor)
#'   new_bend_method(
#'     step = function(mat) {
#'       eig <- eigen(mat, symmetric = TRUE)
#'       reconstruct(eig, pmax(eig$values, floor))
#'     },
#'     supports = "V"
#'   )
#' }
#'
#' bend(V, method = method_floor(), type = "V")
#'
#' # The same method for correlation matrices too. Without `supports` it
#' # supports both types, and bend() rescales a correlation matrix to a unit
#' # diagonal after each update
#' method_clip <- function(floor = 1e-6) {
#'   force(floor)
#'   new_bend_method(
#'     step = function(mat) {
#'       eig <- eigen(mat, symmetric = TRUE)
#'       reconstruct(eig, pmax(eig$values, floor))
#'     }
#'   )
#' }
#'
#' bend(RG, method = method_clip(), type = "R")
#'
#' # `init()` and a `state` argument let a method remember the input; see
#' # vignette("extending-bendR") for examples
#' # method_higham() has a state that changes in every iteration, and its
#' # `step()` returns `done = FALSE` until the matrix no longer changes
#'
#' @export
new_bend_method <- function(
  step,
  init = NULL,
  supports = NULL,
  weights = "any",
  fixed = NULL,
  call = rlang::caller_call()
) {
  call <- creation_call(call, rlang::current_call())
  check_function_args(step, required = "mat", optional = c("type", "state"))
  check_function_args(
    init,
    optional = c("mat", "type", "missing"),
    allow_null = TRUE
  )
  check_function_args(fixed, required = "state", allow_null = TRUE)
  if (!is.null(supports)) {
    supports <- rlang::arg_match(supports, c("V", "R"), multiple = TRUE)
  }
  if (is.null(supports)) {
    supports <- c("V", "R")
  }
  if (length(supports) == 0L) {
    cli::cli_abort("{.arg supports} must contain {.val V}, {.val R} or both.")
  }
  weights <- rlang::arg_match(weights, c("any", "none"))

  step_args <- plugin_args(step, c("mat", "type", "state"))

  structure(
    list(
      step = step,
      step_args = step_args,
      # a step that takes the state must return it with the target; one with
      # `...` gets it too, but may return the target alone
      stateful = "state" %in% names(formals(args(step))),
      init = init,
      init_args = if (!is.null(init)) {
        plugin_args(init, c("mat", "type", "missing"))
      },
      supports = supports,
      weights = weights,
      fixed = fixed,
      fixed_args = if (!is.null(fixed)) plugin_args(fixed, "state"),
      call = call
    ),
    class = "bendR_method"
  )
}

call_init <- function(method, mat, type, missing) {
  if (is.null(method$init)) {
    return(NULL)
  }

  call_plugin(
    method$init,
    "init",
    method$init_args,
    list(mat = mat, type = type, missing = missing),
    "Can't set up the bend method.",
    method$call
  )
}

# a function that calls `step()` of `method` and checks its result. It is
# built once, before the iterations, as it is called in each of them.
#
# A step without a `state` argument can return the target itself. A step with
# one must return `list(target = , state = )`, optionally with `done`. The
# shape is checked at every call, because a step can return a different shape
# in a later iteration, such as one without `state`, which would be lost.
# The test is cheap; the error is only built when it fails. The result always
# has `done`, which is `TRUE` when the step didn't return it.
step_caller <- function(method) {
  call <- method$call
  step <- plugin_caller(
    method$step,
    "step",
    method$step_args,
    "Can't compute the target of the bend method.",
    call
  )

  function(mat, type, state) {
    out <- step(list(mat = mat, type = type, state = state))

    if (!method$stateful && !is.list(out)) {
      out <- list(target = out, state = NULL, done = TRUE)
    } else if (!is_step_result(out)) {
      check_step_result(out, method$stateful, call)
    } else if (length(out) == 2L) {
      out[["done"]] <- TRUE
    }

    check_returned_matrix(
      out[["target"]],
      mat,
      what = paste(
        "The target returned by",
        plugin_name("step", "bend method")
      ),
      call = call
    )

    out
  }
}

# `list(target = , state = )`, in any order, optionally with `done`, which is
# `TRUE` or `FALSE`
is_step_result <- function(out) {
  if (!is.list(out)) {
    return(FALSE)
  }
  n <- length(out)
  if (n == 2L) {
    return(!anyNA(match(c("target", "state"), names(out))))
  }
  n == 3L &&
    !anyNA(match(c("target", "state", "done"), names(out))) &&
    is_done(out[["done"]])
}

is_done <- function(x) {
  is.logical(x) && length(x) == 1L && !is.na(x)
}

check_step_result <- function(out, stateful, call) {
  if (is_step_result(out)) {
    return(invisible(NULL))
  }

  what <- plugin_name("step", "bend method")
  expected <- c("target", "state")
  nms <- names(out)
  only_done <- FALSE

  problem <- if (!is.list(out)) {
    cli::format_inline("It returned {obj_type_friendly(out)}.")
  } else {
    missing <- setdiff(expected, nms)
    extra <- setdiff(nms, c(expected, "done"))
    bad_done <- "done" %in% nms && !is_done(out[["done"]])
    only_done <- bad_done &&
      !length(missing) &&
      !length(extra) &&
      !anyDuplicated(nms)
    c(
      if (length(missing)) cli::format_inline("It lacks {.code {missing}}."),
      if (length(extra)) cli::format_inline("It also has {.code {extra}}."),
      if (bad_done) {
        cli::format_inline(
          "Its {.code done} must be {.code TRUE} or {.code FALSE}, not {obj_type_friendly(out[['done']])}."
        )
      },
      if (!length(missing) && !length(extra) && !bad_done) {
        "It has a name more than once."
      }
    )
  }

  if (stateful) {
    must <- "{what} must return {.code list(target = , state = )}, because it has a {.arg state} argument."
    hint <- "Return the state for the next call as {.code state}, or remove the {.arg state} argument and return the target matrix."
  } else {
    must <- "{what} must return the target matrix or {.code list(target = , state = )}."
    hint <- "Use {.code state = NULL} when the next call needs nothing from this one."
  }
  if (only_done) {
    hint <- "Return {.code done = FALSE} until the bend method has converged, and {.code done = TRUE} from then on."
  }

  cli::cli_abort(
    c(
      must,
      rlang::set_names(problem, rep("x", length(problem))),
      "i" = hint
    ),
    call = call
  )
}

check_method_type <- function(method, type, call) {
  if (type %in% method$supports) {
    return(invisible(NULL))
  }

  cli::cli_abort(
    c(
      "{.code {call_label(method$call)}} doesn't support matrix type {.val {type}}.",
      "i" = "Supported types: {.val {method$supports}}."
    ),
    call = call
  )
}

# a bend method with `weights = "none"` only works when the update moves every
# element fully to the target. That is the default update with every
# off-diagonal multiplier 1, as with weights_none(). The effect is checked,
# not the weight method, so equivalent weights pass
check_method_weights <- function(method, weights, mat, multipliers, call) {
  if (identical(method$weights, "any")) {
    return(invisible(NULL))
  }

  if (!is.null(multipliers)) {
    multipliers <- matrix(multipliers, nrow = nrow(mat), ncol = ncol(mat))
    if (all(multipliers[row(mat) != col(mat)] == 1)) {
      return(invisible(NULL))
    }
  }

  problem <- if (is.null(multipliers)) {
    "{.code {call_label(weights$call)}} updates the matrix in its own way."
  } else {
    "{.code {call_label(weights$call)}} gives some elements a multiplier below 1."
  }

  cli::cli_abort(
    c(
      "{.code {call_label(method$call)}} only works with {.code weights = weights_none()}.",
      "x" = problem,
      "i" = "Leave out {.arg weights}, or use a bend method that works with them, such as {.fn method_jorjani}."
    ),
    call = call
  )
}
