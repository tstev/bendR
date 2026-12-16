#' Create a bend method
#'
#' Use `new_bend_method()` to add your own way of making a matrix
#' positive-definite. In each iteration, [bend()] calls `step()` to propose a
#' positive-definite *target* from the current matrix, and moves the matrix
#' towards it with the weight method. A correlation matrix is then rescaled
#' to a unit diagonal by [bend()] itself, so one method works for both matrix
#' types. The built-in methods, [method_jorjani()], [method_scaled_clip()] and
#' [method_schaeffer()], are built the same way.
#'
#' [bendR-extending] has the full contract for `step()` and `init()`, and
#' `vignette("extending-bendR")` writes methods step by step.
#'
#' @param step A function proposing the target. It has the argument `mat`,
#'   the current matrix, and can have `type` and `state`. It returns the
#'   target matrix, or, if it has `state`, `list(target = , state = )` with
#'   the state for the next call.
#' @param init `NULL`, or a function computing the state of the first call of
#'   `step()`. It is called once, before the first iteration, and can have
#'   `mat`, the input matrix, `type`, and `missing`, a logical matrix that is
#'   `TRUE` at the elements of `mat` that were missing and have been filled.
#' @param supports Matrix types the method supports: `"V"` (covariance),
#'   `"R"` (correlation) or both. If `NULL` (the default), both. This
#'   declares what the method can bend, unlike the `type` argument of
#'   [bend()], which is the type of one matrix.
#' @param call The call shown in messages about the method and stored in the
#'   result of [bend()]. The default, the call that created the method, e.g.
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
#' bend(V, method = method_floor())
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
#' bend(RG, method = method_clip())
#'
#' # A method with state: `init()` computes a floor, relative to the largest
#' # eigenvalue of the input, which every `step()` passes on. This is how
#' # method_scaled_clip() works
#' method_relative_clip <- function(eps = 1e-3) {
#'   force(eps)
#'   new_bend_method(
#'     init = function(mat) {
#'       eps * max(eigen(mat, symmetric = TRUE, only.values = TRUE)$values)
#'     },
#'     step = function(mat, state) {
#'       eig <- eigen(mat, symmetric = TRUE)
#'       target <- reconstruct(eig, pmax(eig$values, state))
#'       list(target = target, state = state)
#'     }
#'   )
#' }
#'
#' bend(V, method = method_relative_clip())
#'
#' # A state that changes: the floor doubles on every even iteration. The
#' # method is only an illustration of how `step()` passes on a different
#' # state each time
#' method_growing_floor <- function(eps = 1e-6, growth = 2) {
#'   force(eps)
#'   force(growth)
#'   new_bend_method(
#'     init = \() list(iteration = 1, floor = eps),
#'     step = function(mat, state) {
#'       eig <- eigen(mat, symmetric = TRUE)
#'       target <- reconstruct(eig, pmax(eig$values, state$floor))
#'       if (state$iteration %% 2 == 0) {
#'         state$floor <- state$floor * growth
#'       }
#'       state$iteration <- state$iteration + 1
#'       list(target = target, state = state)
#'     },
#'     supports = "V"
#'   )
#' }
#'
#' bend(V, method = method_growing_floor(), weights = weights_hadamard(n = W))
#'
#' @export
new_bend_method <- function(
  step,
  init = NULL,
  supports = NULL,
  call = rlang::caller_call()
) {
  # the call that created the method, for messages and the result
  if (is.null(call)) {
    call <- rlang::current_call()
  }
  # a call taken from the stack can carry a source reference, which would
  # print instead of the call
  attr(call, "srcref") <- NULL
  check_function_args(step, required = "mat", optional = c("type", "state"))
  check_function_args(
    init,
    optional = c("mat", "type", "missing"),
    allow_null = TRUE
  )
  if (!is.null(supports)) {
    supports <- rlang::arg_match(supports, c("V", "R"), multiple = TRUE)
  }
  if (is.null(supports)) {
    supports <- c("V", "R")
  }
  if (length(supports) == 0L) {
    cli::cli_abort("{.arg supports} must contain {.val V}, {.val R} or both.")
  }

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
      call = call
    ),
    class = "bendR_method"
  )
}

call_init <- function(method, mat, type, missing, labels, call) {
  if (is.null(method$init)) {
    return(NULL)
  }

  call_plugin(
    method$init,
    "init",
    method$init_args,
    list(mat = mat, type = type, missing = missing),
    labels$failed$init,
    call
  )
}

# A step without a `state` argument can return the target itself. A step with
# one must return `list(target = , state = )`. The shape is checked at every
# call, because a step can return a different shape in a later iteration,
# e.g. without `state`, which would otherwise be lost. The test is cheap; the
# error is only built when it fails.
call_step <- function(method, mat, type, state, labels, call) {
  out <- call_plugin(
    method$step,
    "step",
    method$step_args,
    list(mat = mat, type = type, state = state),
    labels$failed$step,
    call
  )

  if (!method$stateful && !is.list(out)) {
    out <- list(target = out, state = NULL)
  } else if (!is_step_result(out)) {
    check_step_result(out, method$stateful, labels$step, call)
  }

  check_returned_matrix(
    out[["target"]],
    mat,
    what = paste("The target returned by", labels$step),
    call = call
  )

  out
}

# `list(target = , state = )`, in either order
is_step_result <- function(out) {
  is.list(out) &&
    length(out) == 2L &&
    !anyNA(match(c("target", "state"), names(out)))
}

check_step_result <- function(out, stateful, what, call) {
  if (is_step_result(out)) {
    return(invisible(NULL))
  }

  expected <- c("target", "state")
  nms <- names(out)

  problem <- if (!is.list(out)) {
    cli::format_inline("It returned {obj_type_friendly(out)}.")
  } else {
    missing <- setdiff(expected, nms)
    extra <- setdiff(nms, expected)
    c(
      if (length(missing)) cli::format_inline("It lacks {.code {missing}}."),
      if (length(extra)) cli::format_inline("It also has {.code {extra}}."),
      if (!length(missing) && !length(extra)) "It has a name more than once."
    )
  }

  if (stateful) {
    must <- "{what} must return {.code list(target = , state = )}, because it has a {.arg state} argument."
    hint <- "Return the state for the next call as {.code state}, or remove the {.arg state} argument and return the target matrix."
  } else {
    must <- "{what} must return the target matrix or {.code list(target = , state = )}."
    hint <- "Use {.code state = NULL} when the next call needs nothing from this one."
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
