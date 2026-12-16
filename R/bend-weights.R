#' Create a weight method
#'
#' A weight method decides how far each element moves from the current matrix
#' towards the target proposed by the bend method, with a *multiplier* for
#' each element between 0 and 1: 0 keeps the element and 1 moves it fully to
#' the target. Use `new_weight_method()` to add your own. [weights_hadamard()]
#' is built the same way, and is the example to read.
#'
#' Most weight methods only need `init()`, which returns the multipliers once,
#' before the first iteration. A custom `update()` replaces the element-wise
#' update. [bendR-extending] has the full contract, and
#' `vignette("extending-bendR")` writes a weight method step by step.
#'
#' @param init A function returning the state of the weight method. It is
#'   called once, before the first iteration, and can have `mat`, the input
#'   matrix, `type`, and `missing`, a logical matrix that is `TRUE` at the
#'   elements of `mat` that were missing and have been filled. With the
#'   default `update`, the state is the multipliers: a single number, or a
#'   matrix the size of `mat`, with values between 0 and 1.
#' @param update `NULL` for the default element-wise update with the
#'   multipliers (see "How the multipliers work" in [weights_hadamard()]), or
#'   a function returning the next weighted matrix. It has `mat`, the current matrix,
#'   and `target`, and can have `state`, the result of `init()`, which is the
#'   same in every iteration.
#' @param call The call shown in messages about the weight method and stored
#'   in the result of [bend()]. The default, the call that created the weight
#'   method, e.g. `weights_half()`, rarely needs changing.
#'
#' @return An object of class `bendR_weights`.
#'
#' @family extending bendR
#'
#' @examples
#' # Move every element halfway towards the target
#' weights_half <- function() {
#'   new_weight_method(init = \() 0.5)
#' }
#'
#' bend(V, weights = weights_half())
#'
#' # A custom `update()`: no element changes by more than a fraction of the
#' # largest absolute element of the input in one iteration. `init()` computes
#' # that limit once, and `update()` receives it as `state`
#' weights_capped <- function(fraction = 0.05) {
#'   force(fraction)
#'   new_weight_method(
#'     init = function(mat) fraction * max(abs(mat)),
#'     update = function(mat, target, state) {
#'       mat + pmax(pmin(target - mat, state), -state)
#'     }
#'   )
#' }
#'
#' bend(V, weights = weights_capped())
#'
#' @export
new_weight_method <- function(
  init,
  update = NULL,
  call = rlang::caller_call()
) {
  # the call that created the method, for messages and the result
  if (is.null(call)) {
    call <- rlang::current_call()
  }
  # a call taken from the stack can carry a source reference, which would
  # print instead of the call
  attr(call, "srcref") <- NULL
  check_function_args(init, optional = c("mat", "type", "missing"))
  check_function_args(
    update,
    required = c("mat", "target"),
    optional = "state",
    allow_null = TRUE
  )

  structure(
    list(
      init = init,
      init_args = plugin_args(init, c("mat", "type", "missing")),
      update = update,
      update_args = if (!is.null(update)) {
        plugin_args(update, c("mat", "target", "state"))
      },
      call = call
    ),
    class = "bendR_weights"
  )
}

#' No weighting
#'
#' Unweighted bending, the default of [bend()]: every element moves fully to
#' the target proposed by the bend method.
#'
#' @inherit new_weight_method return
#'
#' @family weight methods
#'
#' @examples
#' bend(V, weights = weights_none())
#'
#' @export
weights_none <- function() {
  new_weight_method(init = \() 1)
}

# the default update of a weight method: multipliers `w` move each element
# of `mat` part of the way to `target`
update_hadamard <- function(mat, target, w) {
  mat - (mat - target) * w
}

call_weights_init <- function(weights, mat, type, missing, labels, call) {
  w <- call_plugin(
    weights$init,
    "init",
    weights$init_args,
    list(mat = mat, type = type, missing = missing),
    labels$failed$weights_init,
    call
  )

  # the default update needs multipliers
  if (is.null(weights$update)) {
    shape_ok <- is.numeric(w) &&
      (length(w) == 1L || (is.matrix(w) && identical(dim(w), dim(mat))))

    if (shape_ok && is.matrix(w)) {
      w <- unname(match_names(w, mat, call))
      # the unit diagonal of a correlation matrix is known exactly; a
      # positive diagonal multiplier would also let the rescaling to a unit
      # diagonal change elements with a multiplier of 0
      if (identical(type, "R")) {
        diag(w) <- 0
      }
    }

    if (!shape_ok || !all(is.finite(w)) || any(w < 0)) {
      cli::cli_abort(
        c(
          "{labels$weights_init} must return a single number or a {nrow(mat)}x{ncol(mat)} matrix of finite, non-negative multipliers.",
          "x" = "It returned {describe_value(w)}."
        ),
        call = call
      )
    }

    if (any(w > 1)) {
      cli::cli_abort(
        c(
          "The multipliers of {.code {call_label(call)}} must be at most 1.",
          "x" = "The largest is {format(max(w), digits = 4)}. A multiplier above 1 moves an element past the target, so bending can diverge.",
          "i" = "Divide them by their largest value, e.g. with {.code scale = TRUE} in {.fn weights_hadamard}."
        ),
        call = call
      )
    }
  }

  w
}

# put the multipliers `w` in the order of the rows and columns of `mat` when
# both have names; otherwise they are matched by position. Symmetric
# matrices have the same row and column names. `what` names `w` in the error.
match_names <- function(
  w,
  mat,
  call,
  what = "The multipliers of {.code {call_label(call)}}"
) {
  names_w <- rownames(w)
  names_mat <- rownames(mat)
  if (is.null(names_w) || is.null(names_mat) || identical(names_w, names_mat)) {
    return(w)
  }

  if (
    setequal(names_w, names_mat) &&
      !anyDuplicated(names_w) &&
      !anyDuplicated(names_mat)
  ) {
    return(w[names_mat, names_mat])
  }

  only_one <- union(setdiff(names_w, names_mat), setdiff(names_mat, names_w))
  cli::cli_abort(
    c(
      paste(
        cli::format_inline(what),
        "must have the same row and column names as {.arg mat}, in any order."
      ),
      "x" = if (length(only_one)) {
        "Names in only one of them: {.val {only_one}}."
      } else {
        "Names appear more than once."
      },
      "i" = "Remove the names of one of them to match by position."
    ),
    call = call
  )
}

call_update <- function(weights, mat, target, state, labels, call) {
  if (is.null(weights$update)) {
    return(update_hadamard(mat, target, state))
  }

  nxt <- call_plugin(
    weights$update,
    "update",
    weights$update_args,
    list(mat = mat, target = target, state = state),
    labels$failed$update,
    call
  )

  check_returned_matrix(
    nxt,
    mat,
    what = paste("The matrix returned by", labels$update),
    call = call
  )

  nxt
}
