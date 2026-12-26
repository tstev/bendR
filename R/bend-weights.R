#' Create a weight method
#'
#' A weight method decides how far each element moves from the current matrix
#' towards the target proposed by the bend method, with a *multiplier* for each
#' element between 0 and 1. A multiplier of 0 keeps the element, and 1 moves it
#' fully to the target. Use `new_weight_method()` to add your own.
#' [weights_hadamard()] is built the same way, and is the example to read.
#'
#' Most weight methods only need `init()`, which returns the multipliers once,
#' before the first iteration. A custom `update()` replaces the element-wise
#' update. [bendR-extending] has the full contract, and
#' `vignette("extending-bendR")` writes a weight method step by step.
#'
#' @param init A function returning the state of the weight method. It is called
#'   once, before the first iteration, and can have `mat`, the input matrix,
#'   `type`, and `missing`, a logical matrix that is `TRUE` at the elements of
#'   `mat` that were missing and have been filled. With the default `update`,
#'   the state is the multipliers, either a single number or a matrix the size
#'   of `mat`, with values between 0 and 1.
#' @param update `NULL` for the default element-wise update with the
#'   multipliers (see "How the multipliers work" in [weights_hadamard()]), or
#'   a function returning the next weighted matrix. It has `mat`, the current
#'   matrix, and `target`, and can have `state`, the result of `init()`, which
#'   is the same in every iteration.
#' @param call The call shown in messages about the weight method and stored
#'   in the result of [bend()]. The default, the call that created the weight
#'   method, such as `weights_half()`, rarely needs changing.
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
#' bend(V, method_jorjani(), weights = weights_half(), type = "V")
#'
#' # A custom `update()` computes the next matrix itself; see
#' # vignette("extending-bendR") for an example
#'
#' @export
new_weight_method <- function(
  init,
  update = NULL,
  call = rlang::caller_call()
) {
  call <- creation_call(call, rlang::current_call())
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
#' `weights_none()` is unweighted bending, the default of [bend()]. Every
#' element moves fully to the target proposed by the bend method.
#'
#' @inherit new_weight_method return
#'
#' @family weight methods
#'
#' @examples
#' bend(V, method_jorjani(), weights = weights_none(), type = "V")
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

call_weights_init <- function(weights, mat, type, missing) {
  call <- weights$call
  w <- call_plugin(
    weights$init,
    "init",
    weights$init_args,
    list(mat = mat, type = type, missing = missing),
    "Can't set up the weights.",
    call
  )

  # the default update needs multipliers
  if (is.null(weights$update)) {
    shape_ok <- is.numeric(w) &&
      (length(w) == 1L || (is.matrix(w) && identical(dim(w), dim(mat))))

    if (shape_ok && is.matrix(w)) {
      what <- cli::format_inline(
        "The matrix of multipliers of {.code {call_label(call)}}"
      )
      w <- unname(match_names(w, mat, what, call))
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
          "{.fn init} of the weight method must return a single number or a {nrow(mat)}x{ncol(mat)} matrix of finite, non-negative multipliers.",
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

# a function that calls `update()` of `weights` and checks its result, built
# once like step_caller(); without `update()`, the multipliers in `state`
# move the elements
update_caller <- function(weights) {
  if (is.null(weights$update)) {
    return(update_hadamard)
  }

  call <- weights$call
  update <- plugin_caller(
    weights$update,
    "update",
    weights$update_args,
    "Can't update the matrix with the weights.",
    call
  )

  function(mat, target, state) {
    nxt <- update(list(mat = mat, target = target, state = state))

    check_returned_matrix(
      nxt,
      mat,
      what = paste(
        "The matrix returned by",
        plugin_name("update", "weight method")
      ),
      call = call
    )

    nxt
  }
}
