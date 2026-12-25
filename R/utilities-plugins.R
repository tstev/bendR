# Calling the methods' functions ----------------------------------------------
#
# User-supplied functions are called by argument name, with only the
# arguments they have, their errors are reported with the call that created
# the method, and their results are checked.

# the call that created a method, for messages and the result of bend().
# `constructor` is the call of the `new_*()` function, for a method that was made
# at the top level. A call from the stack can carry a source reference, which
# would print instead of the call
creation_call <- function(call, constructor) {
  call <- call %||% constructor
  attr(call, "srcref") <- NULL
  call
}

# the arguments of `available` that `bend()` passes to `fn`: those `fn` has,
# or all of them when it has `...`
plugin_args <- function(fn, available) {
  nms <- names(formals(args(fn)))
  if ("..." %in% nms) available else available[available %in% nms]
}

# call `fn` as `name(arg = arg, ...)` with the arguments `args`, taken from
# the named list `values`, so that its errors show a short call. `failed`
# says in plain words what couldn't be done when `fn` fails.
call_plugin <- function(fn, name, args, values, failed, call) {
  plugin_caller(fn, name, args, failed, call)(values)
}

# a function of `values` that calls `fn` as call_plugin() does. The call is
# built once, so a caller made before the iterations costs little in each of
# them. Every call gets a new environment for its arguments, so an argument
# that `fn` keeps unevaluated, e.g. in its state, keeps its value. `failed`
# and `call` are only evaluated when `fn` fails.
plugin_caller <- function(fn, name, args, failed, call) {
  fn_env <- rlang::new_environment(
    rlang::set_names(list(fn), name),
    parent = baseenv()
  )
  expr <- rlang::call2(name, !!!rlang::syms(rlang::set_names(args)))

  function(values) {
    env <- list2env(values[args], parent = fn_env)
    with_plugin_context(eval(expr, env), failed, call)
  }
}

# "`step()` of the bend method", for errors about its result. Formatting takes
# longer than an iteration, so use it only where an error is built
plugin_name <- function(fn, kind) {
  cli::format_inline("{.fn {fn}} of the {kind}")
}

# like `rlang::try_fetch()`, at a fraction of its cost in every iteration. A
# calling handler keeps the backtrace of the error. After a stack overflow no
# stack is left to build the error there, so it is built after unwinding.
with_plugin_context <- function(expr, failed, call) {
  tryCatch(
    withCallingHandlers(
      expr,
      error = function(cnd) {
        if (inherits(cnd, "bendR_error_input")) {
          # a problem with what the user gave, not with the function
          cnd$call <- cnd$call %||% call
          rlang::cnd_signal(cnd)
        } else if (!inherits(cnd, "stackOverflowError")) {
          cli::cli_abort(failed, parent = cnd, call = call)
        }
      }
    ),
    stackOverflowError = function(cnd) {
      cli::cli_abort(failed, parent = cnd, call = call)
    }
  )
}

# an error about what the user gave to a method of bendR itself. In a function
# that `bend()` calls, `call = NULL` reports it with the call that created the
# method, without the name of an internal function
abort_input <- function(message, call = NULL, .envir = parent.frame()) {
  cli::cli_abort(
    message,
    class = "bendR_error_input",
    call = call,
    .envir = .envir
  )
}

describe_value <- function(x) {
  if (is.matrix(x)) {
    return(cli::format_inline("a {nrow(x)}x{ncol(x)} matrix"))
  }
  obj_type_friendly(x)
}
