# Calling the methods' functions ----------------------------------------------
#
# User-supplied functions are called by argument name, with only the
# arguments they have, their errors are reported with the call that created
# the method, and their results are checked. Labels for the messages are
# built once, before the iterations.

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

# names of the user-supplied functions for checks of their results, and what
# couldn't be done when they fail
plugin_labels <- function() {
  fmt <- function(fn, kind) {
    cli::format_inline("{.fn {fn}} of the {kind}")
  }

  list(
    step = fmt("step", "bend method"),
    init = fmt("init", "bend method"),
    weights_init = fmt("init", "weight method"),
    update = fmt("update", "weight method"),
    failed = list(
      step = "Can't compute the target of the bend method.",
      init = "Can't set up the bend method.",
      weights_init = "Can't set up the weights.",
      update = "Can't update the matrix with the weights."
    )
  )
}

# like `rlang::try_fetch()`, at a fraction of its cost in every iteration. A
# calling handler keeps the backtrace of the error. After a stack overflow no
# stack is left to build the error there, so it is built after unwinding.
with_plugin_context <- function(expr, failed, call) {
  tryCatch(
    withCallingHandlers(
      expr,
      error = function(cnd) {
        if (!inherits(cnd, "stackOverflowError")) {
          cli::cli_abort(failed, parent = cnd, call = call)
        }
      }
    ),
    stackOverflowError = function(cnd) {
      cli::cli_abort(failed, parent = cnd, call = call)
    }
  )
}

describe_value <- function(x) {
  if (is.matrix(x)) {
    return(cli::format_inline("a {nrow(x)}x{ncol(x)} matrix"))
  }
  obj_type_friendly(x)
}
