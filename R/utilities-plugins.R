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
  env <- rlang::new_environment(
    c(rlang::set_names(list(fn), name), values[args]),
    parent = baseenv()
  )
  expr <- rlang::call2(name, !!!rlang::syms(rlang::set_names(args)))
  with_plugin_context(eval(expr, env), failed, call)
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

with_plugin_context <- function(expr, failed, call) {
  rlang::try_fetch(
    expr,
    error = function(cnd) {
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
