# The arguments of bend_sensitivity() that can be a list to vary

# an argument that is one object of `class`, or a list of them to vary, as a
# named list. The names label the output: those given, or else the calls
# that created the objects.
as_choices <- function(
  x,
  class,
  what,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (inherits(x, class)) {
    x <- list(x)
  } else if (!rlang::is_bare_list(x) || length(x) == 0L) {
    cli::cli_abort(
      c(
        "{.arg {arg}} must be {what} or a list of them, not {object_label(x)}.",
        "i" = example_hint(class)
      ),
      call = call
    )
  } else {
    wrong <- which(!vapply(x, inherits, logical(1), class))
    if (length(wrong) > 0L) {
      i <- wrong[1L]
      cli::cli_abort(
        c(
          "{.arg {arg}[[{i}]]} must be {what}, not {object_label(x[[i]])}.",
          "i" = example_hint(class)
        ),
        call = call
      )
    }
  }

  # the names given, and a label from its call for each element without one
  labels <- names(x)
  if (is.null(labels)) {
    labels <- rep("", length(x))
  }
  unnamed <- which(!nzchar(labels))
  labels[unnamed] <- vapply(
    unnamed,
    \(i) choice_label(x[[i]], i),
    character(1)
  )
  rlang::set_names(x, make.unique(labels))
}

choice_label <- function(x, i) {
  if (inherits(x, "bendR_control")) {
    return(control_label(x))
  }
  if (is.null(x$call)) paste("control", i) else call_label(x$call)
}

# a control labelled by the settings that differ from the default, which is
# more informative than the call and doesn't depend on how it was evaluated
control_label <- function(control) {
  default <- bend_control()
  fields <- c(
    "max_iter",
    "tol",
    "max_condition",
    "max_correlation",
    "digits",
    "rounding",
    "trace"
  )
  changed <- fields[
    !vapply(
      fields,
      \(field) identical(control[[field]], default[[field]]),
      logical(1)
    )
  ]
  if (length(changed) == 0L) {
    return("bend_control()")
  }
  settings <- vapply(
    changed,
    \(field) paste0(field, " = ", format_setting(control[[field]])),
    character(1)
  )
  paste0("bend_control(", paste(settings, collapse = ", "), ")")
}

format_setting <- function(x) {
  if (is.character(x)) paste0('"', x, '"') else paste(format(x))
}

# the type of an object in an error message, naming bendR's own classes
object_label <- function(x) {
  if (inherits(x, "bendR_method")) {
    return("a bend method")
  }
  if (inherits(x, "bendR_weights")) {
    return("a weight method")
  }
  if (inherits(x, "bendR_fill")) {
    return("a fill method")
  }
  if (inherits(x, "bendR_control")) {
    return("a `bend_control()` object")
  }
  obj_type_friendly(x)
}

check_bend_count <- function(n, max_bends, choices, call) {
  if (n < 2L) {
    cli::cli_abort(
      c(
        "There is nothing to compare: all arguments are held constant.",
        "i" = "Give {.arg method}, {.arg weights}, {.arg fill} or {.arg control} a list of two or more, e.g. {.code weights = list(weights_none(), weights_hadamard(n = n))}.",
        "i" = "A list in {.arg fill} is only varied when {.arg mat} has missing elements."
      ),
      call = call
    )
  }

  if (n > max_bends) {
    sizes <- lengths(choices)
    sizes <- sizes[sizes > 1L]
    product <- paste(sizes, names(sizes), collapse = " x ")
    cli::cli_abort(
      c(
        "The lists ask for {n} bends, more than {.code max_bends = {max_bends}}.",
        "x" = "{product}.",
        "i" = "Shorten a list or increase {.arg max_bends}."
      ),
      call = call
    )
  }
  invisible(NULL)
}
