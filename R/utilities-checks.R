check_numeric <- function(
  x,
  ...,
  allow_na = FALSE,
  allow_null = FALSE,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (!missing(x)) {
    if (is.numeric(x)) {
      if (!allow_na && anyNA(x)) {
        cli::cli_abort(
          "{.arg {arg}} can't contain NA values.",
          arg = arg,
          call = call
        )
      }

      if (any(is.infinite(x))) {
        cli::cli_abort(
          "{.arg {arg}} can't contain infinite values.",
          arg = arg,
          call = call
        )
      }

      return(invisible(NULL))
    }

    if (allow_null && rlang::is_null(x)) {
      return(invisible(NULL))
    }
  }

  rlang::stop_input_type(
    x,
    if (!missing(x) && is.matrix(x)) "a numeric matrix" else "a numeric vector",
    ...,
    allow_null = allow_null,
    arg = arg,
    call = call
  )
}

check_positive_number <- function(
  x,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  rlang::check_number_decimal(x, allow_infinite = FALSE, arg = arg, call = call)
  if (x <= 0) {
    cli::cli_abort(
      "{.arg {arg}} must be a positive number, not {x}.",
      call = call
    )
  }

  invisible(NULL)
}

# a number above 0 and below 1, or also 1 itself with `allow_one`
check_fraction <- function(
  x,
  allow_one = FALSE,
  hint = NULL,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  rlang::check_number_decimal(x, allow_infinite = FALSE, arg = arg, call = call)
  if (x > 0 && (x < 1 || (allow_one && x == 1))) {
    return(invisible(NULL))
  }

  upper <- if (allow_one) "at most" else "less than"
  cli::cli_abort(
    c(
      "{.arg {arg}} must be greater than 0 and {upper} 1, not {x}.",
      "i" = hint
    ),
    call = call
  )
}

# a matrix or vector with no negative values, e.g. standard errors or weights
check_non_negative <- function(
  x,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (any(x < 0, na.rm = TRUE)) {
    cli::cli_abort("{.arg {arg}} can't contain negative values.", call = call)
  }
  invisible(NULL)
}

# the variances on the diagonal, for what is done on the correlation scale.
# `problem` says what can't be done without them
check_positive_variances <- function(
  mat,
  problem = "{.arg mat} must have positive variances.",
  hint = NULL,
  call = NULL,
  .envir = parent.frame()
) {
  bad <- which(!(diag(mat) > 0))
  if (length(bad) == 0L) {
    return(invisible(NULL))
  }

  traits <- matrix_labels(mat)[bad]
  abort_input(
    c(
      cli::format_inline(problem, .envir = .envir),
      "x" = "The variance{?s} of trait{?s} {traits} {?isn't/aren't} positive.",
      "i" = hint
    ),
    call = call
  )
}

check_positive_eigenvalue <- function(values) {
  largest <- max(values)
  if (largest <= 0) {
    abort_input(c(
      "{.arg mat} must have a positive eigenvalue.",
      "x" = "Its largest eigenvalue is {format(largest, digits = 4)}."
    ))
  }
  invisible(NULL)
}

check_variance <- function(
  x,
  n = NULL,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  check_numeric(x, arg = arg, call = call)
  if (is.null(dim(x)) && (is.null(n) || length(x) == n) && all(x >= 0)) {
    return(invisible(NULL))
  }

  if (is.null(n)) {
    msg <- "{.arg {arg}} must be a numeric vector of non-negative variances."
  } else {
    msg <- "{.arg {arg}} must be a numeric vector of {n} non-negative variances."
  }
  cli::cli_abort(msg, arg = arg, call = call)
}

check_matrix <- function(
  x,
  ...,
  allow_na = FALSE,
  allow_null = FALSE,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (!missing(x)) {
    if (is.matrix(x)) {
      if (!allow_na && anyNA(x)) {
        cli::cli_abort(
          "{.arg {arg}} can't contain NA values.",
          arg = arg,
          call = call
        )
      }

      return(invisible(NULL))
    }

    if (allow_null && rlang::is_null(x)) {
      return(invisible(NULL))
    }
  }

  rlang::stop_input_type(
    x,
    "a matrix",
    ...,
    allow_null = allow_null,
    arg = arg,
    call = call
  )
}

check_square_matrix <- function(
  x,
  ...,
  allow_na = FALSE,
  allow_null = FALSE,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  check_matrix(
    x,
    ...,
    allow_na = allow_na,
    allow_null = allow_null,
    arg = arg,
    call = call
  )

  if (allow_null && rlang::is_null(x)) {
    return(invisible(NULL))
  }

  if (nrow(x) == ncol(x) && nrow(x) > 0L) {
    return(invisible(NULL))
  }

  if (nrow(x) == ncol(x)) {
    cli::cli_abort(
      "{.arg {arg}} must have at least one row and column.",
      ...,
      arg = arg,
      call = call
    )
  }

  cli::cli_abort(
    "{.arg {arg}} must be a square matrix, not a {nrow(x)}x{ncol(x)} matrix.",
    ...,
    arg = arg,
    call = call
  )
}

check_symmetric_matrix <- function(
  x,
  ...,
  allow_na = FALSE,
  allow_null = FALSE,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  check_square_matrix(
    x,
    ...,
    allow_na = allow_na,
    allow_null = allow_null,
    arg = arg,
    call = call
  )

  if (allow_null && rlang::is_null(x)) {
    return(invisible(NULL))
  }

  # symmetry is about the values and the row and column names: other
  # attributes, such as the `"missing"` attribute of `fill_missing()`, are
  # not compared
  plain <- x
  if (!all(names(attributes(x)) %in% c("dim", "dimnames"))) {
    attributes(plain) <- list(dim = dim(x), dimnames = dimnames(x))
  }
  if (isSymmetric(plain, check.attributes = TRUE)) {
    return(invisible(NULL))
  }

  cli::cli_abort(
    c("{.arg {arg}} must be a symmetric matrix.", asymmetry_details(x, arg)),
    ...,
    arg = arg,
    call = call
  )
}

# how a square matrix `x` departs from symmetry: the largest difference
# between the two triangles, with a hint for rounding error, or names that
# differ between rows and columns
asymmetry_details <- function(x, arg) {
  if (!is.numeric(x)) {
    return(NULL)
  }

  # an NA in one triangle and a value in the other: the 0 of a symmetric
  # matrix with the same names, which would otherwise be read as equal
  na_off <- is.na(x) != t(is.na(x))
  if (any(na_off)) {
    where <- sort(which(na_off, arr.ind = TRUE)[1, ])
    return(c(
      "x" = cli::format_inline(
        "{.code {arg}[{where[[1]]}, {where[[2]]}]} is NA but {.code {arg}[{where[[2]]}, {where[[1]]}]} is not."
      )
    ))
  }

  diff <- abs(x - t(x))
  largest <- suppressWarnings(max(diff, na.rm = TRUE))
  if (!is.finite(largest) || largest == 0) {
    return(c("x" = "Its row and column names differ."))
  }

  where <- sort(which(diff == largest, arr.ind = TRUE)[1, ])
  c(
    "x" = cli::format_inline(
      "{.code {arg}[{where[[1]]}, {where[[2]]}]} and {.code {arg}[{where[[2]]}, {where[[1]]}]} differ by {format(largest, digits = 3)}."
    ),
    "i" = cli::format_inline(
      "If that is rounding error, use {.code ({arg} + t({arg})) / 2}."
    )
  )
}

check_correlation_matrix <- function(
  x,
  ...,
  allow_out_of_range = FALSE,
  allow_na = FALSE,
  allow_null = FALSE,
  hint = NULL,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  check_symmetric_matrix(
    x,
    ...,
    allow_na = allow_na,
    allow_null = allow_null,
    arg = arg,
    call = call
  )

  check_numeric(x, ..., allow_na = allow_na, arg = arg, call = call)

  if (allow_null && rlang::is_null(x)) {
    return(invisible(NULL))
  }

  in_range <- allow_out_of_range || all(abs(x) <= 1, na.rm = TRUE)
  unit_diagonal <- has_unit_diagonal(x)
  if (unit_diagonal && in_range) {
    return(invisible(NULL))
  }

  problem <- if (unit_diagonal) {
    at <- which(abs(x) > 1 & upper.tri(x), arr.ind = TRUE)[1, , drop = FALSE]
    "Element {element_labels(x, at)} is {format(x[at], digits = 4)}, outside [-1, 1]."
  } else {
    at <- which.max(abs(diag(x) - 1))
    "Its diagonal must be 1, but is {format(diag(x)[[at]], digits = 4)} for trait {matrix_labels(x)[at]}."
  }
  cli::cli_abort(
    c(
      "{.arg {arg}} must be a correlation matrix.",
      "x" = problem,
      "i" = hint
    ),
    ...,
    call = call,
    arg = arg
  )
}

# check the matrix `bend()` and `fill_missing()` are given: symmetric and
# numeric, with `NA` only off the diagonal and in a symmetric pattern
check_partial_matrix <- function(
  x,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  rlang::check_required(x, arg = arg, call = call)
  check_square_matrix(x, allow_na = TRUE, arg = arg, call = call)
  check_numeric(x, allow_na = TRUE, arg = arg, call = call)

  nan <- which(is.nan(x), arr.ind = TRUE)
  if (nrow(nan) > 0L) {
    elements <- cli::cli_vec(
      sprintf(
        "[%s, %s]",
        element_label(rownames(x), nan[, 1]),
        element_label(colnames(x), nan[, 2])
      ),
      list("vec-trunc" = 5, "vec-trunc-style" = "head")
    )
    cli::cli_abort(
      c(
        "{.arg {arg}} can't contain NaN values.",
        "x" = "NaN at {elements}.",
        "i" = "NaN usually means a failed calculation. Use NA for a missing element."
      ),
      arg = arg,
      call = call
    )
  }

  if (anyNA(x)) {
    missing <- is.na(x)

    if (any(diag(missing))) {
      traits <- matrix_labels(x)[diag(missing)]
      cli::cli_abort(
        c(
          "The diagonal of {.arg {arg}} can't contain NA values.",
          "x" = "The diagonal is NA for trait{?s} {traits}.",
          "i" = "Only off-diagonal elements can be filled."
        ),
        arg = arg,
        call = call
      )
    }

    one_sided <- which(missing & !t(missing))
    if (length(one_sided)) {
      where <- arrayInd(one_sided[[1]], dim(x))
      cli::cli_abort(
        c(
          "The missing elements of {.arg {arg}} must be symmetric.",
          "x" = "{.code {arg}[{where[[1]]}, {where[[2]]}]} is NA, but {.code {arg}[{where[[2]]}, {where[[1]]}]} isn't."
        ),
        arg = arg,
        call = call
      )
    }
  }

  check_symmetric_matrix(x, allow_na = TRUE, arg = arg, call = call)
}

# check that `x` is an object of `class`, e.g. a bend method
check_inherits <- function(
  x,
  class,
  what,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (inherits(x, class)) {
    return(invisible(NULL))
  }

  cli::cli_abort(
    c(
      "{.arg {arg}} must be {what}, not {obj_type_friendly(x)}.",
      "i" = example_hint(class)
    ),
    call = call
  )
}

# how to create an object of `class`, for a user who gave the name of a method
# as a string, or its function without parentheses
example_hint <- function(class) {
  example <- switch(
    class,
    bendR_method = "method_jorjani()",
    bendR_weights = "weights_hadamard(n = n)",
    bendR_fill = "fill_mean()"
  )
  if (!is.null(example)) {
    cli::format_inline("Use a call such as {.code {example}}.")
  }
}

# `bend()` has no default method, so the error says which ones there are. They
# are the exported `method_*()` functions, so a new one is listed by itself.
abort_no_method <- function(call = rlang::caller_env()) {
  methods <- grep("^method_", getNamespaceExports("bendR"), value = TRUE)
  methods <- sort(methods, method = "radix")
  links <- vapply(methods, fn_link, character(1))
  cli::cli_abort(
    c(
      "{.arg method} must be supplied.",
      "i" = "Choose {.or {links}}.",
      "i" = "{.code vignette(\"bendR\")} compares them."
    ),
    call = call
  )
}

# check that `x` is a function that `bend()` can call: it has the `required`
# arguments (or `...`), and it doesn't require arguments other than
# `required` and `optional`
check_function_args <- function(
  x,
  required = character(),
  optional = character(),
  ...,
  allow_null = FALSE,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  check_function(x, ..., allow_null = allow_null, arg = arg, call = call)

  if (is.null(x)) {
    return(invisible(NULL))
  }

  fmls <- formals(args(x))
  nms <- names(fmls)

  missing_args <- if ("..." %in% nms) character() else setdiff(required, nms)

  needed <- nms[vapply(fmls, rlang::is_missing, logical(1))]
  extra_args <- setdiff(needed, c(required, optional, "..."))

  if (length(missing_args) == 0L && length(extra_args) == 0L) {
    return(invisible(NULL))
  }

  must <- if (length(required)) {
    cli::format_inline("must have {.arg {required}}")
  }
  can <- if (length(optional)) {
    cli::format_inline("can have {.arg {optional}}")
  }
  info <- paste0("It ", paste(c(must, can), collapse = " and "), ".")

  cli::cli_abort(
    c(
      "{.arg {arg}} must be a function that {.fn bend} can call.",
      "x" = if (length(missing_args)) {
        "It lacks the argument{?s} {.arg {missing_args}}."
      },
      "x" = if (length(extra_args)) {
        "It requires the argument{?s} {.arg {extra_args}}, which {.fn bend} doesn't supply."
      },
      "i" = "{info}"
    ),
    call = call
  )
}

# check a matrix returned by a user-supplied function against the matrix
# being bent; `what` describes where it came from
check_returned_matrix <- function(x, mat, what, call = rlang::caller_env()) {
  if (!is.matrix(x) || !is.numeric(x)) {
    cli::cli_abort(
      "{what} must be a numeric matrix, not {obj_type_friendly(x)}.",
      call = call
    )
  }

  if (!identical(dim(x), dim(mat))) {
    cli::cli_abort(
      "{what} must be a {nrow(mat)}x{ncol(mat)} matrix, not a {nrow(x)}x{ncol(x)} matrix.",
      call = call
    )
  }

  if (!all(is.finite(x))) {
    cli::cli_abort("{what} must contain only finite values.", call = call)
  }

  invisible(NULL)
}

# `NULL`, `Inf` (both: no limit, returned as `NULL`) or a number greater than 1
check_condition_limit <- function(
  x,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  rlang::check_number_decimal(
    x,
    allow_infinite = TRUE,
    allow_null = TRUE,
    arg = arg,
    call = call
  )

  if (!is.null(x) && x <= 1) {
    cli::cli_abort(
      "{.arg {arg}} must be a number greater than 1, not {x}.",
      arg = arg,
      call = call
    )
  }

  # `Inf` is another way to say "no limit"
  if (identical(x, Inf)) {
    return(NULL)
  }
  x
}

# `NULL` (no limit) or a number strictly between 0 and 1
check_correlation_limit <- function(
  x,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  rlang::check_number_decimal(
    x,
    allow_infinite = FALSE,
    allow_null = TRUE,
    arg = arg,
    call = call
  )

  if (!is.null(x)) {
    check_fraction(
      x,
      hint = "Use {.code {arg} = NULL} for no limit.",
      arg = arg,
      call = call
    )
  }

  invisible(NULL)
}
