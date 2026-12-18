#' @export
print.bend <- function(x, digits = 4, ...) {
  cat(
    bend_header("bend", dim(x$result), x$type, x$method, x$weights),
    "\n",
    sep = ""
  )
  cat(sprintf(
    "%s; smallest eigenvalue %s -> %s; condition number %s\n",
    bend_status(x$converged, x$positive_definite, x$iterations),
    format(min(x$eigenvalues$before), digits = digits),
    format(min(x$eigenvalues$after), digits = digits),
    format_condition(condition_number(x$eigenvalues$after), digits)
  ))
  print_max_correlation(x$control$max_correlation)
  print_filled_count(count_missing(x$missing), x$fill)
  print_fixed_count(count_missing(x$fixed))
  print_rounding(x$control$digits, x$control$rounding)
  if (!is.null(x$trace)) {
    cat("Iteration trace in `$trace`\n")
  }
  cat("\n")
  print(x$result, digits = digits, ...)
  invisible(x)
}

print_max_correlation <- function(max_correlation) {
  if (!is.null(max_correlation)) {
    cat("Absolute correlations capped at ", max_correlation, "\n", sep = "")
  }
}

# the number of missing (or fixed) elements, counting each pair of traits once
count_missing <- function(missing) {
  if (is.null(missing)) {
    return(0L)
  }

  sum(missing & upper.tri(missing))
}

# say how many missing elements were filled, and how
print_filled_count <- function(n, fill) {
  if (n > 0L) {
    cat(sprintf(
      "%d missing element%s filled with %s\n",
      n,
      if (n == 1L) "" else "s",
      call_label(fill)
    ))
  }
}

# say how many elements the weights kept fixed, e.g. by standard errors of 0
print_fixed_count <- function(n) {
  if (n > 0L) {
    cat(sprintf(
      "%d element%s fixed by the weights (a multiplier of 0)\n",
      n,
      if (n == 1L) "" else "s"
    ))
  }
}

# `digits` of `bend_control()`, not the significant digits that are printed
print_rounding <- function(digits, rounding) {
  if (!is.null(digits)) {
    cat("Rounded to ", rounding_label(digits, rounding), "\n", sep = "")
  }
}

# "4 decimals" or "4 significant digits"
rounding_label <- function(digits, rounding) {
  unit <- if (identical(rounding, "significant")) {
    "significant digit"
  } else {
    "decimal"
  }
  paste0(digits, " ", unit, if (digits == 1L) "" else "s")
}

bend_header <- function(class, dim, type, method, weights) {
  sprintf(
    "<%s> %dx%d %s matrix, %s, %s",
    class,
    dim[1],
    dim[2],
    if (identical(type, "R")) "correlation" else "(co)variance",
    call_label(method),
    call_label(weights)
  )
}

# the names of rows or columns `i`, or their numbers without names
element_label <- function(names, i) {
  if (is.null(names)) i else names[i]
}

# a method's call as one line of code, `fn(...)` when it is long
call_label <- function(call, width = 50) {
  text <- paste(trimws(deparse(call, width.cutoff = 500L)), collapse = " ")
  if (nchar(text) <= width) {
    return(text)
  }
  fn <- if (is.call(call)) rlang::call_name(call)
  paste0(if (is.null(fn)) "<function>" else fn, "(...)")
}

# the status line of `print()` and `summary()`; `positive_definite` uses the
# rule of `bend()`, so the status always agrees with its warnings
bend_status <- function(converged, positive_definite, iterations) {
  status <- if (converged) {
    "positive-definite"
  } else if (positive_definite) {
    # the condition number is still above `max_condition`
    "positive-definite but not converged"
  } else {
    "not positive-definite"
  }

  sprintf(
    "%s after %d iteration%s",
    status,
    iterations,
    if (iterations == 1L) "" else "s"
  )
}

format_condition <- function(x, digits) {
  if (is.na(x)) {
    return("NA")
  }
  # round in R first: C's %g can switch between fixed and scientific
  # notation differently across platforms for values just below a power of 10
  trimws(formatC(signif(x, digits), digits = digits, format = "g"))
}
