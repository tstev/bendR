#' @export
print.bend <- function(x, digits = 3, ...) {
  before <- min(x$eigenvalues$before)
  after <- min(x$eigenvalues$after)
  condition <- condition_number(x$eigenvalues$after)
  control <- x$control
  fields <- c(
    choice_fields(x, count_missing(x$missing), count_missing(x$fixed)),
    list(
      "Smallest eigenvalue" = format_change(before, after, digits),
      "Condition number" = format_condition(condition),
      "Largest correlation change" = largest_correlation_change(x, digits),
      "Largest variance change" = largest_variance_change(x, digits),
      "Correlations capped at" = control$max_correlation,
      "Rounded to" = if (!is.null(control$digits)) {
        rounding_label(control$digits, control$rounding)
      }
    )
  )

  cat_cli({
    cli::cli_text("{.cls {class(x)}} {matrix_label(dim(x$result), x$type)}")
    cli_status(x)
    cli_fields(fields)
    cli::cli_verbatim("")
  })
  print_matrix(x$result, digits, ...)

  summary <- fn_link("summary", "summary.bend")
  plot <- fn_link("plot", "autoplot.bend")
  cat_cli(cli_note("{summary} shows all changes, {plot} draws them"))
  invisible(x)
}

#' @export
print.bendR_method <- function(x, ...) {
  types <- toString(vapply(x$supports, type_label, character(1)))
  weights <- if (identical(x$weights, "any")) "any" else "weights_none() only"

  cat_cli({
    cli::cli_text("{.cls {class(x)}} {call_link(x$call)}")
    cli_fields(list("Matrix types" = types, "Weights" = weights))
    cli_note("use it in {code_link('bend(method = )', 'bend')}")
  })
  invisible(x)
}

#' @export
print.bendR_weights <- function(x, ...) {
  cat_cli({
    cli::cli_text("{.cls {class(x)}} {call_link(x$call)}")
    cli_fields(list("Update" = if (!is.null(x$update)) "its own update()"))
    cli_note("use it in {code_link('bend(weights = )', 'bend')}")
  })
  invisible(x)
}

#' @export
print.bendR_fill <- function(x, ...) {
  bend <- code_link("bend(fill = )", "bend")
  cat_cli({
    cli::cli_text("{.cls {class(x)}} {call_link(x$call)}")
    cli_note("use it in {bend} or {fn_link('fill_missing')}")
  })
  invisible(x)
}

#' @export
print.bendR_control <- function(x, ...) {
  digits <- if (is.null(x$digits)) {
    "no rounding"
  } else if (is.null(x$rounding)) {
    # `bend()` chooses, once it knows the matrix type
    paste(x$digits, "(decimals or significant digits, by matrix type)")
  } else {
    rounding_label(x$digits, x$rounding)
  }
  max_condition <- if (is.null(x$max_condition)) {
    "no limit"
  } else {
    format_whole(x$max_condition)
  }

  cat_cli({
    cli::cli_text("{.cls {class(x)}}")
    cli_fields(list(
      max_iter = format_whole(x$max_iter),
      tol = format_number(x$tol, 3),
      max_condition = max_condition,
      max_correlation = x$max_correlation %||% "no limit",
      digits = digits,
      trace = x$trace
    ))
  })
  invisible(x)
}

# the choices behind a result, for `print()` of a bend result and its summary.
# `n_filled` and `n_fixed` count the filled elements and those that were kept
# fixed, e.g. by standard errors of 0. `weights_none()` keeps nothing fixed, so
# with it the method did, as method_weighted_nearest() can
choice_fields <- function(x, n_filled, n_fixed) {
  fixed <- if (n_fixed > 0L) {
    cli::format_inline(", {n_fixed} element{?s} fixed")
  }
  by_method <- rlang::is_call(x$weights, "weights_none")
  filled <- cli::format_inline(", {n_filled} element{?s} filled")

  list(
    "Method" = paste0(call_link(x$method), if (by_method) fixed),
    "Weights" = paste0(call_link(x$weights), if (!by_method) fixed),
    "Fill" = if (n_filled > 0L) paste0(call_link(x$fill), filled)
  )
}

# "0.66 -> 0.124  [CTFS, CI]", for a covariance matrix on the correlation
# scale. NULL without known correlations, or when none of them changed
largest_correlation_change <- function(x, digits) {
  from <- bend_start(x)
  to <- x$result
  if (any(diag(from) <= 0) || any(diag(to) <= 0)) {
    return(NULL)
  }
  if (identical(x$type, "V")) {
    from <- stats::cov2cor(from)
    to <- stats::cov2cor(to)
  }

  known <- upper.tri(from)
  if (!is.null(x$missing)) {
    known <- known & !x$missing
  }
  if (!any(known) || !changed((to - from)[known])) {
    return(NULL)
  }

  at <- largest_element(to - from, known)
  sprintf(
    "%s  [%s, %s]",
    format_change(from[at], to[at], digits, format_correlation),
    element_label(rownames(from), at[1]),
    element_label(colnames(from), at[2])
  )
}

# "0.01 -> 0.0109  [CI], +9.5%". NULL when no variance changed, for a
# correlation matrix, or when a variance of the input isn't positive
largest_variance_change <- function(x, digits) {
  variances <- bend_variances(x)
  if (is.null(variances) || !changed(variances$relative)) {
    return(NULL)
  }

  at <- first_largest(abs(variances$relative))
  sprintf(
    "%s  [%s], %s",
    format_change(variances$before[at], variances$after[at], digits),
    rownames(variances)[at],
    format_percent(variances$relative[at], digits, flag = "+")
  )
}

# whether a relative change, or that of a correlation, is more than rounding
# error; the same limit as bend_stalled()
changed <- function(change) {
  any(changed_each(change))
}

changed_each <- function(change) {
  abs(change) > 64 * .Machine$double.eps
}

# the number of missing (or fixed) elements, counting each pair of traits once
count_missing <- function(missing) {
  if (is.null(missing)) {
    return(0L)
  }

  sum(missing & upper.tri(missing))
}

# "4 decimals" or "4 significant digits"; `digits` of `bend_control()`, not the
# significant digits that are printed
rounding_label <- function(digits, rounding) {
  unit <- if (identical(rounding, "significant")) {
    "significant digit"
  } else {
    "decimal"
  }
  paste0(digits, " ", unit, if (digits == 1L) "" else "s")
}

# the status line of `print()` and `summary()`; `positive_definite` uses the
# rule of `bend()`, so the status always agrees with its warnings
bend_status <- function(converged, positive_definite, iterations) {
  status <- if (converged) {
    "Positive-definite"
  } else if (positive_definite) {
    # the condition number is still above `max_condition`
    "Positive-definite but not converged"
  } else {
    "Not positive-definite"
  }

  n <- format_whole(iterations)
  cli::format_inline("{status} after {n} {cli::qty(iterations)}iteration{?s}")
}
