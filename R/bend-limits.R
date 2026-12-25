# Capping correlations with `bend_control(max_correlation = )`

# a function that caps `x` after iteration `iteration`, 0 for the input
cap_caller <- function(max_correlation, fixed, start, call) {
  if (is.null(max_correlation)) {
    return(\(x, iteration) x)
  }

  function(x, iteration) {
    x <- cap_correlation(x, max_correlation, fixed$elements)
    check_fixed_correlation(x, fixed, max_correlation, start, iteration, call)
    x
  }
}

check_positive_variances <- function(mat, type, call) {
  if (identical(type, "V") && any(diag(mat) <= 0)) {
    cli::cli_abort(
      c(
        "Can't cap correlations with {.arg max_correlation} when a variance isn't positive.",
        "i" = "The diagonal of {.arg mat} must be positive."
      ),
      call = call
    )
  }
  invisible(NULL)
}

# cap the absolute (implied) correlations at `max_correlation`, keeping the
# sign; the diagonal and fixed elements are never changed
cap_correlation <- function(x, max_correlation, fixed) {
  limit <- correlation_limit(x, max_correlation)
  out <- pmin(pmax(x, -limit), limit)
  if (!is.null(fixed)) {
    out[fixed] <- x[fixed]
  }
  out
}

# the largest absolute value of each element allowed by `max_correlation`
correlation_limit <- function(x, max_correlation) {
  sd <- sqrt(pmax(diag(x), 0))
  limit <- max_correlation * outer(sd, sd)
  diag(limit) <- Inf
  limit
}

# fixed elements can't be capped, so their implied correlation must stay
# within the limit: in the input (`iteration` 0) and after every iteration,
# as bending can change the variances
check_fixed_correlation <- function(
  x,
  fixed,
  max_correlation,
  start,
  iteration,
  call
) {
  if (is.null(fixed$elements)) {
    return(invisible(NULL))
  }

  # tolerate rounding errors at the limit
  tolerance <- 1 + sqrt(.Machine$double.eps)
  over <- abs(x) > correlation_limit(x, max_correlation) * tolerance
  conflict <- upper.tri(x) & fixed$elements & over

  if (!any(conflict)) {
    return(invisible(NULL))
  }

  where <- which(conflict, arr.ind = TRUE)
  elements <- element_labels(start, where)
  n <- length(elements)

  problem <- if (iteration == 0L) {
    "{cli::qty(n)}Element{?s} {elements} {?has/have} a {fixed$by} of 0 and an absolute correlation above {max_correlation} in the input."
  } else {
    "{cli::qty(n)}Element{?s} {elements} {?has/have} a {fixed$by} of 0, and {?its/their} absolute correlation went above {max_correlation} after iteration {iteration} because bending changed the variances."
  }

  cli::cli_abort(
    c(
      "Can't cap fixed elements at {.code max_correlation = {max_correlation}}.",
      "x" = problem,
      "i" = "Increase {.arg max_correlation} in {.fn bend_control}, or give {cli::qty(n)}{?this element/these elements} a positive {fixed$by}."
    ),
    call = call
  )
}
