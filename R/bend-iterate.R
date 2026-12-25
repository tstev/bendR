# The iterations of bend(). They go from `start`, the input with its missing
# elements filled, to a matrix that is done; see bend_done().
#
# Two matrices are kept. `current` is at full precision, and the next step
# starts from it. `result` is what bend() returns, checks and traces, a rounded
# copy with `bend_control(digits = )`. Rounding `current` itself would throw away
# every step smaller than half a unit of the last digit, and weighted bending
# takes many such steps.
iterate_bend <- function(
  start,
  missing,
  type,
  method,
  weights,
  control,
  call
) {
  # the methods are told which elements were filled
  was_missing <- missing %||% is.na(start)

  weights_state <- call_weights_init(weights, start, type, was_missing)
  # with the default update the state is the multipliers; with a custom
  # `update()` they aren't known
  multipliers <- if (is.null(weights$update)) weights_state
  check_method_weights(method, weights, start, multipliers, call)
  if (!is.null(control$max_correlation)) {
    check_positive_variances(
      start,
      "Can't cap correlations with {.arg max_correlation} when a variance isn't positive.",
      call = call
    )
  }
  state <- call_init(method, start, type, was_missing)

  fixed <- find_fixed(method, state, multipliers, start)
  cap <- cap_caller(control$max_correlation, fixed, start, call)
  step <- step_caller(method)
  update <- update_caller(weights)
  trace_row <- trace_row_caller(start, missing, multipliers)

  # the input is capped too, so that the result meets the limit even without
  # iterations
  current <- cap(start, 0L)
  result <- round_matrix(current, control$digits, control$rounding)
  ev <- eigenvalues(result)
  # the eigenvalues of the input, before capping and rounding
  unchanged <- is.null(control$max_correlation) && is.null(control$digits)
  ev_before <- if (unchanged) ev else eigenvalues(start)

  iterations <- 0L
  stalled <- FALSE
  method_done <- TRUE
  # a list that grows, because most runs need far fewer than `max_iter` rows
  trace <- if (control$trace) list(trace_row(0L, result, ev, 0))

  if (!bend_done(ev, control, method_done)) {
    inform_fixed(count_missing(fixed$elements), fixed$by)
  }

  while (
    !stalled &&
      !bend_done(ev, control, method_done) &&
      iterations < control$max_iter
  ) {
    iterations <- iterations + 1L

    out <- step(current, type, state)
    state <- out[["state"]]
    method_done <- out[["done"]]

    nxt <- update(current, out[["target"]], weights_state)
    if (identical(type, "R")) {
      nxt <- rescale_correlation(nxt, iterations, method)
    }
    # guard against small asymmetries from floating point arithmetic
    nxt <- (nxt + t(nxt)) / 2
    nxt <- cap(nxt, iterations)

    max_change <- max(abs(nxt - current))
    current <- nxt
    result <- round_matrix(current, control$digits, control$rounding)
    ev <- eigenvalues(result)
    stalled <- bend_stalled(max_change, current)

    if (control$trace) {
      trace[[iterations + 1L]] <- trace_row(iterations, result, ev, max_change)
    }
  }

  dimnames(result) <- dimnames(start)
  list(
    result = result,
    # the result before rounding
    unrounded = current,
    ev = ev,
    ev_before = ev_before,
    iterations = iterations,
    stalled = stalled,
    method_done = method_done,
    multipliers = multipliers,
    fixed = fixed$elements,
    trace = if (control$trace) trace_table(trace)
  )
}

# The stopping rule -----------------------------------------------------------
#
# Bending stops when the result is done, when a step stalls, or after
# `control$max_iter` iterations. A bend method can ask for more with `done` in
# the result of its `step()`, for example to run to convergence. It can only add
# a condition, because a result that isn't positive-definite is never done.

# done: the (rounded) result is positive-definite and, with max_condition,
# well-conditioned, and the bend method says it is done (`method_done`)
bend_done <- function(ev, control, method_done = TRUE) {
  method_done &&
    is_pd_values(ev, control$tol) &&
    (is.null(control$max_condition) ||
      condition_number(ev) <= control$max_condition)
}

# stalled: a step no longer changes the matrix beyond rounding error, e.g. a
# positive-definite matrix whose condition number the method can't reduce
bend_stalled <- function(max_change, mat) {
  max_change <= 64 * .Machine$double.eps * max(abs(mat))
}

# a correlation matrix keeps its unit diagonal. After each update, bend()
# rescales it to D^-1/2 M D^-1/2, step 4 of Jorjani et al. (2003), which keeps
# a positive-definite matrix positive-definite. A matrix whose diagonal is
# already exactly 1 is returned as it is, which is what the rescaling would
# give, for example after the unit-diagonal targets of a projection method
rescale_correlation <- function(x, iteration, method) {
  d <- diag(x)
  if (all(d == 1)) {
    return(x)
  }

  if (!all(d > 0)) {
    cli::cli_abort(
      c(
        "Can't rescale the correlation matrix to a unit diagonal after iteration {iteration}.",
        "x" = "The smallest element of its diagonal is {format(min(d), digits = 4)}.",
        "i" = "The targets of a bend method for correlation matrices must have a positive diagonal."
      ),
      call = method$call
    )
  }

  stats::cov2cor(x)
}

# The trace -------------------------------------------------------------------

# a function that gives a row of the trace of `x`, whose eigenvalues `ev` are
# already known. Distances are those of the estimates, so filled elements are
# left out
trace_row_caller <- function(start, missing, multipliers) {
  known <- if (is.null(missing)) TRUE else !missing
  size <- sqrt(sum(start[known]^2))
  weighted_distance <- weighted_distance_fn(start, multipliers, missing)

  function(iteration, x, ev, max_change) {
    distance <- sqrt(sum((x - start)[known]^2))
    c(
      iteration,
      min(ev),
      condition_number(ev),
      max_change,
      distance,
      if (size > 0) distance / size else NA_real_,
      weighted_distance(x)
    )
  }
}

trace_table <- function(rows) {
  out <- as.data.frame(do.call(rbind, rows))
  names(out) <- c(
    "iteration",
    "min_eigenvalue",
    "condition",
    "max_change",
    "distance",
    "relative_distance",
    "weighted_distance"
  )
  out$iteration <- as.integer(out$iteration)
  out
}

# a function computing the distance from `mat` in units of each element's
# uncertainty, or NA when the multipliers aren't known
weighted_distance_fn <- function(mat, multipliers, missing = NULL) {
  if (is.null(multipliers)) {
    return(\(x) NA_real_)
  }

  w <- matrix(multipliers, nrow = nrow(mat), ncol = ncol(mat))
  free <- w > 0
  # filled elements have no estimate to be far from
  if (!is.null(missing)) {
    free <- free & !missing
  }

  function(x) {
    sqrt(sum((x - mat)[free]^2 / w[free]))
  }
}
