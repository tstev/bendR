#' Bend a matrix to positive-definiteness
#'
#' Turns a symmetric (co)variance or correlation matrix that isn't
#' positive-definite into one that is, changing it as little as possible.
#' Give `weights`, such as [weights_hadamard()], to let less reliable elements
#' change more. Use [summary.bend()] or [plot()][autoplot.bend()] to see how
#' much the matrix changed.
#'
#' [bend()] repeats a bend method until the matrix is positive-definite, or
#' until it reaches the maximum number of iterations. [bend_control()] sets
#' the limits, and can also ask for a well-conditioned result. A method such
#' as [method_higham()] can ask to go on until it has converged. Rounding can
#' undo a bend, so if you use the result with a limited number of digits, set
#' `bend_control(digits = )`.
#'
#' With `type = NULL`, a matrix with a unit diagonal and all values in
#' \[-1, 1\] is treated as a correlation matrix and anything else as a
#' (co)variance matrix. `bend()` says so when it detects a correlation matrix;
#' pass `type` to skip the message.
#'
#' Bending a (co)variance matrix can change the variances as well as the
#' correlations. [method_higham()] keeps the variances, and so does a multiplier
#' of 0 on the diagonal in [weights_hadamard()], or a standard error of 0 there
#' in [method_weighted_nearest()].
#' `vignette("covariance-or-correlation")` shows these and other ways to keep
#' them.
#'
#' @param mat A symmetric numeric matrix (covariance or correlation). It
#'   can have `NA` at missing off-diagonal elements if you choose a fill
#'   method with `fill`.
#' @param method A bend method, created by a `method_*()` function, such as
#'   [method_jorjani()] or [method_higham()], or by [new_bend_method()]. There
#'   is no default, because the methods suit different matrices.
#'   `vignette("bendR")` compares them.
#' @param weights A weight method that decides how far each element moves
#'   towards the target in each iteration: [weights_none()] (the default,
#'   unweighted bending), [weights_hadamard()] or one created by
#'   [new_weight_method()]. See [weights_hadamard()] for how the multipliers
#'   work.
#' @param fill A fill method that proposes a value for each missing element
#'   (`NA`) of `mat` before bending: [fill_none()] (the default, which
#'   doesn't accept missing elements), [fill_trio()], [fill_mean()],
#'   [fill_value()] or one created by [new_fill_method()]. See "Missing
#'   elements".
#' @param type `"V"` for a (co)variance matrix or `"R"` for a correlation
#'   matrix, which keeps its unit diagonal. With `"R"`, estimates outside
#'   \[-1, 1\] are allowed and bent back into range with a warning; with
#'   `NULL` (the default), the type is detected.
#' @param control Iteration settings, created by [bend_control()].
#'
#' @return An object of class `bend`: a list with
#'   * `result`: the bent matrix (also available with `as.matrix()`), rounded
#'     if `bend_control(digits = )` is set.
#'   * `input`: the input matrix, `mat`, as given.
#'   * `missing`: a logical matrix that is `TRUE` at the missing elements of
#'     `mat`, or `NULL` when it has none.
#'   * `fixed`: a logical matrix that is `TRUE` at the off-diagonal elements
#'     that bending didn't change, because they have a multiplier of 0, or a
#'     standard error of 0 in [method_weighted_nearest()]. `NULL` when there
#'     are none, or when the multipliers are unknown (with a custom
#'     `update()`).
#'   * `filled`: `mat` with its missing elements filled by the fill method,
#'     the matrix that bending started from, or `NULL` when `mat` has no
#'     missing elements.
#'   * `iterations`: the number of iterations performed.
#'   * `positive_definite`: whether all eigenvalues of `result` are above
#'     `bend_control(tol = )`, the rule of [is_pd()].
#'   * `converged`: whether `result` is positive-definite and, with
#'     `max_condition`, has a condition number of at most that limit. A bend
#'     method that runs to convergence, such as [method_higham()], must also
#'     have converged. Without `max_condition` or such a method it equals
#'     `positive_definite`; see [bend_control()].
#'   * `type`: the matrix type used, `"V"` or `"R"`.
#'   * `method`, `weights`, `fill`: the calls that created the bend, weight
#'     and fill methods, such as `method_jorjani()`.
#'   * `control`: the settings used, from [bend_control()]. With `digits`, its
#'     `rounding` is the one that was used, also when you left the choice to
#'     `bend()`.
#'   * `eigenvalues`: a list with `before` and `after`, the eigenvalues of `mat`
#'     (or of `filled` when `mat` has missing elements) and of `result`.
#'     `before` is taken before capping with `bend_control(max_correlation = )`
#'     and rounding with `bend_control(digits = )`.
#'   * `trace`: unless `bend_control(trace = FALSE)`, a data frame with one row
#'     per iteration; see "Iteration trace". `NULL` otherwise.
#'
#' @section Missing elements:
#'
#' By default `bend()` stops when `mat` has `NA`. With a fill method in
#' `fill`, it fills the missing elements once, before the first iteration,
#' and then bends the filled values like any other element.
#' [weights_hadamard()] lets you choose how freely they move, and
#' [fill_missing()] describes the fill methods.
#'
#' ```{r child = "man/rmd/filled-assumption.Rmd"}
#' ```
#'
#' The result keeps the stages apart. `input` is the matrix as given,
#' `filled` the matrix after filling and `result` the bent matrix, with
#' `missing` marking the filled elements. The distances of the iteration
#' trace and of [summary.bend()] are measured from `filled` over the known
#' elements only, so they say how far the estimates moved.
#'
#' @section Iteration trace:
#'
#' Unless `bend_control(trace = FALSE)`, the result has a `trace` data frame
#' with one row per iteration (iteration 0 is the input, after capping with
#' `bend_control(max_correlation = )`) and the columns
#'
#' * `iteration`: the iteration number.
#' * `min_eigenvalue`: the smallest eigenvalue. It is negative until the
#'   matrix is positive-definite, and shows how far it is from that.
#' * `condition`: the condition number, the largest eigenvalue divided by the
#'   smallest. It is `NA` until the matrix is positive-definite. See
#'   `vignette("condition-number")` for why it matters.
#' * `max_change`: the largest absolute change of any element in that
#'   iteration.
#' * `distance`: the total change from `mat` so far, 0 at the start, as the
#'   Frobenius norm of the difference. Filled elements are left out of this
#'   and the next two columns; see "Missing elements".
#' * `relative_distance`: `distance` as a fraction of the Frobenius norm of
#'   `mat`. It is unit-free, so it can be compared across matrices. A value
#'   of 0.02 means the matrix changed by 2%.
#' * `weighted_distance`: like `distance`, but a change in a reliable element
#'   counts more than the same change in an unreliable one; see "Weighted
#'   distance". Without weights it equals `distance`.
#'
#' [summary.bend()] reports the distances for the final result.
#'
#' With `bend_control(digits = )` the rows describe the rounded matrix, which
#' `bend()` checks and returns. Only `max_change` is that of the matrix at full
#' precision, from which the iterations continue.
#'
#' @section Weighted distance:
#'
#' `weighted_distance` is \eqn{\sqrt{\sum (m_{ij} - a_{ij})^2 / w_{ij}}},
#' where \eqn{m} is the current matrix, \eqn{a} is `mat` and \eqn{w} the
#' multipliers of the weight method. The multipliers are proportional to the
#' sampling variance of each element (\eqn{1 / n} for record counts,
#' \eqn{se^2} for standard errors; see [weights_hadamard()]), so dividing the
#' squared changes by them is inverse-variance weighting. Elements with a
#' multiplier of 0 are fixed and left out.
#'
#' The multipliers are only known up to a constant, for example after
#' `scale = TRUE`, so compare weighted distances within one weighting, not
#' across weightings. With a custom `update()` the multipliers aren't known,
#' and `weighted_distance` is `NA`.
#'
#' @section Conditions:
#'
#' This section is for code that handles the messages and warnings of
#' `bend()`. It signals:
#'
#' * a message of class `bendR_message_type` when it detects a correlation
#'   matrix;
#' * a message of class `bendR_message_filled` when it fills missing
#'   elements;
#' * a message of class `bendR_message_fixed` when elements won't move because
#'   their multiplier or standard error is 0;
#' * a warning of class `bendR_warning_out_of_range` when a correlation
#'   matrix has estimates outside \[-1, 1\];
#' * a warning of class `bendR_warning_not_converged` when it hasn't
#'   converged, and, more specifically, `bendR_warning_stalled` when a step no
#'   longer changes the matrix or `bendR_warning_max_iter` when it reached
#'   `bend_control(max_iter = )`.
#'
#' @family bending functions
#' @seealso [is_pd()] to check a matrix, [summary.bend()] for how much bending
#'   changed it, [bend_sensitivity()] for how much the result depends on
#'   the methods you chose, [fill_missing()] for matrices with missing
#'   elements, `vignette("bendR")` for a worked example, and
#'   [bendR-extending] to write your own bend or weight method.
#'
#' @examples
#' # Unweighted bending
#' bend(V, method_jorjani())
#'
#' # Weighted bending with the number of records behind each element
#' fit <- bend(V, method_jorjani(), weights = weights_hadamard(n = W))
#' fit
#' as.matrix(fit)
#' summary(fit)
#'
#' # Schaeffer's method on a correlation matrix
#' bend(RG, method = method_schaeffer())
#'
#' # The iteration trace
#' fit <- bend(V, method_jorjani(), weights = weights_hadamard(n = W))
#' head(fit$trace)
#'
#' # A matrix with a missing element: choose how to fill it
#' RG_gaps <- RG
#' RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA
#' fit <- bend(RG_gaps, method_jorjani(), fill = fill_mean())
#' fit$filled["MAS", "MY305"]
#' fit$result["MAS", "MY305"]
#'
#' # Plot the input and the result side by side, and the change
#' if (rlang::is_installed("ggplot2")) {
#'   fit <- bend(V, method_jorjani())
#'   plot(fit)
#'   plot(fit, type = "difference")
#' }
#'
#' @export
bend <- function(
  mat,
  method,
  weights = weights_none(),
  fill = fill_none(),
  type = NULL,
  control = bend_control()
) {
  input <- mat
  check_partial_matrix(mat)
  if (missing(method)) {
    abort_no_method()
  }
  check_inherits(method, "bendR_method", "a bend method")
  check_inherits(weights, "bendR_weights", "a weight method")
  check_inherits(fill, "bendR_fill", "a fill method")
  check_inherits(control, "bendR_control", "a `bend_control()` object")

  type <- resolve_type(mat, type, rlang::current_env())

  if (!type %in% method$supports) {
    cli::cli_abort(
      c(
        "{.arg method}, {.code {call_label(method$call)}}, doesn't support matrix type {.val {type}}.",
        "i" = "Supported types: {.val {method$supports}}."
      )
    )
  }

  call <- rlang::current_env()

  # bending starts from the filled matrix; `input` keeps the missing elements
  fill_out <- fill_input(mat, type, fill, call)
  missing <- fill_out$missing
  filled <- fill_out$filled
  if (!is.null(filled)) {
    mat <- filled
  }

  # the labels are only needed in error messages, and formatting them with cli
  # takes most of the time of a call on a small matrix (18.5 ms of a call on a
  # 10 x 10 matrix, against 0.40 ms without). The arguments that use them are
  # only evaluated when an error occurs, so they are built on first use.
  delayedAssign("labels", plugin_labels())

  # the methods are told which elements were filled; none without `NA`
  was_missing <- if (is.null(missing)) is.na(mat) else missing

  weights_state <- call_weights_init(
    weights,
    mat,
    type,
    was_missing,
    labels,
    weights$call
  )
  # with the default update the state is the multipliers; with a custom
  # `update()` they aren't known
  multipliers <- if (is.null(weights$update)) weights_state
  check_method_weights(method, weights, mat, multipliers, call)

  max_correlation <- control$max_correlation
  if (!is.null(max_correlation)) {
    check_positive_variances(mat, type, call)
  }

  state <- call_init(method, mat, type, was_missing, labels, method$call)

  # the elements that won't move, by their multipliers or by the method itself.
  # They are reported in the result, and never capped
  fixed_by <- if (is.null(method$fixed)) "multiplier" else "standard error"
  fixed <- if (is.null(method$fixed)) {
    fixed_elements(multipliers == 0, mat)
  } else {
    fixed_elements(method$fixed(state), mat)
  }

  eigenvalues <- function(x) {
    eigen(x, symmetric = TRUE, only.values = TRUE)$values
  }

  weighted_distance <- weighted_distance_fn(mat, multipliers, missing)
  # distances are those of the estimates: filled elements are left out
  known_change <- function(x) {
    delta <- x - mat
    if (!is.null(missing)) {
      delta[missing] <- 0
    }
    delta
  }
  mat_norm <- sqrt(sum((if (is.null(missing)) mat else mat[!missing])^2))

  # a row of the trace; the eigenvalues `ev` of `x` are already known
  trace_row <- function(iteration, x, ev, max_change) {
    distance <- sqrt(sum(known_change(x)^2))
    c(
      iteration,
      min(ev),
      condition_number(ev),
      max_change,
      distance,
      if (mat_norm > 0) distance / mat_norm else NA_real_,
      weighted_distance(x)
    )
  }

  # with `digits`, the matrix as it will be returned: a rounded copy. It is
  # what is checked and traced, while the iterations go on from `current` at
  # full precision. Rounding `current` itself would throw away every step
  # smaller than half a unit of the last digit, and weighted bending takes
  # many such steps.
  digits <- control$digits
  if (!is.null(digits) && is.null(control$rounding)) {
    # the elements of a correlation matrix are on one scale; those of a
    # (co)variance matrix follow the units of the traits
    control$rounding <- if (identical(type, "R")) "decimals" else "significant"
    check_digits(digits, control$rounding, call = call)
  }
  rounded <- if (is.null(digits)) {
    identity
  } else if (identical(control$rounding, "significant")) {
    \(x) signif(x, digits)
  } else {
    \(x) round(x, digits)
  }

  # the input is capped before the first iteration, so the result always
  # satisfies the limit, even without iterating
  current <- cap_correlation(mat, max_correlation, fixed)
  check_fixed_correlation(
    current,
    fixed,
    fixed_by,
    max_correlation,
    mat,
    0L,
    call
  )
  iterations <- 0L
  stalled <- FALSE
  result <- rounded(current)
  ev <- eigenvalues(result)
  # the eigenvalues of the input, before capping and rounding
  ev_before <- if (is.null(max_correlation) && is.null(digits)) {
    ev
  } else {
    eigenvalues(mat)
  }

  # one row per iteration, added as bending goes: most runs need far fewer
  # than `max_iter` rows
  steps <- NULL
  if (control$trace) {
    steps <- list(trace_row(0L, result, ev, 0))
  }

  # the methods' functions, called in every iteration
  step <- step_caller(method, labels)
  update <- update_caller(weights, labels)

  # whether the bend method says it is done; a method that doesn't say so is
  # done as soon as the result is, and so is the input before any step
  method_done <- TRUE

  if (!bend_done(ev, control, method_done)) {
    inform_fixed(count_missing(fixed), fixed_by)
  }

  # the stopping rule: see bend_done() and bend_stalled()
  while (
    !bend_done(ev, control, method_done) && iterations < control$max_iter
  ) {
    out <- step(current, type, state)
    state <- out[["state"]]
    method_done <- out[["done"]]
    nxt <- update(current, out[["target"]], weights_state)
    if (identical(type, "R")) {
      nxt <- rescale_correlation(nxt, iterations + 1L, method)
    }
    # guard against small asymmetries from floating point arithmetic
    nxt <- (nxt + t(nxt)) / 2
    nxt <- cap_correlation(nxt, max_correlation, fixed)

    iterations <- iterations + 1L
    check_fixed_correlation(
      nxt,
      fixed,
      fixed_by,
      max_correlation,
      mat,
      iterations,
      call
    )
    max_change <- max(abs(nxt - current))
    current <- nxt
    result <- rounded(current)
    ev <- eigenvalues(result)

    if (control$trace) {
      steps[[iterations + 1L]] <- trace_row(iterations, result, ev, max_change)
    }

    if (bend_stalled(max_change, current)) {
      stalled <- TRUE
      break
    }
  }

  converged <- bend_done(ev, control, method_done)
  if (!converged) {
    warn_not_converged(
      ev,
      # to tell whether rounding is what keeps the result from converging
      if (!is.null(digits)) eigenvalues(current),
      iterations,
      stalled,
      method_done,
      multipliers,
      method,
      weights,
      control,
      call
    )
  }

  dimnames(result) <- dimnames(mat)

  if (control$trace) {
    steps <- as.data.frame(do.call(rbind, steps))
    names(steps) <- c(
      "iteration",
      "min_eigenvalue",
      "condition",
      "max_change",
      "distance",
      "relative_distance",
      "weighted_distance"
    )
    steps$iteration <- as.integer(steps$iteration)
  }

  structure(
    list(
      result = result,
      input = input,
      missing = missing,
      fixed = fixed,
      filled = filled,
      iterations = iterations,
      positive_definite = is_pd_values(ev, control$tol),
      converged = converged,
      type = type,
      method = method$call,
      weights = weights$call,
      fill = fill$call,
      control = control,
      eigenvalues = list(before = ev_before, after = ev),
      trace = steps
    ),
    class = "bend"
  )
}

#' @export
as.matrix.bend <- function(x, ...) {
  x$result
}

# cap the absolute (implied) correlations at `max_correlation`, keeping the
# sign; the diagonal and fixed elements are never changed
cap_correlation <- function(x, max_correlation, fixed = NULL) {
  if (is.null(max_correlation)) {
    return(x)
  }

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

# a bend method with `weights = "none"` only works when the update moves every
# element fully to the target. That is the default update with every
# off-diagonal multiplier 1, as with weights_none(). The effect is checked,
# not the weight method, so equivalent weights pass
check_method_weights <- function(method, weights, mat, multipliers, call) {
  if (identical(method$weights, "any")) {
    return(invisible(NULL))
  }

  full <- !is.null(multipliers) &&
    all(
      matrix(multipliers, nrow = nrow(mat), ncol = ncol(mat))[
        row(mat) != col(mat)
      ] ==
        1
    )
  if (full) {
    return(invisible(NULL))
  }

  problem <- if (is.null(multipliers)) {
    "{.code {call_label(weights$call)}} has its own {.fn update}."
  } else {
    "{.code {call_label(weights$call)}} moves some elements only part of the way to the target."
  }

  cli::cli_abort(
    c(
      "{.arg method}, {.code {call_label(method$call)}}, only works with {.code weights = weights_none()}.",
      "x" = problem,
      "i" = "The bend method needs every element to move fully to its target in each iteration."
    ),
    call = call
  )
}

# the off-diagonal elements that are fixed, as a matrix, or NULL when there are
# none. `fixed` is empty when the multipliers aren't known, with a custom
# `update()`
fixed_elements <- function(fixed, mat) {
  if (length(fixed) == 0L) {
    return(NULL)
  }

  fixed <- matrix(fixed, nrow = nrow(mat), ncol = ncol(mat))
  diag(fixed) <- FALSE
  if (!any(fixed)) {
    return(NULL)
  }
  fixed
}

# say that elements won't move: a multiplier or standard error of 0 can be a
# choice, but often comes from rounding. `n` has the number of fixed elements,
# with names when `bend_sensitivity()` reports several weights or methods (`arg`)
# at once. `fixed_by` is what is 0.
inform_fixed <- function(n, fixed_by, arg = NULL) {
  n <- n[n > 0L]
  if (length(n) == 0L) {
    return(invisible(NULL))
  }

  lines <- vapply(
    seq_along(n),
    function(i) {
      with <- if (!is.null(names(n))) {
        cli::format_inline(" with {arg} {.val {names(n)[i]}}")
      }
      cli::format_inline(
        "{n[i]} element{?s} won't move{with}, because {cli::qty(n[i])}{?its/their} {fixed_by} is 0."
      )
    },
    character(1)
  )
  cli::cli_inform(
    c(
      rlang::set_names(gsub("([{}])", "\\1\\1", lines), rep("", length(lines))),
      "i" = "A small value instead of 0 is usually better, because the other elements now take all the change.",
      "i" = "For standard errors rounded to two decimals, use {.code pmax(se, 0.005)}."
    ),
    class = "bendR_message_fixed"
  )
}

# fixed elements can't be capped, so their implied correlation must stay
# within the limit: in the input (`iteration` 0) and after every iteration,
# as bending can change the variances
check_fixed_correlation <- function(
  x,
  fixed,
  fixed_by,
  max_correlation,
  mat,
  iteration,
  call
) {
  if (is.null(fixed) || is.null(max_correlation)) {
    return(invisible(NULL))
  }

  # tolerate rounding errors at the limit
  tolerance <- 1 + sqrt(.Machine$double.eps)
  over <- abs(x) > correlation_limit(x, max_correlation) * tolerance
  conflict <- upper.tri(x) & fixed & over

  if (!any(conflict)) {
    return(invisible(NULL))
  }

  where <- which(conflict, arr.ind = TRUE)
  elements <- sprintf(
    "[%s, %s]",
    element_label(rownames(mat), where[, 1]),
    element_label(colnames(mat), where[, 2])
  )
  n <- length(elements)

  problem <- if (iteration == 0L) {
    "{cli::qty(n)}Element{?s} {elements} {?has/have} a {fixed_by} of 0 and an absolute correlation above {max_correlation} in the input."
  } else {
    "{cli::qty(n)}Element{?s} {elements} {?has/have} a {fixed_by} of 0, and {?its/their} absolute correlation went above {max_correlation} after iteration {iteration} because bending changed the variances."
  }

  cli::cli_abort(
    c(
      "Can't cap fixed elements at {.code max_correlation = {max_correlation}}.",
      "x" = problem,
      "i" = "Increase {.arg max_correlation} in {.fn bend_control}, or give {cli::qty(n)}{?this element/these elements} a positive {fixed_by}."
    ),
    call = call
  )
}

# warn that bending stopped changing the matrix before it converged. `ev` are
# the eigenvalues of the result; `ev_unrounded` those of the matrix at full
# precision when the result is rounded (`digits`), and `NULL` otherwise
warn_not_converged <- function(
  ev,
  ev_unrounded,
  iterations,
  stalled,
  method_done,
  multipliers,
  method,
  weights,
  control,
  call
) {
  ev_min <- min(ev)
  positive_definite <- is_pd_values(ev, control$tol)
  digits <- control$digits
  # positive-definite until it is rounded
  undone_by_rounding <- !positive_definite &&
    !is.null(ev_unrounded) &&
    is_pd_values(ev_unrounded, control$tol)
  methods <- cli::format_inline(
    "{.code {call_label(method$call)}} and {.code {call_label(weights$call)}}"
  )

  problem <- if (stalled) {
    "Bending with {methods} stalled at iteration {iterations} before converging."
  } else {
    "Bending with {methods} didn't converge in {iterations} iteration{?s}."
  }

  # positive-definite, and well-conditioned with max_condition
  result_done <- bend_done(ev, control)

  reason <- if (result_done && !method_done) {
    "The result is positive-definite, but the bend method hasn't reached its own convergence criterion."
  } else if (positive_definite) {
    cli::format_inline(
      "The condition number of the result, {format_condition(condition_number(ev))}, is above {.code max_condition = {control$max_condition}}."
    )
  } else if (undone_by_rounding) {
    cli::format_inline(
      "The matrix is positive-definite, but not when rounded to {rounding_label(digits, control$rounding)}: its smallest eigenvalue is then {format(ev_min, digits = 4)}, and {format(min(ev_unrounded), digits = 4)} before rounding."
    )
  } else if (ev_min > 0) {
    cli::format_inline(
      "The smallest eigenvalue of the result, {format(ev_min, digits = 4)}, is positive but not above {.code tol = {format(control$tol, digits = 4)}}."
    )
  } else {
    cli::format_inline(
      "The result isn't positive-definite: its smallest eigenvalue is {format(ev_min, digits = 4)}."
    )
  }

  hints <- c(
    character(),
    if (!stalled) {
      "Increase {.arg max_iter} in {.fn bend_control}."
    },
    if (stalled && result_done && !method_done) {
      "The matrix no longer changes, so the convergence criterion of the bend method may be stricter than rounding errors allow. Loosen its tolerance."
    },
    if (stalled && positive_definite && !result_done) {
      "The bend method doesn't lower the condition number any further. Use a bend method with a higher floor for the eigenvalues, or a larger {.arg max_condition}."
    },
    if (undone_by_rounding) {
      rounding_hint(digits, control$rounding, max(ev_unrounded))
    },
    if (!positive_definite && ev_min > 0 && !undone_by_rounding) {
      "Lower {.arg tol} in {.fn bend_control} if eigenvalues this small are acceptable."
    },
    if (!is.null(control$max_correlation)) {
      "Capping at {.code max_correlation = {control$max_correlation}} may undo the bending steps."
    },
    dominated_hint(multipliers)
  )
  names(hints) <- rep("i", length(hints))

  cli::cli_warn(
    c(problem, "x" = reason, hints),
    class = c(
      if (stalled) "bendR_warning_stalled" else "bendR_warning_max_iter",
      "bendR_warning_not_converged"
    ),
    call = call
  )
}

# a hint for when rounding undoes the bend: the floor under the eigenvalues
# that fits the digits. Decimals change every element by the same absolute
# amount, so the floor is absolute; significant digits change it by the same
# relative amount, so the floor follows the largest eigenvalue, `ev_max`
rounding_hint <- function(digits, rounding, ev_max) {
  label <- rounding_label(digits, rounding)

  if (identical(rounding, "significant")) {
    # the rule of thumb is `eps` of 10^-digits, but a floor just at that
    # value can fail narrowly, so suggest a few times more
    eps <- 10^(1 - digits)
    unit <- format(eps, scientific = FALSE)
    floor <- format(signif(eps * ev_max, 2), scientific = FALSE)
    cli::format_inline(
      "Increase {.arg digits} in {.fn bend_control}, or use a bend method with a higher floor for the eigenvalues: about {floor} or more for {label}, {unit} times the largest eigenvalue, as with {.code method_scaled_clip(eps = {unit})}."
    )
  } else {
    unit <- format(10^-digits, scientific = FALSE)
    cli::format_inline(
      "Increase {.arg digits} in {.fn bend_control}, or use a bend method with a higher floor for the eigenvalues: about {unit} or more for {label}."
    )
  }
}

# a hint for when most multipliers are tiny compared to the largest, e.g.
# when one outlying standard error dominates the scaling, so that most
# elements barely move
dominated_hint <- function(multipliers) {
  free <- multipliers[multipliers > 0]
  if (!is.matrix(multipliers) || length(free) == 0L) {
    return(NULL)
  }

  ratio <- stats::median(free) / max(free)
  if (ratio >= 0.01) {
    return(NULL)
  }

  cli::format_inline(
    "The median multiplier is {format(ratio, digits = 2)} times the largest, so most elements barely move. An outlying weight may dominate the scaling; see {.fn weights_hadamard}."
  )
}

# The stopping rule of bend(), kept in one place. Bending stops when the
# result is done, when a step stalls, or after `control$max_iter` iterations.
# A bend method can ask for more with `done` in the result of its `step()`,
# for example to run to convergence. It can only add a condition, because a
# result that isn't positive-definite is never done.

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

# largest / smallest eigenvalue; NA when the matrix isn't positive-definite
condition_number <- function(values) {
  ev_min <- min(values)
  if (ev_min <= 0) {
    return(NA_real_)
  }
  max(values) / ev_min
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
