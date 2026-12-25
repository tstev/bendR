# The warning when bending stopped before the result converged, with the reason
# and what to try. `run` is the result of iterate_bend()
warn_not_converged <- function(
  run,
  method,
  weights,
  control,
  call
) {
  ev <- run$ev
  ev_min <- min(ev)
  # to tell whether rounding is what keeps the result from converging
  ev_unrounded <- if (!is.null(control$digits)) eigenvalues(run$unrounded)
  iterations <- run$iterations
  stalled <- run$stalled
  method_done <- run$method_done
  positive_definite <- is_pd_values(ev, control$tol)
  digits <- control$digits
  n_fixed <- count_missing(run$fixed)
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
      "The matrix no longer changes, so the convergence criterion of the bend method may be stricter than rounding errors allow. Loosen its tolerance, e.g. with a larger {.arg conv_tol}."
    },
    if (stalled && positive_definite && !result_done) {
      "The bend method doesn't lower the condition number any further. Use a bend method with a higher floor for the eigenvalues, e.g. a larger {.arg eps}, or a larger {.arg max_condition}."
    },
    if (stalled && ev_min <= 0 && !undone_by_rounding) {
      "The matrix no longer changes, so more iterations won't help. Try another bend method or other weights."
    },
    if (n_fixed > 0L && ev_min <= 0 && !undone_by_rounding) {
      "{n_fixed} element{?s} {?is/are} kept fixed, which can make a positive-definite result impossible."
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
    dominated_hint(run$multipliers)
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
    "The median multiplier is {format(ratio, digits = 2)} times the largest, so most elements barely move. One very large weight may dominate the scaling; see {.fn weights_hadamard}."
  )
}
