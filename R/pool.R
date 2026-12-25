#' Pool the estimates of separate analyses
#'
#' This function is experimental. Its arguments may still change.
#'
#' Large covariance matrices are often estimated in parts, for example as all
#' bivariate analyses. `pool()` combines the estimates of those analyses into
#' one positive-definite matrix per component. A component is a source of
#' variation, such as line and plot, or genetic and residual.
#'
#' The rows of the matrices are matched by name. A row has the name of its
#' trait, unless the component has several effects per trait; see
#' [pool_component()].
#'
#' Two rows that are never in the same analysis have a covariance that the
#' estimates say nothing about. `pool()` warns about them, and marks them in
#' `never_together`.
#'
#' @param parts A list with one element per analysis. Each is a named list with
#'   one covariance matrix per component, such as `list(G = , E = )`. The
#'   matrices need row and column names.
#' @param method A pool method, [pool_canonical()] or [pool_likelihood()].
#' @param weights A numeric vector with a positive weight for each analysis,
#'   such as the number of records. With `NULL` (the default) all analyses
#'   weigh the same.
#'
#' @return An object of class `pool`: a list with
#'   * `result`: a list with the pooled matrix of each component.
#'   * `average`: a list with the weighted average of the estimates, before the
#'     method made them positive-definite.
#'   * `never_together`: a list with a logical matrix per component, `TRUE` for
#'     two rows that are never in the same analysis.
#'   * `converged`: whether the method converged.
#'   * `iterations`: the number of iterations, or `NA` for a method without
#'     iterations.
#'   * `n_parts`: the number of analyses.
#'   * `weights`: the weights, as given.
#'   * `method`: the call that created the method.
#'
#' @family pooling functions
#'
#' @examples
#' # three bivariate analyses of the traits a, b and c
#' part <- function(a, b, g, e) {
#'   names <- list(c(a, b), c(a, b))
#'   list(
#'     G = matrix(c(0.4, g, g, 0.4), 2, dimnames = names),
#'     E = matrix(c(0.6, e, e, 0.6), 2, dimnames = names)
#'   )
#' }
#' parts <- list(
#'   part("a", "b", 0.36, 0.1),
#'   part("a", "c", 0.08, 0.2),
#'   part("b", "c", 0.32, 0.1)
#' )
#'
#' fit <- pool(parts, pool_canonical())
#' fit
#' fit$result$G
#'
#' # records in groups of 3, such as 3 plots of a line
#' pool(
#'   parts,
#'   pool_likelihood(G = matrix(1, 3, 3), E = diag(3)),
#'   weights = c(1200, 800, 300)
#' )
#'
#' @export
pool <- function(parts, method, weights = NULL) {
  call <- rlang::current_env()
  if (missing(method)) {
    cli::cli_abort(
      c(
        "{.arg method} must be supplied.",
        "i" = "Choose a pool method: {.fn pool_canonical} or {.fn pool_likelihood}."
      )
    )
  }
  check_inherits(method, "bendR_pool_method", "a pool method")
  check_parts(parts, call)
  check_pool_weights(weights, length(parts), call)

  w <- weights %||% rep(1, length(parts))
  w <- w / mean(w)
  rows <- pool_rows(parts, method$components, call)
  average <- pool_average(parts, w, rows)
  never <- lapply(average, is.na)
  warn_never_together(never, call)

  # work with a variance of 1 per trait, so that the units don't matter
  scales <- pool_scales(average, rows, call)
  scaled <- function(x, power) {
    Map(
      \(m, s) m * tcrossprod(s[rownames(m)]^power),
      x,
      scales[names(x)]
    )
  }
  start <- lapply(scaled(average, -1), \(x) {
    x[is.na(x)] <- 0
    x
  })
  out <- method$compute(lapply(parts, scaled, -1), w, start, rows, call)

  if (!out$converged) {
    cli::cli_warn(
      c(
        "Pooling hasn't converged after {out$iterations} iteration{?s}.",
        "i" = "The result is positive-definite, but may not be the best fit."
      ),
      class = "bendR_warning_not_converged"
    )
  }

  structure(
    list(
      result = scaled(out$result, 1),
      average = average,
      never_together = never,
      converged = out$converged,
      iterations = out$iterations,
      n_parts = length(parts),
      weights = weights,
      method = method$call
    ),
    class = "pool"
  )
}

#' @export
print.pool <- function(x, digits = 3, ...) {
  smallest <- function(m) {
    if (anyNA(m)) NA else min(eigen(m, TRUE, only.values = TRUE)$values)
  }
  components <- names(x$result)
  n_never <- sum(vapply(x$never_together, sum, numeric(1))) / 2
  eigenvalues <- Map(
    \(before, after) {
      after <- smallest(after)
      before <- smallest(before)
      format_change(if (is.na(before)) after else before, after, digits)
    },
    x$average,
    x$result
  )
  names(eigenvalues) <- paste("Smallest eigenvalue of", components)

  cat_cli({
    cli::cli_text(
      "{.cls {class(x)}} {length(components)} component{?s} from {x$n_parts} analys{?is/es}"
    )
    if (x$converged) {
      cli::cli_alert_success("Positive-definite")
    } else {
      cli::cli_alert_danger("{.strong Not converged}")
    }
    cli_fields(c(
      list(
        "Method" = call_link(x$method),
        "Weights" = if (is.null(x$weights)) "equal" else "one per analysis",
        "Iterations" = if (!is.na(x$iterations)) format_whole(x$iterations),
        "Never together" = if (n_never > 0) {
          cli::pluralize("{n_never} pair{?s} of rows")
        }
      ),
      eigenvalues
    ))
  })
  for (name in components) {
    m <- x$result[[name]]
    shown <- seq_len(traits_that_fit(m, digits))
    cat_cli(cli_title(name))
    print(m[shown, shown, drop = FALSE], digits = digits, ...)
    if (length(shown) < nrow(m)) {
      cat_cli(cli_note(
        "{nrow(m) - length(shown)} more row{?s} in {.code $result${name}}"
      ))
    }
  }
  invisible(x)
}

# input -----------------------------------------------------------------------

check_parts <- function(parts, call) {
  if (!rlang::is_bare_list(parts) || length(parts) == 0L) {
    cli::cli_abort("{.arg parts} must be a list of analyses.", call = call)
  }
  if (all(vapply(parts, is.matrix, logical(1)))) {
    cli::cli_abort(
      c(
        "Each element of {.arg parts} must be a list of matrices, not a matrix.",
        "i" = "Give one list per analysis, such as {.code list(G = , E = )}."
      ),
      call = call
    )
  }
  for (i in seq_along(parts)) {
    part <- parts[[i]]
    if (
      !is.list(part) || length(part) == 0L || !rlang::is_dictionaryish(part)
    ) {
      cli::cli_abort(
        "{.code parts[[{i}]]} must be a list of matrices with unique names.",
        call = call
      )
    }
    for (name in names(part)) {
      m <- part[[name]]
      arg <- sprintf("parts[[%d]]$%s", i, name)
      check_symmetric_matrix(m, arg = arg, call = call)
      if (
        is.null(rownames(m)) ||
          !identical(rownames(m), colnames(m)) ||
          anyDuplicated(rownames(m))
      ) {
        cli::cli_abort(
          "{.code {arg}} must have unique row names, and the same column names.",
          call = call
        )
      }
    }
  }
}

check_pool_weights <- function(weights, n, call) {
  check_numeric(weights, allow_null = TRUE, arg = "weights", call = call)
  if (!is.null(weights) && (length(weights) != n || any(weights <= 0))) {
    cli::cli_abort(
      "{.arg weights} must have a positive number for each of the {n} analys{?is/es}.",
      call = call
    )
  }
}

# For each component a data frame with the trait and the effect of every row. A
# row is the first effect of the trait with its name, unless the component says
# otherwise.
pool_rows <- function(parts, components, call) {
  given <- unique(unlist(lapply(parts, names)))
  if (!is.null(components) && !setequal(given, names(components))) {
    cli::cli_abort(
      c(
        "{.arg parts} and {.arg method} must have the same components.",
        "x" = "{.arg parts} has {.val {given}}.",
        "x" = "{.arg method} has {.val {names(components)}}."
      ),
      call = call
    )
  }
  names(given) <- given
  rows <- lapply(given, \(x) {
    unique(unlist(lapply(parts, \(p) rownames(p[[x]]))))
  })
  extra <- lapply(given, \(x) components[[x]]$extra)
  plain <- Map(\(r, e) setdiff(r, e$row), rows, extra)

  for (x in given) {
    unknown <- setdiff(extra[[x]]$row, rows[[x]])
    if (length(unknown) > 0L) {
      cli::cli_abort(
        "{.arg method} names {cli::qty(unknown)}row{?s} {.val {unknown}} for {.code {x}}, but no analysis has {cli::qty(unknown)}{?it/them}.",
        call = call
      )
    }
    unknown <- setdiff(extra[[x]]$trait, unlist(plain))
    if (length(unknown) > 0L) {
      cli::cli_abort(
        "{.arg method} names {cli::qty(unknown)}trait{?s} {.val {unknown}} for {.code {x}}, but no matrix has {cli::qty(unknown)}{?a row/rows} with {?that name/those names}.",
        call = call
      )
    }
    others <- unlist(plain[names(plain) != x])
    unknown <- if (length(given) > 1L) setdiff(plain[[x]], others)
    if (length(unknown) > 0L) {
      abort_unknown_rows(unknown, x, setdiff(given, x), components, call)
    }
  }

  out <- Map(
    \(p, e) {
      rbind(
        data.frame(row = p, trait = p, effect = rep(1L, length(p))),
        e
      )
    },
    plain,
    extra
  )
  check_same_effects(parts, out, call)
  out
}

abort_unknown_rows <- function(unknown, x, others, components, call) {
  hint <- if (is.null(components)) {
    "{.fn pool_canonical} needs the same rows in both matrices. {.fn pool_likelihood} can have several effects per trait."
  } else {
    "If it is a second effect of a trait, say so in {.fn pool_component}, for example {.code slope = pool_effect(Z, TRAIT = \"{unknown[1]}\")}."
  }
  cli::cli_abort(
    c(
      "Can't tell what {cli::qty(unknown)}row{?s} {.val {unknown}} of {.code {x}} {cli::qty(unknown)}{?is/are}.",
      "x" = "No matrix of {.code {others}} has {cli::qty(unknown)}{?a row/rows} with {?that name/those names}, so {?it isn't a trait/they aren't traits}.",
      "i" = hint
    ),
    class = "bendR_error_unknown_rows",
    call = call
  )
}

# the traits of an analysis are its rows that are named after a trait
part_traits <- function(part, rows) {
  unique(unlist(Map(
    \(m, r) r$trait[match(rownames(m), r$row)],
    part,
    rows[names(part)]
  )))
}

# a trait must have the same effects in all analyses, because its other
# variances mean something else without them
check_same_effects <- function(parts, rows, call) {
  for (i in seq_along(parts)) {
    traits <- part_traits(parts[[i]], rows)
    for (x in names(rows)) {
      needed <- rows[[x]]$row[rows[[x]]$trait %in% traits]
      absent <- setdiff(needed, rownames(parts[[i]][[x]]))
      if (length(absent) > 0L) {
        cli::cli_abort(
          c(
            "A trait must have the same effects in all analyses.",
            "x" = "{.code parts[[{i}]]${x}} has no {cli::qty(absent)}row{?s} {.val {absent}}, but other analyses do."
          ),
          class = "bendR_error_different_effects",
          call = call
        )
      }
    }
  }
}

# averages and scales -----------------------------------------------------------

# the weighted average of each element; NA for two rows that never meet
pool_average <- function(parts, w, rows) {
  lapply(rlang::set_names(names(rows)), \(x) {
    names <- rows[[x]]$row
    total <- weight <- matrix(
      0,
      length(names),
      length(names),
      dimnames = list(names, names)
    )
    for (i in seq_along(parts)) {
      m <- parts[[i]][[x]]
      a <- rownames(m)
      total[a, a] <- total[a, a] + w[i] * m
      weight[a, a] <- weight[a, a] + w[i]
    }
    total[weight == 0] <- NA
    total / weight
  })
}

warn_never_together <- function(never, call) {
  pairs <- unlist(lapply(names(never), \(x) {
    i <- which(never[[x]] & upper.tri(never[[x]]), arr.ind = TRUE)
    names <- rownames(never[[x]])
    if (nrow(i) > 0L) {
      sprintf("%s: %s and %s", x, names[i[, 1]], names[i[, 2]])
    }
  }))
  if (length(pairs) > 0L) {
    cli::cli_warn(
      c(
        "{length(pairs)} pair{?s} of rows {?is/are} never in the same analysis.",
        "x" = "{.val {cli::cli_vec(pairs, list(`vec-trunc` = 5))}}.",
        "i" = "The estimates say nothing about {cli::qty(pairs)}{?this/these} covariance{?s}, so don't use {?it/them}."
      ),
      class = "bendR_warning_never_together",
      call = call
    )
  }
}

# the standard deviation of the trait of each row, over all components
pool_scales <- function(average, rows, call) {
  variances <- unlist(unname(Map(
    \(m, r) rlang::set_names(diag(m), r$trait)[r$effect == 1L],
    average,
    rows
  )))
  total <- tapply(variances, names(variances), sum)
  if (any(total <= 0)) {
    bad <- names(total)[total <= 0]
    cli::cli_abort(
      "The variance of {cli::qty(bad)}trait{?s} {.val {bad}} must be positive.",
      call = call
    )
  }
  lapply(rows, \(r) rlang::set_names(sqrt(as.numeric(total[r$trait])), r$row))
}
