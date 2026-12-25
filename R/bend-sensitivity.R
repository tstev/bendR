#' How much a bent matrix depends on the choices made
#'
#' Bends a matrix several times, each time with another bend method, weight
#' method, fill method or setting, and reports how much the bent matrices
#' differ. Use it to see whether a choice matters before you rely on one
#' result, because a fill is an assumption, standard errors can have outliers
#' and a floor for the eigenvalues is a judgement.
#'
#' The arguments are those of [bend()] and mean the same, except that
#' `method`, `weights`, `fill` and `control` can each be a list.
#'
#' * A single object is held constant, as in [bend()].
#' * A list is varied, with one bend per entry. Lists in several arguments are
#'   crossed, so two weight methods and three fill methods are six bends.
#' * The first entry of a list is its *reference*, what the others are
#'   compared with. Reorder the list to change it.
#' * The names of a list label the output. Without names, the calls that
#'   created the methods do, and a `bend_control()` object is labelled by the
#'   settings that differ from the default.
#'
#' At least one argument must be a list with two or more entries. Otherwise
#' there is one bend and nothing to compare.
#'
#' @section What is compared:
#'
#' The bent matrices are compared as correlations, also for a (co)variance
#' matrix, because correlations are comparable between traits. `range` holds,
#' for every pair of traits, the largest minus the smallest bent correlation:
#'
#' * `all`: over all bends.
#' * One matrix for each varied argument, such as `weights`, over the bends
#'   that differ in that argument only, with the other arguments at their
#'   reference. It says which choice a correlation depends on.
#'
#' ```{r child = "man/rmd/sensitivity-range.Rmd"}
#' ```
#'
#' For a (co)variance matrix the bends also differ in the variances they give
#' each trait. `variances` holds, for every trait, the variance in the reference
#' bend and the range of its bent variance as a fraction of that variance, over
#' all bends and for each varied argument. A range of 0.02 means that the
#' variance differs by 2% of its reference value between the bends. Relative
#' ranges can be compared between traits measured in different units. Together
#' with the correlations they describe the covariances. Covariances themselves
#' aren't reported, because they aren't comparable between traits; the bent
#' matrices are in `$results` for any other comparison.
#'
#' The ranges say which correlations depend on the choices, not which bend to
#' use. [`summary()`][summary.bend_sensitivity()] compares the bends on how far
#' they moved the matrix from the input.
#'
#' @section Missing elements:
#'
#' As in [bend()], a matrix with `NA` needs a fill method, and how much the
#' result depends on the fill is worth knowing. Give `fill` a list of fill
#' methods. With [fill_trio()] at the two ends and in the
#' middle of the interval that the known correlations allow, the bends span what
#' is possible; see the examples. A fill method of your own works the same way.
#'
#' With `fill_mix = FALSE` (the default), all missing elements are filled by
#' the same method within one bend, so three fill methods are three bends.
#' That moves all fills together. The largest effect on an estimate can come
#' from one fill being high while another is low, and three bends don't show
#' which fill an estimate depends on.
#'
#' With `fill_mix = TRUE`, each missing element can take its value from a
#' different method of the list. With `k` methods and `m` missing elements
#' there are `k^m` such combinations:
#'
#' * If there are at most as many as `max_bends` allows, all are bent.
#' * Otherwise a fixed set is bent, and random combinations up to
#'   `max_bends`. The fixed set is the reference (every missing element
#'   filled by the first method), and each missing element in turn filled
#'   by each other method while the rest keep the reference. In a random
#'   combination every missing element takes its value from a method drawn
#'   at random.
#'
#' With sampled combinations the ranges are lower limits, and the result depends
#' on the random numbers; use [set.seed()] for a result you can repeat. A mixed
#' fill can be one that no method would propose, because a method that fills the
#' missing elements jointly loses that consistency when one of them comes from
#' another method.
#'
#' `mix` in the result has the method that filled each missing element in
#' each mixed fill.
#'
#' @section Running the bends in parallel:
#'
#' The bends are independent. If the mirai package is installed and you have
#' set up workers with `mirai::daemons()`, the bends run on them; otherwise
#' they run one after the other. The result is the same either way. Parallel
#' bends pay off with weighted bending, which needs many iterations per
#' bend.
#'
#' The workers need bendR installed, in a library they can see. A method of
#' your own can't rely on objects in your global environment; see "Checks and
#' errors" in [bendR-extending].
#'
#' @inheritParams bend
#' @param method A bend method, or a list of bend methods to compare. As in
#'   [bend()], there is no default.
#' @param weights A weight method, or a list of weight methods to compare.
#' @param fill A fill method, or a list of fill methods to compare. It is
#'   only used when `mat` has missing elements.
#' @param control Iteration settings, created by [bend_control()], or a list
#'   of them to compare.
#' @param fill_mix If `TRUE`, each missing element can take its value from a
#'   different fill method of the list in `fill`. See "Missing elements".
#' @param max_bends The largest number of bends to run. It only limits the
#'   mixed fills of `fill_mix = TRUE`, which are sampled when there are too
#'   many combinations; if the lists alone ask for more bends,
#'   `bend_sensitivity()` stops.
#'
#' @return An object of class `bend_sensitivity`: a list with
#'   * `bends`: a data frame with one row per bend, with the labels of its
#'     `method`, `weights`, `fill` and `control`, whether it `converged` and
#'     its number of `iterations`. The first row is the reference.
#'   * `results`: the result of [bend()] for each bend, in the order of `bends`,
#'     without the iteration trace. `as.matrix(sens$results[[3]])` is the third
#'     bent matrix.
#'   * `range`: a list of matrices, as in "What is compared".
#'   * `variances`: for a (co)variance matrix, a data frame with one row per
#'     trait, with the variance in the `reference` bend and its relative range
#'     over `all` bends and for each varied argument. `NULL` for a
#'     correlation matrix.
#'   * `varied`: the arguments that were varied.
#'   * `input`, `type`, `missing`: as in the result of [bend()].
#'   * `fills`: a data frame with one row per missing element: its `row` and
#'     `col`, the bounds `lower` and `upper` from [correlation_bounds()], and
#'     `fill`, a matrix with the correlation each fill method gave it, one
#'     column per method. `NULL` without missing elements.
#'   * `mix`: with `fill_mix = TRUE`, a list with `methods`, a matrix with
#'     one row per mixed fill and one column per missing element, naming the
#'     fill method used; `combinations`, how many there are; and `sampled`,
#'     whether only some were bent. `NULL` otherwise.
#'
#' @family bending functions
#' @seealso [`summary()`][summary.bend_sensitivity()] to compare the bends, and
#'   [`plot()`][plot.bend_sensitivity()] to draw the ranges or one of the bends.
#'
#' @examples
#' # Does it matter whether the bending is weighted?
#' sens <- bend_sensitivity(
#'   V,
#'   method = method_jorjani(),
#'   weights = list(none = weights_none(), records = weights_hadamard(n = W))
#' )
#' sens
#' sens$range$all
#'
#' # A missing genetic correlation: how much does the result depend on where
#' # in its interval it is filled?
#' RG_gaps <- RG
#' RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA
#'
#' bend_sensitivity(
#'   RG_gaps,
#'   method = method_jorjani(),
#'   fill = list(
#'     middle = fill_trio(),
#'     lower = fill_trio(at = "lower"),
#'     upper = fill_trio(at = "upper")
#'   )
#' )
#'
#' # Different fill methods, with two floors for the eigenvalues
#' bend_sensitivity(
#'   RG_gaps,
#'   method = list(method_jorjani(eps = 1e-4), method_jorjani(eps = 1e-2)),
#'   fill = list(trio = fill_trio(), mean = fill_mean())
#' )
#'
#' @export
bend_sensitivity <- function(
  mat,
  method,
  weights = weights_none(),
  fill = fill_none(),
  type = NULL,
  control = bend_control(),
  fill_mix = FALSE,
  max_bends = 250
) {
  check_partial_matrix(mat)
  if (missing(method)) {
    abort_no_method()
  }
  choices <- list(
    method = as_choices(method, "bendR_method", "a bend method"),
    weights = as_choices(weights, "bendR_weights", "a weight method"),
    fill = as_choices(fill, "bendR_fill", "a fill method"),
    control = as_choices(control, "bendR_control", "a `bend_control()` object")
  )
  rlang::check_bool(fill_mix)
  rlang::check_number_whole(max_bends, min = 2)

  call <- rlang::current_env()
  type <- resolve_type(mat, type, call)

  fills <- fill_choices(mat, type, choices$fill, fill_mix, call)
  choices$fill <- fills$choices

  # mixed fills take what the other arguments leave of `max_bends`
  n_other <- prod(lengths(choices[c("method", "weights", "control")]))
  mix <- NULL
  if (fill_mix && !is.null(fills$values)) {
    mix <- mix_fills(fills, max_bends %/% n_other, n_other, max_bends, call)
    if (!is.null(mix)) {
      fills$values <- mix$values
      choices$fill <- mix$choices
    }
  }

  bends <- expand.grid(
    lapply(choices, seq_along),
    KEEP.OUT.ATTRS = FALSE
  )
  check_bend_count(nrow(bends), max_bends, choices, call)

  jobs <- lapply(seq_len(nrow(bends)), function(i) {
    list(
      method = choices$method[[bends$method[i]]],
      weights = choices$weights[[bends$weights[i]]],
      # a scenario's fill as values, so that `bend()` knows what was filled
      fill = if (is.null(fills$values)) {
        fill_none()
      } else {
        fill_value(fills$values[[bends$fill[i]]])
      },
      control = choices$control[[bends$control[i]]]
    )
  })
  fits <- run_bends(jobs, mat, type, call)
  n_fixed <- vapply(fits, `[[`, integer(1), "n_fixed")
  # by the weights, or by a method that has its own standard errors
  own <- vapply(choices$method, \(m) !is.null(m$fixed), logical(1))
  own <- own[bends$method]
  most <- function(n, choice, labels) {
    vapply(split(n, factor(choice, labels = labels)), max, integer(1))
  }
  inform_fixed(
    most(replace(n_fixed, own, 0L), bends$weights, names(choices$weights)),
    "multiplier",
    "weights"
  )
  inform_fixed(
    most(replace(n_fixed, !own, 0L), bends$method, names(choices$method)),
    "standard error",
    "method"
  )

  varied <- names(choices)[lengths(choices) > 1L]
  labels <- lapply(choices, names)
  fits <- lapply(seq_along(fits), function(i) {
    fit <- fits[[i]]$fit
    # every worker returns its own copy of the input; keep only one
    fit$input <- fits[[1L]]$fit$input
    fit$missing <- fits[[1L]]$fit$missing
    # the fill was given to `bend()` as values; say where they came from
    if (!is.null(fills$values)) {
      fill <- choices$fill[[bends$fill[i]]]
      fit$fill <- fill$call %||% as.name(labels$fill[bends$fill[i]])
    }
    fit
  })
  results <- lapply(fits, `[[`, "result")

  structure(
    list(
      bends = data.frame(
        method = labels$method[bends$method],
        weights = labels$weights[bends$weights],
        fill = labels$fill[bends$fill],
        control = labels$control[bends$control],
        converged = vapply(fits, `[[`, logical(1), "converged"),
        iterations = vapply(fits, `[[`, integer(1), "iterations")
      ),
      results = fits,
      range = bend_ranges(results, bends, varied),
      variances = if (identical(type, "V")) {
        variance_ranges(results, bends, varied, rownames(mat))
      },
      varied = varied,
      input = mat,
      type = type,
      missing = fills$missing,
      fills = fills$table,
      mix = mix[c("methods", "combinations", "sampled")]
    ),
    class = "bend_sensitivity"
  )
}

# Choices ---------------------------------------------------------------------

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
      "{.arg {arg}} must be {what} or a list of them, not {object_label(x)}.",
      arg = arg,
      call = call
    )
  } else {
    wrong <- which(!vapply(x, inherits, logical(1), class))
    if (length(wrong) > 0L) {
      i <- wrong[1L]
      cli::cli_abort(
        c(
          "{.arg {arg}[[{i}]]} must be {what}, not {object_label(x[[i]])}.",
          "i" = "Every element of the list must be {what}."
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

# The fill side: nothing without missing elements; otherwise the matrix as
# correlations, filled by each fill method, and a table of those fills
fill_choices <- function(mat, type, fill, fill_mix, call) {
  if (!anyNA(mat)) {
    return(list(choices = fill[1L], values = NULL))
  }

  missing <- is.na(mat)
  values <- lapply(fill, function(method) {
    filled <- fill_matrix(mat, missing, type, method, call)
    stats::cov2cor(filled)
  })
  inform_filled_choices(missing, fill)

  known <- stats::cov2cor(replace(mat, missing, 0))
  bounds <- trio_bounds(replace(known, missing, NA))
  where <- unname(which(missing & upper.tri(missing), arr.ind = TRUE))
  table <- data.frame(
    row = element_label(rownames(mat), where[, 1]),
    col = element_label(colnames(mat), where[, 2]),
    lower = bounds$lower[where],
    upper = bounds$upper[where]
  )
  # one column per fill method, kept apart from the bounds
  table$fill <- matrix(
    unlist(lapply(values, \(x) x[where])),
    nrow = nrow(where),
    dimnames = list(NULL, names(values))
  )

  list(
    choices = fill,
    values = values,
    missing = missing,
    where = where,
    table = table
  )
}

# say that missing elements were filled, once for each fill method: a filled
# value is an assumption, and the fill is one of the choices compared
inform_filled_choices <- function(missing, fill) {
  if (length(fill) == 1L) {
    inform_filled(missing, fill[[1L]])
    return(invisible(NULL))
  }

  n <- count_missing(missing)
  cli::cli_inform(
    "Filled {n} missing element{?s} with each of {length(fill)} fill methods.",
    class = "bendR_message_filled"
  )
  invisible(NULL)
}

# Mixed fills: each missing element takes its value from one of the fill
# methods. All combinations when at most `max_fill`, else the reference, one
# missing element at a time, and random ones.
mix_fills <- function(fills, max_fill, n_other, max_bends, call) {
  k <- length(fills$values)
  m <- nrow(fills$where)
  if (k == 1L || m == 1L) {
    cli::cli_inform(
      c(
        "{.code fill_mix = TRUE} has nothing to mix.",
        "i" = if (k == 1L) {
          "Give {.arg fill} a list of fill methods."
        } else {
          "{.arg mat} has one missing element."
        }
      ),
      class = "bendR_message_nothing_to_mix"
    )
    return(NULL)
  }

  combinations <- k^m
  sampled <- combinations > max_fill
  if (!sampled) {
    picks <- as.matrix(expand.grid(rep(list(seq_len(k)), m)))
  } else {
    # each missing element in turn with each other method
    single <- do.call(
      rbind,
      lapply(seq_len(m), function(g) {
        rows <- matrix(1L, nrow = k - 1L, ncol = m)
        rows[, g] <- seq_len(k)[-1L]
        rows
      })
    )
    picks <- rbind(rep(1L, m), single)
    if (nrow(picks) > max_fill) {
      n <- nrow(picks) * n_other
      cli::cli_abort(
        c(
          "{.arg max_bends} is too small to mix the fills.",
          "x" = "Trying each of the {m} missing elements with each fill method takes {n} bends, more than {.code max_bends = {max_bends}}.",
          "i" = "Increase {.arg max_bends}, or use {.code fill_mix = FALSE}."
        ),
        call = call
      )
    }
    while (nrow(picks) < max_fill) {
      draws <- matrix(sample.int(k, m * max_fill, replace = TRUE), ncol = m)
      picks <- unique(rbind(picks, draws))
    }
    picks <- picks[seq_len(max_fill), , drop = FALSE]
  }
  picks <- unname(picks)

  values <- lapply(seq_len(nrow(picks)), function(i) {
    out <- fills$values[[1L]]
    for (g in seq_len(m)) {
      a <- fills$where[g, 1]
      c <- fills$where[g, 2]
      out[a, c] <- out[c, a] <- fills$values[[picks[i, g]]][a, c]
    }
    out
  })

  labels <- paste("mix", seq_len(nrow(picks)))
  methods <- matrix(
    names(fills$values)[picks],
    nrow = nrow(picks),
    dimnames = list(
      labels,
      sprintf("[%s, %s]", fills$table$row, fills$table$col)
    )
  )

  list(
    values = values,
    choices = rlang::set_names(vector("list", length(labels)), labels),
    methods = methods,
    combinations = combinations,
    sampled = sampled
  )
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

# Running ---------------------------------------------------------------------

# bend `mat` once per job, on the workers of mirai when there are any
run_bends <- function(jobs, mat, type, call) {
  args <- list(mat = mat, type = type)
  if (parallel_ready()) {
    fits <- parallel_map(jobs, bend_job, args)
  } else {
    fits <- lapply(jobs, bend_job, mat = mat, type = type)
  }

  failed <- vapply(fits, inherits, logical(1), "bend_job_error")
  if (any(failed)) {
    first <- which(failed)[1L]
    cli::cli_abort(
      c(
        "Can't bend {sum(failed)} of the {length(jobs)} combination{?s}.",
        "x" = "Bend {first} failed: {fits[[first]]$message}",
        "i" = if (parallel_ready()) {
          "The workers of mirai need bendR installed, in a library they can see."
        }
      ),
      call = call
    )
  }
  fits
}

# one bend of a job, keeping only what the comparison needs. Errors are
# returned, not signaled, so that they come back from a worker too.
bend_job <- function(job, mat, type) {
  tryCatch(
    withCallingHandlers(
      {
        fit <- bend(
          mat,
          method = job$method,
          weights = job$weights,
          fill = job$fill,
          type = type,
          # the trace of many bends takes time and memory
          control = replace(job$control, "trace", FALSE)
        )
        list(
          fit = fit,
          # a matrix that needed no bending wasn't affected by fixed elements
          n_fixed = if (fit$iterations > 0L) count_missing(fit$fixed) else 0L
        )
      },
      # reported once for all bends, by the caller
      bendR_message_filled = \(cnd) invokeRestart("muffleMessage"),
      bendR_message_fixed = \(cnd) invokeRestart("muffleMessage"),
      bendR_warning_not_converged = \(cnd) invokeRestart("muffleWarning"),
      bendR_warning_out_of_range = \(cnd) invokeRestart("muffleWarning")
    ),
    error = function(cnd) {
      structure(
        list(message = conditionMessage(cnd)),
        class = "bend_job_error"
      )
    }
  )
}

# mirai is optional: wrapped so that the tests can stand in for it
parallel_ready <- function() {
  rlang::is_installed("mirai") && mirai::daemons_set()
}

parallel_map <- function(x, f, args) {
  # a method of your own may call bendR's functions by their bare name; attach
  # the package on the worker, so that they resolve there too
  out <- mirai::mirai_map(
    x,
    function(job, f, args) {
      library("bendR")
      do.call(f, c(list(job), args))
    },
    .args = list(f = f, args = args)
  )[]
  lapply(out, function(value) {
    if (mirai::is_error_value(value)) {
      structure(list(message = as.character(value)), class = "bend_job_error")
    } else {
      value
    }
  })
}

# Comparing -------------------------------------------------------------------

# the range of each bent correlation: over all bends, and for each varied
# argument over the bends that differ in it only
bend_ranges <- function(results, bends, varied) {
  cors <- lapply(results, function(x) {
    if (all(diag(x) > 0)) stats::cov2cor(x) else x * NA_real_
  })

  # an array built by hand: `simplify2array()` drops the dimensions of 1x1
  # matrices
  p <- nrow(cors[[1L]])
  range_over <- function(rows) {
    stack <- array(unlist(cors[rows]), dim = c(p, p, length(rows)))
    apply(stack, c(1, 2), max) - apply(stack, c(1, 2), min)
  }

  out <- list(all = range_over(seq_along(cors)))
  for (arg in varied) {
    others <- setdiff(names(bends), arg)
    at_reference <- rowSums(bends[others] != 1L) == 0L
    out[[arg]] <- range_over(which(at_reference))
  }
  out
}

# for each trait, the variance in the reference bend and the range of its
# bent variance relative to it: over all bends, and for each varied argument
# over the bends that differ in it only
variance_ranges <- function(results, bends, varied, names) {
  # a matrix built by hand: `vapply()` returns a vector for a single trait
  variances <- matrix(
    unlist(lapply(results, diag)),
    nrow = nrow(results[[1L]])
  )
  reference <- variances[, 1L]

  range_over <- function(rows) {
    part <- variances[, rows, drop = FALSE]
    (apply(part, 1, max) - apply(part, 1, min)) / reference
  }

  out <- data.frame(
    reference = reference,
    all = range_over(seq_len(ncol(variances))),
    row.names = if (!anyDuplicated(names)) names
  )
  for (arg in varied) {
    others <- setdiff(c("method", "weights", "fill", "control"), arg)
    at_reference <- rowSums(bends[others] != 1L) == 0L
    out[[arg]] <- range_over(which(at_reference))
  }
  out
}

#' @export
print.bend_sensitivity <- function(x, digits = 3, n = 5, ...) {
  rlang::check_number_whole(n, min = 1, allow_infinite = TRUE)
  is_missing <- !is.null(x$missing)

  known <- upper.tri(x$input)
  if (is_missing) {
    known <- known & !x$missing
  }
  ranges <- x$range$all[known]

  counts <- vapply(x$varied, \(v) length(unique(x$bends[[v]])), integer(1))
  fields <- list(
    "Varied" = paste0(x$varied, " (", counts, ")", collapse = ", "),
    "Mixed fills" = if (!is.null(x$mix$methods)) {
      sprintf(
        "%s of %s combinations%s",
        format_whole(nrow(x$mix$methods)),
        format_whole(x$mix$combinations),
        if (x$mix$sampled) ", sampled" else ""
      )
    },
    # a 1x1 matrix has no correlations, but still a variance
    "Median range" = if (length(ranges) > 0L) {
      format_number(stats::median(ranges), digits)
    }
  )

  cat_cli({
    cli::cli_text("{.cls {class(x)}} {matrix_label(dim(x$input), x$type)}")
    cli_bends_status(x$bends$converged)
    cli_fields(fields)
  })

  if (is_missing) {
    cat_cli(cli_title("{.strong Range of the filled correlations}"))
    filled <- which(x$missing & upper.tri(x$input))
    print_ranges(x, filled, digits, n)
  }
  if (length(ranges) > 0L) {
    cat_cli(cli_title(
      if (is_missing) {
        "{.strong Range of the known correlations}, largest first"
      } else {
        "{.strong Range of the correlations}, largest first"
      }
    ))
    # ranges equal up to rounding keep the order of the matrix, so that the
    # table doesn't depend on the platform
    largest <- which(known)[order(-signif(ranges, 8))]
    print_ranges(x, largest, digits, n)
  }
  print_variance_ranges(x$variances, digits, n)

  summary <- fn_link("summary", "summary.bend_sensitivity")
  plot <- fn_link("plot", "autoplot.bend_sensitivity")
  cat_cli(cli_note("{summary} compares the bends, {plot} draws the ranges"))
  invisible(x)
}

# a table of the ranges of the elements `index` (positions in the matrix)
print_ranges <- function(x, index, digits, n) {
  shown <- utils::head(index, n)
  where <- arrayInd(shown, dim(x$input))
  values <- vapply(
    x$range,
    \(r) format(r[shown], digits = digits),
    character(length(shown))
  )
  labels <- sprintf(
    "[%s, %s]",
    element_label(rownames(x$input), where[, 1]),
    element_label(colnames(x$input), where[, 2])
  )

  print_table(matrix(
    values,
    nrow = length(shown),
    dimnames = list(labels, names(x$range))
  ))
  if (length(index) > n) {
    cat_cli(cli_note("{length(index) - n} more in {.code $range}"))
  }
}

print_variance_ranges <- function(variances, digits, n) {
  if (is.null(variances)) {
    return(invisible())
  }

  # ranges equal up to rounding keep the order of the traits
  shown <- utils::head(order(-signif(variances$all, 8)), n)
  ranges <- variances[shown, -1L, drop = FALSE]
  values <- vapply(
    ranges,
    \(r) format_percent(r, digits),
    character(length(shown))
  )
  labels <- sprintf("[%s]", rownames(variances)[shown])

  cat_cli(cli_title(
    "{.strong Range of the variances}, relative to the reference, largest first"
  ))
  print_table(matrix(
    values,
    nrow = length(shown),
    dimnames = list(labels, names(ranges))
  ))
  if (nrow(variances) > n) {
    cat_cli(cli_note("{nrow(variances) - n} more in {.code $variances}"))
  }
}
