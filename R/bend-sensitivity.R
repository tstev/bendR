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
#'   crossed, so two weight methods and three fill methods are six bends. At
#'   least one argument must be a list with two or more entries.
#' * The first entry of a list is its *reference*, with which the others are
#'   compared.
#' * The names of a list label the output. Without names, the calls that created
#'   the methods do.
#'
#' @section What is compared:
#'
#' `range` holds, for every pair of traits, the largest minus the smallest bent
#' correlation. The matrices are compared as correlations, also for a
#' (co)variance matrix, because those can be compared between traits.
#'
#' * `all`: over all bends.
#' * One matrix for each varied argument, such as `weights`, over the bends that
#'   differ in that argument only, with the other arguments at their reference.
#'   It says which choice a correlation depends on.
#'
#' ```{r child = "man/rmd/sensitivity-range.Rmd"}
#' ```
#'
#' For a (co)variance matrix, `variances` has the same ranges for the variance
#' of each trait, as a fraction of the variance in the reference bend. A range
#' of 0.02 means that the variance differs by 2% between the bends.
#'
#' The ranges don't say which bend to use.
#' [`summary()`][summary.bend_sensitivity()] compares the bends on how far they
#' moved the matrix from the input.
#'
#' @section Missing elements:
#'
#' To see how much the result depends on the fill, give `fill` a list of fill
#' methods. With `fill = list(fill_middle(), fill_lower(), fill_upper())` the
#' bends span the interval that the known correlations allow; see [fill_trio()].
#'
#' With `fill_mix = FALSE`, the default, one bend fills all missing elements by
#' the same method. An estimate can depend most on one fill being high while
#' another is low, and those bends don't show that.
#'
#' With `fill_mix = TRUE`, each missing element can take its value from a
#' different method of the list. With `k` methods and `m` missing elements there
#' are `k^m` combinations. If that is more than `max_bends` allows,
#' `bend_sensitivity()` bends
#'
#' * the reference, in which the first method fills every missing element;
#' * the reference with one missing element filled by another method, for every
#'   missing element and every other method;
#' * random combinations, up to `max_bends`.
#'
#' The ranges are then lower limits, and depend on the random numbers. Use
#' [set.seed()] for a result you can repeat. A mixed fill can be one that no
#' method would propose, because it takes each value on its own. `mix` in the
#' result says which method filled each missing element.
#'
#' @section Running the bends in parallel:
#'
#' If the mirai package is installed and you have set up workers with
#' `mirai::daemons()`, the bends run on them. Otherwise they run one after the
#' other. The result is the same. Parallel bends pay off with weighted bending,
#' which needs many iterations per bend.
#'
#' The workers need bendR installed, in a library they can see. "Checks and
#' errors" in [bendR-extending] says what a method of your own needs there.
#'
#' @inheritParams bend
#' @param method A bend method, or a list of bend methods to compare.
#' @param weights A weight method, or a list of weight methods to compare.
#' @param fill A fill method, or a list of fill methods to compare. It is only
#'   used when `mat` has missing elements.
#' @param control Iteration settings, created by [bend_control()], or a list
#'   of them to compare.
#' @param fill_mix If `TRUE`, each missing element can take its value from a
#'   different fill method of the list in `fill`. See "Missing elements".
#' @param max_bends The largest number of bends to run. With `fill_mix = TRUE`,
#'   the mixed fills are sampled when there are more. Otherwise
#'   `bend_sensitivity()` stops when the lists ask for more.
#' @param ... Must be empty.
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
#'   weights = list(none = weights_none(), records = weights_hadamard(n = W)),
#'   type = "V"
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
#'   ),
#'   type = "R"
#' )
#'
#' # Different fill methods, with two floors for the eigenvalues
#' bend_sensitivity(
#'   RG_gaps,
#'   method = list(method_jorjani(eps = 1e-4), method_jorjani(eps = 1e-2)),
#'   fill = list(trio = fill_trio(), mean = fill_mean()),
#'   type = "R"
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
  max_bends = 250,
  ...
) {
  rlang::check_dots_empty()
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
  type <- resolve_type(
    mat,
    type,
    call,
    hint = "Bending brings {cli::qty(n)}{?it/them} into range."
  )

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
