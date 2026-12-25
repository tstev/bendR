# Elements that bending can't move, because their multiplier is 0, or their
# standard error in a method that has the standard errors itself

# the fixed off-diagonal `elements` as a logical matrix, `NULL` when there are
# none, and what they are fixed `by`. They aren't known with a custom `update()`
find_fixed <- function(method, state, multipliers, mat) {
  by_method <- !is.null(method$fixed)
  elements <- if (by_method) method$fixed(state) else multipliers == 0

  if (length(elements) > 0L) {
    elements <- matrix(elements, nrow = nrow(mat), ncol = ncol(mat))
    diag(elements) <- FALSE
  }
  list(
    elements = if (any(elements)) elements,
    by = if (by_method) "standard error" else "multiplier"
  )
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
