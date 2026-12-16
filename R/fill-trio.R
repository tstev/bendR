#' Fill missing elements from the bounds of their trios
#'
#' Fills each missing correlation from the interval that the known
#' correlations allow for it, as given by [correlation_bounds()]: with its
#' middle by default, or with one of its ends or a random point. Unlike
#' [fill_mean()], it uses what the known elements say about the missing one:
#' when traits A and B are strongly correlated, and B and C too, the filled
#' correlation between A and C is high as well.
#'
#' For a missing correlation between traits A and C, every trait B whose
#' correlations with A and C are both known gives an interval; see "Trios" in
#' [correlation_bounds()]. The fill is the midpoint of the part that all
#' intervals share, between `lower` and `upper` of [correlation_bounds()].
#'
#' * With one such trait, the midpoint is \eqn{r_{AB} r_{BC}}, the value for
#'   which A and C are uncorrelated given B.
#' * Without any, the bounds are -1 and 1, and the fill is 0.
#' * When the known correlations contradict each other, the intervals don't
#'   overlap and there is a gap between them. The fill is then the middle of
#'   that gap, the value that violates the trios least, and bending resolves
#'   the rest.
#'
#' Only known correlations are used, never other filled values, so the
#' result doesn't depend on the order of the traits.
#'
#' @section Other places in the interval:
#'
#' The middle is the neutral choice. With `at`, the fill is another place in
#' the same interval:
#'
#' * `"lower"` and `"upper"` are its two ends, the most extreme values that
#'   every trio still accepts. Use them to see how much a result depends on
#'   the fill, e.g. with [bend_sensitivity()].
#' * `"random"` draws a value for each missing correlation, uniformly from
#'   its interval, so the fill differs from call to call; use [set.seed()]
#'   for a result you can repeat.
#'
#' When the intervals don't overlap, the interval is the gap between them.
#'
#' `fill_lower()`, `fill_middle()` and `fill_upper()` are other names for
#' `fill_trio(at = "lower")`, `fill_trio()` and `fill_trio(at = "upper")`,
#' which read well in a list:
#' `fill = list(fill_middle(), fill_lower(), fill_upper())`.
#'
#' A filled value is an assumption, not an estimate. Report which elements
#' were filled and how.
#'
#' @param at Where in the interval to fill: `"middle"` (the default),
#'   `"lower"`, `"upper"` or `"random"`.
#'
#' @inherit new_fill_method return
#'
#' @family fill methods
#' @seealso [correlation_bounds()] for the bounds themselves.
#'
#' @examples
#' RG_gaps <- RG
#' RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA
#'
#' filled <- fill_missing(RG_gaps, fill = fill_trio())
#' filled["MAS", "MY305"]
#'
#' # The two ends of the interval
#' fill_missing(RG_gaps, fill = fill_trio(at = "lower"))["MAS", "MY305"]
#' fill_missing(RG_gaps, fill = fill_upper())["MAS", "MY305"]
#'
#' bend(RG_gaps, fill = fill_trio())
#'
#' @export
fill_trio <- function(at = c("middle", "lower", "upper", "random")) {
  at <- rlang::arg_match(at)

  new_fill_method(
    fill = function(mat, missing) {
      bounds <- trio_bounds(mat)
      # intervals that don't overlap: the gap between them
      low <- pmin(bounds$lower, bounds$upper)
      high <- pmax(bounds$lower, bounds$upper)

      values <- switch(
        at,
        middle = (low + high) / 2,
        lower = low,
        upper = high,
        random = {
          draw <- low + stats::runif(length(low)) * (high - low)
          # one value for both elements of a pair of traits
          draw[lower.tri(draw)] <- t(draw)[lower.tri(draw)]
          draw
        }
      )
      mat[missing] <- values[missing]
      mat
    }
  )
}

#' @rdname fill_trio
#' @export
fill_lower <- function() {
  fill_trio(at = "lower")
}

#' @rdname fill_trio
#' @export
fill_middle <- function() {
  fill_trio(at = "middle")
}

#' @rdname fill_trio
#' @export
fill_upper <- function() {
  fill_trio(at = "upper")
}
