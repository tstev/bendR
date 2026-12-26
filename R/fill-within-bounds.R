#' Keep a fill within the bounds of the known correlations
#'
#' Wraps a fill method so that its fills agree with the known correlations. A
#' filled value outside the interval of [correlation_bounds()] is moved to
#' the nearest bound, and a value inside it is left as it is. Use it with a
#' fill that doesn't look at the known elements around a missing one, such as
#' a mean from [fill_mean()], a prior value from [fill_value()] or a method
#' of your own.
#'
#' A mean or a prior value can contradict the known correlations. With
#' correlations of 0.8 between traits A and B and between B and C, the
#' correlation between A and C can't be below 0.28. A fill of 0 would make
#' bending move the two known correlations too; within the bounds the fill is
#' 0.28, and the estimates are disturbed less.
#'
#' Phenotypic correlations are often usable stand-ins for genetic ones
#' \insertCite{cheverud1988;textual}{bendR}; wrapping such a prior in
#' `fill_within_bounds()` keeps it within what the known genetic correlations
#' allow.
#'
#' The bounds come from the known elements only, as in
#' [correlation_bounds()], so the result doesn't depend on the order of the
#' traits. A fill within them is consistent with every trio of traits, though
#' the whole matrix may still need bending. `summary()` of the result of
#' [bend()] shows each fill with its bounds.
#'
#' @section Intervals that don't overlap:
#'
#' When the known correlations contradict each other, there is no interval to
#' keep the fill in, only a gap between intervals; see "Intervals that don't
#' overlap" in [correlation_bounds()]. A fill in the gap is left as it is, and
#' one outside it is moved to the nearer end of the gap. Every value in the
#' gap violates the trios equally little in total.
#'
#' @param fill The fill method to keep within the bounds, created by a
#'   `fill_*()` function or [new_fill_method()].
#'
#' @inherit new_fill_method return
#'
#' @family fill methods
#' @seealso [fill_trio()] to fill with the midpoint of the bounds.
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' # Assuming no correlation contradicts two known correlations of 0.8
#' mat <- matrix(c(1, 0.8, NA, 0.8, 1, 0.8, NA, 0.8, 1), nrow = 3)
#' fill_missing(mat, fill = fill_value(0), type = "R")[1, 3]
#' fill_missing(mat, fill = fill_within_bounds(fill_value(0)), type = "R")[1, 3]
#'
#' # Phenotypic correlations as prior values for missing genetic ones, kept
#' # within what the known genetic correlations allow
#' RG_gaps <- RG
#' RG_gaps["MAS", "ASCS"] <- RG_gaps["ASCS", "MAS"] <- NA
#' RP["MAS", "ASCS"]
#'
#' fit <- bend(
#'   RG_gaps,
#'   method = method_jorjani(),
#'   fill = fill_within_bounds(fill_value(RP)),
#'   type = "R"
#' )
#' summary(fit)$filled
#'
#' @export
fill_within_bounds <- function(fill) {
  check_inherits(fill, "bendR_fill", "a fill method")
  if (is.null(fill$fill)) {
    cli::cli_abort(
      c(
        "{.arg fill} must be a fill method that fills missing elements.",
        "x" = "{.code {call_label(fill$call)}} doesn't fill them."
      )
    )
  }

  new_fill_method(
    fill = function(mat, missing) {
      out <- call_plugin(
        fill$fill,
        "fill",
        fill$fill_args,
        list(mat = mat, missing = missing),
        "Can't fill the missing elements before keeping them within bounds.",
        fill$call
      )
      out <- check_filled_matrix(out, mat, missing, fill$call)

      bounds <- trio_bounds(mat)
      # intervals that don't overlap leave a gap between them, which a fill
      # is moved into in the same way
      low <- pmin(bounds$lower, bounds$upper)
      high <- pmax(bounds$lower, bounds$upper)
      out[missing] <- pmin(pmax(out, low), high)[missing]
      out
    }
  )
}
