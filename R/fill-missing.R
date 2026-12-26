#' Fill the missing elements of a matrix
#'
#' Fills the missing elements (`NA`) of a symmetric (co)variance or
#' correlation matrix with a fill method, without bending it. It does exactly
#' what [bend()] does with its `fill` argument before the first iteration, so
#' use it to look at the filled values before you bend.
#'
#' @section Missing elements:
#'
#' A matrix assembled from separate analyses often lacks elements, such as the
#' genetic correlation between two traits that were never analysed together.
#' Bending can't supply them, because it knows nothing about the traits. A
#' fill method proposes a value from the known elements or from prior
#' information you supply:
#'
#' * [fill_trio()]: the midpoint of the interval that the known correlations
#'   allow, from [correlation_bounds()].
#' * [fill_mean()]: the mean of the known correlations, overall or by pair of
#'   trait groups.
#' * [fill_value()]: a constant, or values you supply, such as published
#'   estimates.
#' * [new_fill_method()]: a method of your own.
#'
#' [fill_within_bounds()] wraps any of them to keep its fills within the
#' interval that the known correlations allow.
#'
#' Only off-diagonal elements can be missing, and when element `[i, j]` is
#' missing, `[j, i]` must be too. Filling works on the correlation scale. A
#' (co)variance matrix is filled as correlations, which are scaled with the
#' standard deviations of the traits, so its variances must be positive.
#'
#' ```{r child = "man/rmd/filled-assumption.Rmd"}
#' ```
#'
#' Bending moves a filled value like any other element, as far as a
#' positive-definite matrix requires. [bend_sensitivity()] shows how much the
#' bent matrix depends on the fill.
#'
#' @section Bending a filled matrix:
#'
#' To bend, give [bend()] the matrix with its missing elements and the fill
#' method, `bend(mat, fill = fill_mean())`, not the result of `fill_missing()`.
#' [bend()] then knows which elements were filled, keeps them apart in its
#' result, and leaves them out of the distance between the result and the
#' input. [bend()] considers a matrix that is already filled to be complete
#' and treats all of its elements as estimates.
#'
#' @inheritParams bend
#' @param mat A symmetric numeric matrix (covariance or correlation), with
#'   `NA` at the missing elements.
#' @param fill A fill method, created by a `fill_*()` function or
#'   [new_fill_method()].
#'
#' @return The filled matrix, on the scale of `mat`. When elements were filled,
#'   it has an attribute `"missing"`, a logical matrix that is `TRUE` for the
#'   elements that were missing. Without missing elements, `mat` is returned
#'   as-is.
#'
#' @family fill methods
#' @family bending functions
#'
#' @examples
#' RG_gaps <- RG
#' RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA
#'
#' filled <- fill_missing(RG_gaps, fill = fill_mean(), type = "R")
#' filled["MAS", "MY305"]
#' RG["MAS", "MY305"]
#' which(attr(filled, "missing"), arr.ind = TRUE)
#'
#' # Bend the matrix with its missing elements, so that `bend()` knows which
#' # elements were filled
#' fit <- bend(RG_gaps, method_jorjani(), fill = fill_mean(), type = "R")
#' fit$filled["MAS", "MY305"]
#' fit$result["MAS", "MY305"]
#'
#' # Change a filled value by hand before bending
#' filled["MAS", "MY305"] <- filled["MY305", "MAS"] <- 0.1
#' bend(RG_gaps, method_jorjani(), fill = fill_value(filled), type = "R")
#'
#' # A (co)variance matrix is filled on the correlation scale too, so convert
#' # its filled result before changing a value in correlation units
#' V_gaps <- V
#' V_gaps[1, 3] <- V_gaps[3, 1] <- NA
#' filled_v <- fill_missing(V_gaps, fill = fill_mean(), type = "V")
#' cors <- stats::cov2cor(filled_v)
#' cors[1, 3] <- cors[3, 1] <- 0.2
#' bend(V_gaps, method_jorjani(), fill = fill_value(cors), type = "V")
#'
#' @export
fill_missing <- function(mat, fill, type = NULL) {
  rlang::check_required(fill)
  input <- mat
  check_partial_matrix(mat)
  check_inherits(fill, "bendR_fill", "a fill method")

  call <- rlang::current_env()
  type <- resolve_type(mat, type, call)
  out <- fill_input(mat, type, fill, call)

  if (is.null(out$filled)) {
    return(input)
  }

  structure(out$filled, missing = out$missing)
}
