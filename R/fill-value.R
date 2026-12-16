#' Fill missing elements with given values
#'
#' Fills each missing element with a value you supply: one number for all of
#' them, or a matrix with a value for each, e.g. estimates of the same
#' correlations published for another population.
#'
#' The values are correlations, also when the matrix that is filled is a
#' (co)variance matrix: [bend()] fills on the correlation scale and scales the
#' filled values with the standard deviations of the traits. Convert the result
#' of [fill_missing()] with `stats::cov2cor()` before you edit one of its
#' filled elements and supply it here.
#'
#' A matrix of values is only used at the missing elements, so it may be
#' `NA` anywhere else. When it and the matrix that is filled both have row
#' and column names, they are matched by name, otherwise by position.
#'
#' A supplied value can contradict the known correlations; wrap the method
#' in [fill_within_bounds()] to keep it within what they allow.
#'
#' A supplied value is an assumption, not an estimate from your data. Report
#' which elements were filled and where the values come from.
#'
#' @param value A single number in \[-1, 1\], or a symmetric numeric matrix of
#'   correlations with the dimensions of the matrix that is filled.
#'
#' @inherit new_fill_method return
#'
#' @family fill methods
#'
#' @examples
#' RG_gaps <- RG
#' RG_gaps[1, 3] <- RG_gaps[3, 1] <- NA
#'
#' # Missing correlations are 0
#' bend(RG_gaps, fill = fill_value(0), type = "R")
#'
#' # A value for each missing element; here, the phenotypic correlation
#' prior <- RP
#' filled <- fill_missing(RG_gaps, fill = fill_value(prior), type = "R")
#' filled[1, 3]
#'
#' # Change a filled value by hand, then bend with it
#' filled <- fill_missing(RG_gaps, fill = fill_mean(), type = "R")
#' filled[1, 3] <- filled[3, 1] <- 0.2
#' bend(RG_gaps, fill = fill_value(filled), type = "R")
#'
#' # For a (co)variance matrix, edit correlations of its filled result
#' V_gaps <- V
#' V_gaps[1, 3] <- V_gaps[3, 1] <- NA
#' cors <- stats::cov2cor(fill_missing(V_gaps, fill = fill_mean(), type = "V"))
#' cors[1, 3] <- cors[3, 1] <- 0.2
#' bend(V_gaps, fill = fill_value(cors), type = "V")
#'
#' @export
fill_value <- function(value = 0) {
  if (is.matrix(value)) {
    check_symmetric_matrix(value, allow_na = TRUE)
    check_numeric(value, allow_na = TRUE)
  } else {
    rlang::check_number_decimal(value, min = -1, max = 1)
  }

  new_fill_method(
    fill = function(mat, missing) {
      if (!is.matrix(value)) {
        mat[missing] <- value
        return(mat)
      }

      if (!identical(dim(value), dim(mat))) {
        cli::cli_abort(
          c(
            "{.arg value} must have the same dimensions as {.arg mat}.",
            "i" = "{.arg mat} is a {nrow(mat)}x{ncol(mat)} matrix.",
            "x" = "{.arg value} is a {nrow(value)}x{ncol(value)} matrix."
          )
        )
      }

      values <- match_names(
        value,
        mat,
        rlang::current_env(),
        what = "{.arg value}"
      )
      n_na <- sum(is.na(values) & missing & upper.tri(mat))
      if (n_na > 0L) {
        cli::cli_abort(
          c(
            "{.arg value} must have a value for every missing element of {.arg mat}.",
            "x" = "It is NA at {n_na} missing element{?s}."
          )
        )
      }

      mat[missing] <- values[missing]
      mat
    }
  )
}
