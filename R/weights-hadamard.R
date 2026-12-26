#' Hadamard weighting
#'
#' Lets less reliable elements of the matrix change more than reliable ones
#' when bending, as described by \insertCite{jorjani2003;textual}{bendR}.
#' Supply exactly one of `multipliers`, `n` or `se`.
#'
#' The matrix you give and the matrix being bent are matched by their row and
#' column names if both have them, otherwise by position. For a correlation
#' matrix the diagonal isn't used, because it never changes.
#'
#' @section How the multipliers work:
#'
#' In each iteration an element moves a fraction of the way from its current
#' value to the target of the bend method. That fraction is its *multiplier*.
#' The next matrix is \eqn{M - (M - T) \odot W}, where \eqn{M} is the current
#' matrix, \eqn{T} the target, \eqn{W} the matrix of multipliers and \eqn{\odot}
#' the element-wise (Hadamard) product.
#'
#' A less reliable element has a larger multiplier, proportional to its sampling
#' variance. The multipliers are \eqn{1 / n} from `n` and \eqn{se^2} from `se`.
#'
#' With `scale = TRUE`, the multipliers are divided by the largest one, so the
#' least reliable element moves fully to the target. Only the ratios between
#' multipliers say something about reliability, and scaling speeds up
#' convergence. With `scale = FALSE` they are used as they are and must be at
#' most 1.
#'
#' @section Outlying weights:
#'
#' Because the multipliers are divided by the largest one, one outlying standard
#' error can freeze all other elements. The median standard error in `RG_SE` is
#' 0.07. If one of them were 24.1, a meaningless value for a correlation, a
#' typical element would get a multiplier of
#' \eqn{0.07^2 / 24.1^2 \approx 8 \times 10^{-6}}{0.07^2 / 24.1^2 = 8e-6} and
#' barely move. [bend()] then doesn't converge, and its warning says that one
#' very large weight may dominate the scaling.
#'
#' ```{r child = "man/rmd/se-outlier.Rmd"}
#' ```
#'
#' @section Standard errors of 0:
#'
#' An element with a standard error of 0 doesn't move, so the other elements
#' take all the change. That is right for an element that is known exactly, but
#' a 0 often comes from rounding. In `RP_SE`, rounded to two decimals, 30 of the
#' 91 standard errors are 0.00. Weighted with them, one correlation of `RP`
#' changes by
#' 0.13, against 0.03 without weights.
#'
#' ```{r child = "man/rmd/se-zero.Rmd"}
#' ```
#'
#' [bend()] says how many elements won't move.
#'
#' @section Filled elements:
#'
#' An element that was missing and has been filled (see [fill_missing()])
#' usually has no number of records or standard error, so its value in the
#' matrix you give isn't used and can be `NA`. It gets the multiplier
#' `fill_multiplier` instead.
#'
#' With the default of 1 it moves fully to the target, like the least reliable
#' estimate. Use a lower value for a fill you trust more, such as a published
#' estimate given with [fill_value()]. With 0 it stays as it was filled.
#'
#' @param multipliers A symmetric matrix the size of the matrix being bent, with
#'   how far each element moves towards the target. 0 keeps an element and 1
#'   moves it fully.
#' @param n A symmetric matrix the size of the matrix being bent, with the
#'   number of records behind each element, or another measure of reliability.
#' @param se A symmetric matrix the size of the matrix being bent, with the
#'   standard error of each element. An element with a standard error of 0 keeps
#'   its value.
#' @param scale If `TRUE`, divide the multipliers by their largest value.
#' @param fill_multiplier The multiplier of the elements that were missing
#'   and have been filled, a number between 0 and 1. See "Filled elements".
#'
#' @inherit new_weight_method return
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso `vignette("bendR")` shows weighted bending on an example matrix,
#'   and `vignette("weighting")` how to check and prepare the standard errors.
#'
#' @family weight methods
#'
#' @examples
#' bend(V, method_jorjani(), weights = weights_hadamard(n = W), type = "V")
#'
#' # The same bending: 1 / W scaled to a maximum of 1
#' bend(
#'   V,
#'   method_jorjani(),
#'   weights = weights_hadamard(multipliers = 1 / W),
#'   type = "V"
#' )
#'
#' # Cap an outlying standard error at a plausible maximum
#' se <- RG_SE
#' se["MAS", "MY305"] <- se["MY305", "MAS"] <- 24.1
#' bend(
#'   RG,
#'   method_jorjani(),
#'   weights = weights_hadamard(se = pmin(se, 0.3)),
#'   type = "R"
#' )
#'
#' # Standard errors of 0 from rounding to two decimals: floor them at 0.005
#' bend(
#'   RP,
#'   method = method_jorjani(),
#'   weights = weights_hadamard(se = pmax(RP_SE, 0.005)),
#'   type = "R"
#' )
#'
#' # A missing correlation has no standard error. It is filled, and moves
#' # fully to the target
#' RG_gaps <- RG
#' RG_SE_gaps <- RG_SE
#' RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA
#' RG_SE_gaps["MAS", "MY305"] <- RG_SE_gaps["MY305", "MAS"] <- NA
#' weights <- weights_hadamard(se = RG_SE_gaps)
#' bend(
#'   RG_gaps,
#'   method_jorjani(),
#'   weights = weights,
#'   fill = fill_mean(),
#'   type = "R"
#' )
#'
#' @export
weights_hadamard <- function(
  multipliers = NULL,
  n = NULL,
  se = NULL,
  scale = TRUE,
  fill_multiplier = 1
) {
  arg <- rlang::check_exclusive(multipliers, n, se)
  rlang::check_bool(scale)
  rlang::check_number_decimal(fill_multiplier, min = 0, max = 1)

  x <- switch(arg, multipliers = multipliers, n = n, se = se)

  # `NA` is accepted at the filled elements, which are only known in `init()`
  check_symmetric_matrix(x, allow_na = TRUE, arg = arg)
  check_numeric(x, allow_na = TRUE, arg = arg)
  check_non_negative(x, arg = arg)

  values <- switch(arg, multipliers = x, n = 1 / x, se = x^2)

  new_weight_method(
    init = function(mat, type, missing = NULL) {
      check_same_dim(values, mat, "{.arg {arg}}")

      filled <- filled_elements(missing, mat, values)
      known <- !filled

      n_na <- sum(is.na(x) & known & upper.tri(x, diag = TRUE))
      if (n_na > 0L) {
        abort_input(
          c(
            "{.arg {arg}} can't contain NA values, except at the missing elements of {.arg mat}.",
            "x" = "It is NA at {n_na} element{?s} that {?isn't/aren't} missing in {.arg mat}."
          )
        )
      }

      off_diagonal <- row(x) != col(x)
      if (identical(arg, "n") && any(x[known & off_diagonal] <= 0)) {
        abort_input("{.arg n} must be positive off the diagonal.")
      }

      if (identical(arg, "n") && identical(type, "V") && any(diag(x) <= 0)) {
        abort_input(
          "The diagonal of {.arg n} must be positive for a (co)variance matrix."
        )
      }

      # names are kept, so that `bend()` can match them to those of `mat`
      m <- values
      # the filled elements get their own multiplier, after the scaling
      m[filled] <- 0

      # the unit diagonal of a correlation matrix is known exactly. `bend()`
      # also sets it to 0; doing it here leaves it out of the scaling and
      # replaces 1 / 0 for a zero diagonal in `n`.
      if (identical(type, "R")) {
        diag(m) <- 0
      }

      if (scale) {
        if (max(m) == 0) {
          abort_input(
            c(
              "Can't scale multipliers that are all zero.",
              "i" = "Use {.code scale = FALSE} to keep the matrix unchanged."
            )
          )
        }
        m <- m / max(m)
      }

      m[filled] <- fill_multiplier
      m
    }
  )
}

# the filled elements of `mat` in the order of the rows and columns of the
# weights `values`, which `bend()` matches to `mat` by name when both have
# names. Without `missing`, as when `init()` is called directly, none.
filled_elements <- function(missing, mat, values) {
  if (is.null(missing)) {
    return(matrix(FALSE, nrow(values), ncol(values)))
  }

  from <- rownames(mat)
  to <- rownames(values)
  if (
    !is.null(from) &&
      !is.null(to) &&
      !identical(from, to) &&
      setequal(from, to) &&
      !anyDuplicated(to)
  ) {
    dimnames(missing) <- list(from, from)
    missing <- missing[to, to]
  }
  unname(missing)
}
