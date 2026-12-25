#' Create a fill method
#'
#' A fill method proposes a value for each missing element (`NA`) of a matrix.
#' The methods all act on a correlation matrix. Use `new_fill_method()` to add
#' your own. [fill_trio()], [fill_mean()] and [fill_value()] are built the same
#' way.
#'
#' [bend()] and [fill_missing()] call `fill()` once, before bending, and only
#' when the matrix has missing elements. They check the pattern of missing
#' elements, put the matrix on the correlation scale and check what `fill()`
#' returns. An error inside `fill()`, or a result that fails these checks, is
#' reported with the `call` of the method, such as `fill_zero()`.
#' [bendR-extending] has the whole contract, including how to [force()] the
#' arguments of your method.
#'
#' @inheritSection bendR-extending The `fill()` function
#'
#' @param fill A function filling the missing elements. It has the argument
#'   `mat`, a correlation matrix with `NA` at the missing elements, and can
#'   have `missing`, a logical matrix that is `TRUE` at those elements. It
#'   returns the filled matrix.
#' @param call The call shown in messages about the fill method and stored
#'   in the result of [bend()]. The default, the call that created the
#'   method, such as `fill_zero()`, rarely needs changing.
#'
#' @return An object of class `bendR_fill`.
#'
#' @family extending bendR
#' @seealso [fill_missing()] to fill a matrix without bending it.
#'
#' @examples
#' RG_gaps <- RG
#' RG_gaps[1, 3] <- RG_gaps[3, 1] <- NA
#'
#' # The smallest possible method: missing correlations are 0
#' fill_zero <- function() {
#'   new_fill_method(
#'     fill = function(mat) {
#'       mat[is.na(mat)] <- 0
#'       mat
#'     }
#'   )
#' }
#'
#' bend(RG_gaps, method_jorjani(), fill = fill_zero(), type = "R")
#'
#' # The `missing` argument lets a method use only the known elements; see
#' # vignette("extending-bendR") for an example
#'
#' @export
new_fill_method <- function(fill, call = rlang::caller_call()) {
  # the call that created the method, for messages and the result
  if (is.null(call)) {
    call <- rlang::current_call()
  }
  # a call taken from the stack can carry a source reference, which would
  # print instead of the call
  attr(call, "srcref") <- NULL
  check_function_args(fill, required = "mat", optional = "missing")

  structure(
    list(
      fill = fill,
      fill_args = plugin_args(fill, c("mat", "missing")),
      call = call
    ),
    class = "bendR_fill"
  )
}

#' No filling
#'
#' `fill_none()` is the default of [bend()]. It doesn't fill missing elements,
#' so [bend()] stops with an error when the matrix has `NA`. Choose a fill
#' method, such as [fill_trio()], [fill_mean()] or [fill_value()], to say how
#' they are filled.
#'
#' @inherit new_fill_method return
#'
#' @family fill methods
#'
#' @examples
#' bend(V, method_jorjani(), fill = fill_none())
#'
#' @export
fill_none <- function() {
  # no `fill()`: `fill_matrix()` stops before calling it
  structure(
    list(fill = NULL, fill_args = NULL, call = quote(fill_none())),
    class = "bendR_fill"
  )
}

# fill the `missing` elements of `mat` with the fill method `fill`, on the
# correlation scale, and return the filled matrix on the scale of `mat`.
# Problems with `mat` are reported with `call`, those of the fill method with
# the call that created it.
fill_matrix <- function(mat, missing, type, fill, call) {
  if (is.null(fill$fill)) {
    cli::cli_abort(
      c(
        "{.arg mat} can't contain NA values.",
        "i" = "Use {.arg fill} to fill missing elements, e.g. {.code fill = fill_trio()}; see {.fn fill_missing}."
      ),
      call = call
    )
  }

  cor <- mat
  if (identical(type, "V")) {
    if (any(diag(mat) <= 0)) {
      cli::cli_abort(
        c(
          "Can't fill missing elements when a variance isn't positive.",
          "i" = "Missing elements are filled as correlations, which need the diagonal of {.arg mat} to be positive."
        ),
        call = call
      )
    }
    scale <- tcrossprod(sqrt(diag(mat)))
    cor <- mat / scale
    diag(cor) <- 1
  }

  out <- call_plugin(
    fill$fill,
    "fill",
    fill$fill_args,
    list(mat = cor, missing = missing),
    "Can't fill the missing elements.",
    fill$call
  )
  out <- check_filled_matrix(out, cor, missing, fill$call)

  if (identical(type, "V")) {
    out <- out * scale
  }
  # the known elements exactly as given, without rounding from the scaling
  out[!missing] <- mat[!missing]
  dimnames(out) <- dimnames(mat)
  out
}

# check the matrix returned by `fill()` against the correlation matrix `cor`
# it was given, and return it with symmetric filled values
check_filled_matrix <- function(out, cor, missing, call) {
  what <- function() {
    cli::format_inline("The matrix returned by {.fn fill} of the fill method")
  }

  if (is.matrix(out) && is.numeric(out) && identical(dim(out), dim(cor))) {
    left <- sum(is.na(out) & upper.tri(out))
    if (left > 0L) {
      cli::cli_abort(
        c(
          "{what()} can't contain NA values.",
          "x" = "{left} missing element{?s} {?wasn't/weren't} filled."
        ),
        call = call
      )
    }
  }
  check_returned_matrix(out, cor, what = what(), call = call)

  # each pair of traits counts once, whichever of its elements changed
  changed_at <- out != cor & !missing
  changed <- sum((changed_at | t(changed_at)) & upper.tri(out, diag = TRUE))
  if (changed > 0L) {
    cli::cli_abort(
      c(
        "{what()} must keep the known elements unchanged.",
        "x" = "It changed {changed} known element{?s}.",
        "i" = "A fill method only fills the missing elements; bending changes the others."
      ),
      call = call
    )
  }

  # the known elements equal those of `cor`, which is symmetric, so only the
  # filled ones can differ from their mirror image
  asymmetry <- max(abs(out - t(out))[missing])
  if (asymmetry > 100 * .Machine$double.eps) {
    cli::cli_abort(
      c(
        "{what()} must be symmetric.",
        "x" = "Two filled values of the same pair of traits differ by {format(asymmetry, digits = 3)}."
      ),
      call = call
    )
  }

  out_of_range <- abs(out) > 1 & missing & upper.tri(out)
  if (any(out_of_range)) {
    n <- sum(out_of_range)
    largest <- max(abs(out[out_of_range]))
    cli::cli_abort(
      c(
        "The values filled by {.code {call_label(call)}} must be correlations in [-1, 1].",
        "x" = "{n} filled value{?s} {?is/are} outside that range; the largest absolute value is {format(largest, digits = 4)}."
      ),
      call = call
    )
  }

  # guard against small asymmetries from floating point arithmetic
  symmetric <- (out + t(out)) / 2
  out[missing] <- symmetric[missing]
  out
}

# the missing elements of `mat` and the filled matrix, both `NULL` when
# nothing is missing
fill_input <- function(mat, type, fill, call) {
  if (!anyNA(mat)) {
    return(list(missing = NULL, filled = NULL))
  }

  missing <- is.na(mat)
  filled <- fill_matrix(mat, missing, type, fill, call)
  inform_filled(missing, fill)
  list(missing = missing, filled = filled)
}

# say that missing elements were filled: a filled value is an assumption,
# not an estimate
inform_filled <- function(missing, fill) {
  n <- count_missing(missing)
  cli::cli_inform(
    "Filled {n} missing element{?s} with {.code {call_label(fill$call)}}.",
    class = "bendR_message_filled"
  )
}
