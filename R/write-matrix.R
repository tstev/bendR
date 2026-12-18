#' Write a matrix to a file as its lower triangle
#'
#' Writes a symmetric matrix, such as a bent matrix, to a text file that other
#' software can read, for example as the (co)variance matrix of a mixed model.
#' The values are rounded, and `write_matrix()` checks that the matrix is
#' still positive-definite as it is written.
#'
#' @section Forms:
#'
#' * `"lower"`: the full lower triangle. Line `i` has the `i` values of row
#'   `i`, from the first column to the diagonal, separated by spaces.
#' * `"sparse"`: one line per element of the lower triangle, with the row
#'   number, the column number and the value. Elements that are 0 are left
#'   out.
#'
#' Traits are numbered by their position in the matrix; names are not written.
#' Values are in fixed notation, without exponents.
#'
#' @section Digits:
#'
#' Rounding can undo a bend; see "Rounding the result" in [bend_control()].
#' The digits are, in this order:
#'
#' 1. `digits` and `rounding` as given here.
#' 2. Those of the bend, when `x` is a [bend()] result made with
#'    `bend_control(digits = )`. What is written is then what `bend()`
#'    checked.
#' 3. 6 digits, with a message. They are decimals for a correlation matrix
#'    and significant digits for a (co)variance matrix.
#'
#' Whatever the digits, `write_matrix()` warns when the matrix as written is
#' not positive-definite. This also covers a matrix that [bend()] didn't
#' check, such as a (co)variance matrix made with [cor2cov()] from a bent
#' correlation matrix.
#'
#' @param x A [bend()] result, or a symmetric numeric matrix.
#' @param file The path of the file to write.
#' @param form `"lower"` for the full lower triangle or `"sparse"` for lines
#'   of row, column and value. See "Forms".
#' @param digits The number of digits to write, a whole number of at least 0,
#'   or `NULL` (the default) to take it from `x`. Significant digits go up to
#'   22. See "Digits".
#' @param rounding What `digits` counts, `"decimals"` or `"significant"`
#'   digits, or `NULL` (the default) to take it from `x`.
#'
#' @return `file`, invisibly.
#'
#' @family bending functions
#'
#' @examples
#' fit <- bend(
#'   V,
#'   method = method_scaled_clip(),
#'   control = bend_control(digits = 4)
#' )
#'
#' file <- tempfile(fileext = ".txt")
#' write_matrix(fit, file)
#' writeLines(readLines(file))
#'
#' write_matrix(fit, file, form = "sparse")
#' writeLines(readLines(file))
#'
#' @export
write_matrix <- function(
  x,
  file,
  form = c("lower", "sparse"),
  digits = NULL,
  rounding = NULL
) {
  control <- NULL
  type <- NULL
  if (inherits(x, "bend")) {
    control <- x$control
    type <- x$type
    x <- x$result
  }
  check_symmetric_matrix(x)
  check_numeric(x)
  rlang::check_string(file)
  form <- rlang::arg_match(form)
  rlang::check_string(rounding, allow_null = TRUE)
  if (!is.null(rounding)) {
    rounding <- rlang::arg_match(rounding, c("decimals", "significant"))
  }

  if (is.null(type)) {
    type <- if (is_correlation_matrix(x)) "R" else "V"
  }
  by_type <- if (identical(type, "R")) "decimals" else "significant"

  if (is.null(digits)) {
    digits <- control$digits
    rounding <- rounding %||% control$rounding
  }
  rounding <- rounding %||% by_type
  if (is.null(digits)) {
    digits <- 6L
    cli::cli_inform(
      c(
        "Writing the matrix with {rounding_label(digits, rounding)}.",
        "i" = "Choose the digits with {.arg digits} here, or bend with {.code bend_control(digits = )} so that the result is checked as it is written."
      ),
      class = "bendR_message_digits"
    )
  }
  digits <- check_digits(digits, rounding)

  written <- if (identical(rounding, "significant")) {
    signif(x, digits)
  } else {
    round(x, digits)
  }

  if (!is_pd(written)) {
    cli::cli_warn(
      c(
        "The matrix isn't positive-definite as written with {rounding_label(digits, rounding)}.",
        "i" = "Write more digits, or bend with {.code bend_control(digits = )} and a bend method whose floor fits the rounding; see {.fn bend_control}."
      ),
      class = "bendR_warning_not_pd_as_written"
    )
  }

  writeLines(matrix_lines(written, form, digits, rounding), file)
  invisible(file)
}

# the lines of the file: the lower triangle of `x`, already rounded
matrix_lines <- function(x, form, digits, rounding) {
  # `x` is already rounded; format it with the same digits that were checked,
  # so that the file holds the matrix that was tested
  values <- if (identical(rounding, "significant")) {
    vapply(x, format, character(1), digits = digits, scientific = FALSE)
  } else {
    formatC(x, digits = digits, format = "f")
  }
  values <- matrix(values, nrow = nrow(x))

  if (identical(form, "lower")) {
    return(vapply(
      seq_len(nrow(x)),
      \(i) paste(values[i, seq_len(i)], collapse = " "),
      character(1)
    ))
  }

  keep <- which(lower.tri(x, diag = TRUE) & x != 0, arr.ind = TRUE)
  keep <- keep[order(keep[, "row"], keep[, "col"]), , drop = FALSE]
  paste(keep[, "row"], keep[, "col"], values[keep])
}
