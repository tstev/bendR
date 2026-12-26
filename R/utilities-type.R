# The type of a matrix: a correlation matrix (`"R"`) or a (co)variance
# matrix (`"V"`), given or detected from its known elements

resolve_type <- function(mat, type, call, hint = NULL) {
  # a single string first: `arg_match()` takes the first of several values
  rlang::check_string(type, allow_null = TRUE, call = call)
  if (!is.null(type)) {
    type <- rlang::arg_match(type, c("R", "V"), error_call = call)
  }
  if (is.null(type)) {
    type <- if (is_correlation_matrix(mat)) "R" else "V"
    if (identical(type, "R")) {
      inform_correlation_type()
    }
  }
  # a correlation matrix may have estimates outside [-1, 1], which bending
  # brings back into range
  if (identical(type, "R")) {
    check_correlation_matrix(
      mat,
      allow_out_of_range = TRUE,
      allow_na = TRUE,
      hint = "Use {.code type = \"V\"} for a (co)variance matrix.",
      arg = "mat",
      call = call
    )
    warn_out_of_range(mat, call, hint)
  }
  type
}

# the diagonal alone decides the type: a correlation matrix has a unit
# diagonal. Off-diagonal values outside [-1, 1] don't decide, because a
# correlation matrix can have estimates there, and with a unit diagonal a
# (co)variance outside [-1, 1] isn't possible either
is_correlation_matrix <- function(x) {
  has_unit_diagonal(x)
}

has_unit_diagonal <- function(x) {
  isTRUE(all.equal(unname(diag(x)), rep(1, nrow(x))))
}

# warn that a correlation matrix has estimates outside [-1, 1]: they can be
# errors in the input. A caller that bends can add a hint about it, such as
# bend() saying that bending brings them into range
warn_out_of_range <- function(mat, call, hint = NULL) {
  out <- which(abs(mat) > 1 & upper.tri(mat), arr.ind = TRUE)
  n <- nrow(out)
  if (n == 0L) {
    return(invisible(NULL))
  }

  elements <- cli::cli_vec(
    sprintf(
      "[%s, %s] = %s",
      element_label(rownames(mat), out[, 1]),
      element_label(colnames(mat), out[, 2]),
      format(mat[out], digits = 3)
    ),
    list("vec-trunc" = 5, "vec-trunc-style" = "head")
  )

  cli::cli_warn(
    c(
      "{.arg mat} has {n} correlation{?s} outside [-1, 1]: {elements}.",
      "i" = hint,
      "i" = "Check that {cli::qty(n)}{?it isn't an error/they aren't errors} in the input."
    ),
    class = "bendR_warning_out_of_range",
    call = call
  )
}

# say that `bend()` detected a correlation matrix, which keeps its unit
# diagonal; a (co)variance matrix is the default and isn't announced
inform_correlation_type <- function() {
  cli::cli_inform(
    c(
      "Treating {.arg mat} as a correlation matrix, because its diagonal is 1.",
      "i" = "Set {.code type = \"R\"} to confirm this, or {.code type = \"V\"} for a (co)variance matrix."
    ),
    class = "bendR_message_type"
  )
}
