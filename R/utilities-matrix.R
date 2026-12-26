# The elements, names and eigenvalues of a symmetric matrix

eigenvalues <- function(x) {
  eigen(x, symmetric = TRUE, only.values = TRUE)$values
}

# the matrix of `x` with its eigenvalues floored at `floor`, as a bend method
# that floors and reconstructs does; see reconstruct()
floor_eigenvalues <- function(x, floor) {
  eig <- eigen(x, symmetric = TRUE)
  reconstruct(eig, pmax(eig$values, floor))
}

# largest / smallest eigenvalue; NA when the matrix isn't positive-definite
condition_number <- function(values) {
  ev_min <- min(values)
  if (ev_min <= 0) {
    return(NA_real_)
  }
  max(values) / ev_min
}

# the elements of the upper triangle that weren't filled, with or without the
# diagonal
known_elements <- function(mat, diag, missing = NULL) {
  keep <- upper.tri(mat, diag = diag)
  if (is.null(missing)) keep else keep & !missing
}

# the row and column, as a one-row matrix, of the largest of the changes
# `change` among the elements `keep`
largest_element <- function(change, keep) {
  # positions in column-major order
  index <- which(keep)
  arrayInd(index[first_largest(abs(change[keep]))], dim(change))
}

# the first of the largest values, treating values equal up to rounding as
# ties, so the reported location doesn't depend on the platform
first_largest <- function(size) {
  which(size >= max(size) * (1 - sqrt(.Machine$double.eps)))[1]
}

# whether a relative change, or that of a correlation, is more than rounding
# error; the same limit as bend_stalled()
changed <- function(change) {
  any(changed_each(change))
}

changed_each <- function(change) {
  abs(change) > 64 * .Machine$double.eps
}

# the number of missing (or fixed) elements, counting each pair of traits once
count_missing <- function(missing) {
  if (is.null(missing)) {
    return(0L)
  }

  sum(missing & upper.tri(missing))
}

# the names of rows or columns `i`, or their numbers without names
element_label <- function(names, i) {
  if (is.null(names)) i else names[i]
}

# "[MAS, MY305]" for each row of `where`, a matrix of row and column numbers
element_labels <- function(mat, where) {
  sprintf(
    "[%s, %s]",
    element_label(rownames(mat), where[, 1]),
    element_label(colnames(mat), where[, 2])
  )
}

# the names of the traits, or their indices when `mat` has no dimnames
matrix_labels <- function(mat) {
  labels <- rownames(mat) %||% colnames(mat) %||% seq_len(nrow(mat))
  make.unique(as.character(labels))
}

# `what` and `target` name `x` and `mat` in the error
check_same_dim <- function(
  x,
  mat,
  what,
  target = "{.arg mat}",
  call = NULL,
  .envir = parent.frame()
) {
  if (identical(dim(x), dim(mat))) {
    return(invisible(NULL))
  }

  what <- cli::format_inline(what, .envir = .envir)
  target <- cli::format_inline(target)
  abort_input(
    c(
      paste(what, "must have the same dimensions as", paste0(target, ".")),
      "x" = "It is a {nrow(x)}x{ncol(x)} matrix, not {nrow(mat)}x{ncol(mat)}."
    ),
    call = call
  )
}

# put the multipliers `w` in the order of the rows and columns of `mat` when
# both have names; otherwise they are matched by position. Symmetric
# matrices have the same row and column names. `what` and `target` name `w` and
# `mat` in the error.
match_names <- function(
  w,
  mat,
  what,
  call = NULL,
  target = "{.arg mat}"
) {
  check_same_dim(w, mat, what, target, call)
  names_w <- rownames(w)
  names_mat <- rownames(mat)
  if (is.null(names_w) || is.null(names_mat) || identical(names_w, names_mat)) {
    return(w)
  }

  if (
    setequal(names_w, names_mat) &&
      !anyDuplicated(names_w) &&
      !anyDuplicated(names_mat)
  ) {
    return(w[names_mat, names_mat])
  }

  only_one <- union(setdiff(names_w, names_mat), setdiff(names_mat, names_w))
  abort_input(
    c(
      paste(
        cli::format_inline(what),
        "must have the same row and column names as",
        paste0(target, ", in any order.")
      ),
      "x" = if (length(only_one)) {
        "Names in only one of them: {.val {only_one}}."
      } else {
        "Names appear more than once."
      },
      "i" = "Remove the names of one of them to match by position."
    ),
    call = call
  )
}

# a matrix as correlations; those of a trait without a positive variance don't
# exist, and are NA
as_correlations <- function(mat, type) {
  if (identical(type, "R")) {
    return(mat)
  }
  variances <- diag(mat)
  variances[variances <= 0] <- NA_real_
  mat / sqrt(outer(variances, variances))
}
