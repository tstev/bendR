# What bending changed, for the print, summary, tidy and plot methods

# the matrix that bending started from: the input, or the filled matrix when
# elements were missing
bend_start <- function(x) {
  if (is.null(x$filled)) x$input else x$filled
}

# deviation statistics between `from` and `to` over the upper triangle, with
# or without the diagonal, and without the `missing` elements
deviation_stats <- function(from, to, diag, missing = NULL) {
  keep <- known_elements(from, diag, missing)
  if (!any(keep)) {
    return(NULL)
  }

  change <- (to - from)[keep]
  at <- largest_element(to - from, keep)

  list(
    aad = mean(abs(change)),
    rmsd = sqrt(mean(change^2)),
    max_change = abs((to - from)[at]),
    row = element_label(rownames(from), at[1]),
    col = element_label(colnames(from), at[2])
  )
}

# the Frobenius norm, relative Frobenius norm and spectral norm of the change
# from `mat`, with the change of the `missing` elements set to 0
change_norms <- function(x, mat, missing = NULL) {
  delta <- x - mat
  # filled elements have no estimate to change from
  if (!is.null(missing)) {
    delta[missing] <- 0
    mat[missing] <- 0
  }
  frobenius <- sqrt(sum(delta^2))
  size <- sqrt(sum(mat^2))
  ev <- eigen(delta, symmetric = TRUE, only.values = TRUE)$values
  spectral <- max(abs(ev))

  c(
    total = frobenius,
    relative = if (size > 0) frobenius / size else NA_real_,
    spectral = spectral
  )
}

# the changes in the variances of a `bend` result. NULL for a correlation
# matrix, and when a variance of the input isn't positive, as it then has no
# relative change
bend_variances <- function(x) {
  input <- bend_start(x)
  if (!identical(x$type, "V") || !all(diag(input) > 0)) {
    return(NULL)
  }

  variance_changes(input, x$result)
}

# the variances of `from` and `to` and their relative change, one row per
# trait; the names are those of the matrix, if they are unique
variance_changes <- function(from, to) {
  before <- unname(diag(from))
  after <- unname(diag(to))
  names <- rownames(from)

  data.frame(
    before = before,
    after = after,
    relative = (after - before) / before,
    row.names = if (!anyDuplicated(names)) names
  )
}

# check the standard errors `se` of a bend result, and put them in the order of
# its matrix. They may be NA where they aren't used: at the filled elements, and
# on the diagonal of a correlation matrix
match_se <- function(se, object, call = rlang::caller_env()) {
  check_symmetric_matrix(se, allow_na = TRUE, call = call)
  check_numeric(se, allow_na = TRUE, call = call)
  if (any(se < 0, na.rm = TRUE)) {
    cli::cli_abort("{.arg se} can't contain negative values.", call = call)
  }

  mat <- object$input
  if (!identical(dim(se), dim(mat))) {
    cli::cli_abort(
      c(
        "{.arg se} must have the same dimensions as the bent matrix.",
        "i" = "The bent matrix is a {nrow(mat)}x{ncol(mat)} matrix.",
        "x" = "{.arg se} is a {nrow(se)}x{ncol(se)} matrix."
      ),
      call = call
    )
  }
  se <- match_names(
    se,
    mat,
    call,
    what = "{.arg se}",
    target = "the bent matrix"
  )

  used <- known_elements(mat, identical(object$type, "V"), object$missing)
  n_na <- sum(is.na(se) & used)
  if (n_na > 0L) {
    cli::cli_abort(
      c(
        "{.arg se} can't contain NA values, except at the filled elements.",
        "x" = "It is NA at {n_na} element{?s} that {?wasn't/weren't} filled."
      ),
      call = call
    )
  }

  se
}

# the changes from `from` to `to` in standard errors, over the same elements as
# deviation_stats(). Elements with a standard error of 0 are counted apart
se_stats <- function(from, to, se, diag, missing = NULL) {
  keep <- known_elements(from, diag, missing)
  if (!any(keep)) {
    return(NULL)
  }

  change <- abs(to - from)
  zero <- keep & se == 0
  positive <- keep & se > 0
  over <- function(limit) {
    sum(more_than(change[positive] / se[positive], limit))
  }
  # rounding error is no change either, relative to the size of the traits
  size <- sqrt(abs(diag(from)))
  moved <- zero & change > 64 * .Machine$double.eps * outer(size, size)

  at <- if (any(positive)) largest_element(change / se, positive)
  list(
    n = sum(positive),
    over_1 = over(1),
    over_2 = over(2),
    rmsd = if (any(positive)) {
      sqrt(mean((change[positive] / se[positive])^2))
    } else {
      NA_real_
    },
    max_change = if (is.null(at)) NA_real_ else (change / se)[at],
    row = if (is.null(at)) NA else element_label(rownames(from), at[1]),
    col = if (is.null(at)) NA else element_label(colnames(from), at[2]),
    n_zero = sum(zero),
    n_zero_moved = sum(moved),
    max_zero_change = if (any(zero)) max(change[zero]) else NA_real_
  )
}

# with rounded input, a change of exactly 2 standard errors is common, and
# rounding error must not count it as more
more_than <- function(ratio, limit) {
  ratio > limit * (1 + 1e-8)
}
