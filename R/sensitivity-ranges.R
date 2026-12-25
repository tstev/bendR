# How far the results of bend_sensitivity() lie apart

# the range of each bent correlation: over all bends, and for each varied
# argument over the bends that differ in it only
bend_ranges <- function(results, bends, varied) {
  cors <- lapply(results, function(x) {
    if (all(diag(x) > 0)) stats::cov2cor(x) else x * NA_real_
  })

  # an array built by hand: `simplify2array()` drops the dimensions of 1x1
  # matrices
  p <- nrow(cors[[1L]])
  range_over <- function(rows) {
    stack <- array(unlist(cors[rows]), dim = c(p, p, length(rows)))
    apply(stack, c(1, 2), max) - apply(stack, c(1, 2), min)
  }

  out <- list(all = range_over(seq_along(cors)))
  for (arg in varied) {
    others <- setdiff(names(bends), arg)
    at_reference <- rowSums(bends[others] != 1L) == 0L
    out[[arg]] <- range_over(which(at_reference))
  }
  out
}

# for each trait, the variance in the reference bend and the range of its
# bent variance relative to it: over all bends, and for each varied argument
# over the bends that differ in it only
variance_ranges <- function(results, bends, varied, names) {
  # a matrix built by hand: `vapply()` returns a vector for a single trait
  variances <- matrix(
    unlist(lapply(results, diag)),
    nrow = nrow(results[[1L]])
  )
  reference <- variances[, 1L]

  range_over <- function(rows) {
    part <- variances[, rows, drop = FALSE]
    (apply(part, 1, max) - apply(part, 1, min)) / reference
  }

  out <- data.frame(
    reference = reference,
    all = range_over(seq_len(ncol(variances))),
    row.names = if (!anyDuplicated(names)) names
  )
  for (arg in varied) {
    others <- setdiff(c("method", "weights", "fill", "control"), arg)
    at_reference <- rowSums(bends[others] != 1L) == 0L
    out[[arg]] <- range_over(which(at_reference))
  }
  out
}
