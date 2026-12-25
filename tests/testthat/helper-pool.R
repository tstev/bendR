# all bivariate analyses of the components in `truth`, without estimation error
exact_parts <- function(truth, trait_of = identity) {
  traits <- rownames(truth[[length(truth)]])
  pairs <- utils::combn(traits, 2, simplify = FALSE)
  lapply(pairs, function(pair) {
    lapply(truth, function(s) {
      own <- trait_of(rownames(s)) %in% pair
      s[own, own]
    })
  })
}

pd_matrix <- function(names, variances, correlation) {
  k <- length(names)
  r <- matrix(correlation, k, k, dimnames = list(names, names))
  diag(r) <- 1
  r * tcrossprod(sqrt(rep_len(variances, k)))
}

# three bivariate analyses that contradict each other
contradicting_parts <- function() {
  part <- function(a, b, r) {
    list(
      line = pd_matrix(c(a, b), 0.4, r),
      plot = pd_matrix(c(a, b), 0.6, 0.2)
    )
  }
  list(part("a", "b", 0.9), part("a", "c", 0.2), part("b", "c", 0.8))
}
