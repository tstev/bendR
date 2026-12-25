# fill_trio() in the middle and at the two ends of the interval
trio_places <- function() {
  list(
    middle = fill_trio(),
    lower = fill_trio(at = "lower"),
    upper = fill_trio(at = "upper")
  )
}

two_weights <- function() {
  list(none = weights_none(), records = weights_hadamard(n = W))
}

two_se_weights <- function() {
  list(none = weights_none(), se = weights_hadamard(se = RG_SE))
}
