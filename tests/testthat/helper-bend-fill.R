# The smallest fill method: missing correlations are 0
fill_zero <- function() {
  new_fill_method(
    fill = function(mat) {
      mat[is.na(mat)] <- 0
      mat
    }
  )
}

# A fill method whose `fill()` returns `fn(mat, missing)`
fill_returning <- function(fn) {
  new_fill_method(fill = fn)
}
