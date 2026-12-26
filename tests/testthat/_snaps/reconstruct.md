# reconstruct() checks its input

    Code
      reconstruct(list(values = 1, vectors = diag(1)), 1)
    Condition <rlang_error>
      Error in `reconstruct()`:
      ! `eig` must be the result of `eigen()`, not a list.
    Code
      reconstruct(eig, 1:3)
    Condition <rlang_error>
      Error in `reconstruct()`:
      ! `values` must have one value per eigenvector.
      i `eig` has 5 eigenvectors.
      x `values` has length 3.
    Code
      reconstruct(eig, c(1, 2, NA, 4, 5))
    Condition <rlang_error>
      Error in `reconstruct()`:
      ! `values` can't contain NA values.
    Code
      reconstruct(eig, letters[1:5])
    Condition <rlang_error>
      Error in `reconstruct()`:
      ! `values` must be a numeric vector, not a character vector.

