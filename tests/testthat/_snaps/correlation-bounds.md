# correlation_bounds() checks its input

    Code
      correlation_bounds(1:3)
    Condition
      Error in `correlation_bounds()`:
      ! `mat` must be a matrix, not an integer vector.
    Code
      correlation_bounds(with_gaps(V))
    Condition
      Error in `correlation_bounds()`:
      ! `mat` must be a correlation matrix.
      x Its diagonal must be 1, but is 100 for trait 1.

