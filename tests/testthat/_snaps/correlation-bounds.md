# correlation_bounds() checks its input

    Code
      correlation_bounds(1:3)
    Condition <rlang_error>
      Error in `correlation_bounds()`:
      ! `mat` must be a matrix, not an integer vector.
    Code
      correlation_bounds(with_gaps(V))
    Condition <rlang_error>
      Error in `correlation_bounds()`:
      ! `mat` must be a correlation matrix.
      x Its diagonal must be 1, but is 100 for trait 1.

# correlation_bounds() warns about estimates outside [-1, 1]

    Code
      bounds <- correlation_bounds(mat)
    Condition <bendR_warning_out_of_range>
      Warning in `correlation_bounds()`:
      `mat` has 1 correlation outside [-1, 1]: [MAS, MET] = 1.2.
      i Check that it isn't an error in the input.

