# fill_missing() warns about estimates outside [-1, 1]

    Code
      filled <- fill_missing(mat, fill = fill_zero(), type = "R")
    Condition <bendR_warning_out_of_range>
      Warning in `fill_missing()`:
      `mat` has 1 correlation outside [-1, 1]: [MAS, MET] = 1.2.
      i Check that it isn't an error in the input.

# fill_missing() checks its arguments

    Code
      fill_missing(with_gaps(V))
    Condition <rlang_error>
      Error in `fill_missing()`:
      ! `fill` is absent but must be supplied.
    Code
      fill_missing(with_gaps(V), fill = "mean")
    Condition <rlang_error>
      Error in `fill_missing()`:
      ! `fill` must be a fill method, not the string "mean".
      i Use a call such as `fill_mean()`.
    Code
      fill_missing(1:3, fill = fill_zero())
    Condition <rlang_error>
      Error in `fill_missing()`:
      ! `mat` must be a matrix, not an integer vector.
    Code
      fill_missing(with_gaps(V), fill = fill_zero(), type = "C")
    Condition <rlang_error>
      Error in `fill_missing()`:
      ! `type` must be one of "R" or "V", not "C".

