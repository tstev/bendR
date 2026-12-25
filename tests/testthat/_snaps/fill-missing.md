# fill_missing() checks its arguments

    Code
      fill_missing(with_gaps(V))
    Condition
      Error in `fill_missing()`:
      ! `fill` is absent but must be supplied.
    Code
      fill_missing(with_gaps(V), fill = "mean")
    Condition
      Error in `fill_missing()`:
      ! `fill` must be a fill method, not the string "mean".
      i Use a call such as `fill_mean()`.
    Code
      fill_missing(1:3, fill = fill_zero())
    Condition
      Error in `fill_missing()`:
      ! `mat` must be a matrix, not an integer vector.
    Code
      fill_missing(with_gaps(V), fill = fill_zero(), type = "C")
    Condition
      Error in `fill_missing()`:
      ! `type` must be one of "R" or "V", not "C".

