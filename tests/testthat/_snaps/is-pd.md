# is_pd() and is_pd2() need a numeric matrix with finite values

    Code
      is_pd(text)
    Condition <rlang_error>
      Error in `is_pd()`:
      ! `mat` must be a numeric matrix, not a character matrix.
    Code
      is_pd2(text)
    Condition <rlang_error>
      Error in `is_pd2()`:
      ! `mat` must be a numeric matrix, not a character matrix.
    Code
      is_pd(matrix(numeric(), 0, 0))
    Condition <rlang_error>
      Error in `is_pd()`:
      ! `mat` must have at least one row and column.
    Code
      is_pd(infinite)
    Condition <rlang_error>
      Error in `is_pd()`:
      ! `mat` can't contain infinite values.
    Code
      is_pd2(infinite)
    Condition <rlang_error>
      Error in `is_pd2()`:
      ! `mat` can't contain infinite values.

