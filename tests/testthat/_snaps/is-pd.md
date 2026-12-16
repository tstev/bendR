# is_pd() and is_pd2() need a numeric matrix with finite values

    Code
      is_pd(text)
    Condition
      Error in `is_pd()`:
      ! `A` must be a numeric vector, not a character matrix.
    Code
      is_pd2(text)
    Condition
      Error in `is_pd2()`:
      ! `A` must be a numeric vector, not a character matrix.
    Code
      is_pd(infinite)
    Condition
      Error in `is_pd()`:
      ! `A` can't contain infinite values.
    Code
      is_pd2(infinite)
    Condition
      Error in `is_pd2()`:
      ! `A` can't contain infinite values.

