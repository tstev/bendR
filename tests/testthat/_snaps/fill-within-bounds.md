# fill_within_bounds() checks its fill method and what it returns

    Code
      fill_within_bounds("mean")
    Condition <rlang_error>
      Error in `fill_within_bounds()`:
      ! `fill` must be a fill method, not the string "mean".
      i Use a call such as `fill_mean()`.
    Code
      fill_within_bounds(fill_none())
    Condition <rlang_error>
      Error in `fill_within_bounds()`:
      ! `fill` must be a fill method that fills missing elements.
      x `fill_none()` doesn't fill them.
    Code
      bend(with_gaps(V), method_jorjani(), fill = fill_within_bounds(fill_returning(
        function(mat) mat)))
    Condition <rlang_error>
      Error in `fill_within_bounds()`:
      ! Can't fill the missing elements.
      Caused by error in `fill_returning()`:
      ! The matrix returned by `fill()` of the fill method can't contain NA values.
      x 1 missing element wasn't filled.
    Code
      bend(with_gaps(V), method = method_jorjani(), fill = fill_within_bounds(
        fill_returning(function(mat) stop("Not today."))))
    Condition <rlang_error>
      Error in `fill_within_bounds()`:
      ! Can't fill the missing elements.
      Caused by error in `fill_returning()`:
      ! Can't fill the missing elements before keeping them within bounds.
      Caused by error in `fill()`:
      ! Not today.

