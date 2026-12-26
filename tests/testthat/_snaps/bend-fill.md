# the fill function is checked when a fill method is created

    Code
      new_fill_method(fill = 1)
    Condition <rlang_error>
      Error in `new_fill_method()`:
      ! `fill` must be a function, not the number 1.
    Code
      new_fill_method(fill = function(x) x)
    Condition <rlang_error>
      Error in `new_fill_method()`:
      ! `fill` must be a function that `bend()` can call.
      x It lacks the argument `mat`.
      x It requires the argument `x`, which `bend()` doesn't supply.
      i It must have `mat` and can have `missing`.
    Code
      new_fill_method(fill = function(mat, type) mat)
    Condition <rlang_error>
      Error in `new_fill_method()`:
      ! `fill` must be a function that `bend()` can call.
      x It requires the argument `type`, which `bend()` doesn't supply.
      i It must have `mat` and can have `missing`.

# the default, fill_none(), doesn't accept missing elements

    Code
      bend(with_gaps(V), method_jorjani())
    Condition <rlang_error>
      Error in `bend()`:
      ! `mat` can't contain NA values.
      i Use `fill` to fill missing elements, e.g. `fill = fill_trio()`; see `fill_missing()`.
    Code
      fill_missing(with_gaps(V), fill = fill_none())
    Condition <rlang_error>
      Error in `fill_missing()`:
      ! `mat` can't contain NA values.
      i Use `fill` to fill missing elements, e.g. `fill = fill_trio()`; see `fill_missing()`.

# the pattern of missing elements is checked

    Code
      bend(one_sided, method_jorjani(), fill = fill_zero())
    Condition <rlang_error>
      Error in `bend()`:
      ! The missing elements of `mat` must be symmetric.
      x `mat[3, 1]` is NA, but `mat[1, 3]` isn't.
    Code
      bend(diagonal, method_jorjani(), fill = fill_zero())
    Condition <rlang_error>
      Error in `bend()`:
      ! The diagonal of `mat` can't contain NA values.
      x The diagonal is NA for trait 2.
      i Only off-diagonal elements can be filled.
    Code
      bend(not_positive, method_jorjani(), fill = fill_zero())
    Condition <bendR_error_input>
      Error in `bend()`:
      ! Can't fill missing elements when a variance isn't positive.
      x The variance of trait 2 isn't positive.
      i Missing elements are filled as correlations, which need positive variances.

# the result of fill() is checked

    Code
      bend(gaps, method_jorjani(), fill = fill_returning(function(mat) mat))
    Condition <rlang_error>
      Error in `fill_returning()`:
      ! The matrix returned by `fill()` of the fill method can't contain NA values.
      x 1 missing element wasn't filled.
    Code
      bend(gaps, method_jorjani(), fill = fill_returning(function(mat) "a"))
    Condition <rlang_error>
      Error in `fill_returning()`:
      ! The matrix returned by `fill()` of the fill method must be a numeric matrix, not the string "a".
    Code
      bend(gaps, method_jorjani(), fill = fill_returning(function(mat) mat[-1, -1]))
    Condition <rlang_error>
      Error in `fill_returning()`:
      ! The matrix returned by `fill()` of the fill method must be a 5x5 matrix, not a 4x4 matrix.
    Code
      bend(gaps, method_jorjani(), fill = fill_returning(function(mat) replace(mat,
        TRUE, 0.5)))
    Condition <rlang_error>
      Error in `fill_returning()`:
      ! The matrix returned by `fill()` of the fill method must keep the known elements unchanged.
      x It changed 14 known elements.
      i A fill method only fills the missing elements; bending changes the others.
    Code
      bend(gaps, method_jorjani(), fill = fill_returning(function(mat) replace(mat, c(
        2, 3, 11), 0)))
    Condition <rlang_error>
      Error in `fill_returning()`:
      ! The matrix returned by `fill()` of the fill method must keep the known elements unchanged.
      x It changed 1 known element.
      i A fill method only fills the missing elements; bending changes the others.
    Code
      bend(gaps, method_jorjani(), fill = fill_returning(function(mat) replace(mat,
        is.na(mat), 2)))
    Condition <rlang_error>
      Error in `fill_returning()`:
      ! The values filled by `fill_returning(...)` must be correlations in [-1, 1].
      x 1 filled value is outside that range; the largest absolute value is 2.
      i Missing elements are filled as correlations, also those of a (co)variance matrix.
    Code
      bend(gaps, method_jorjani(), fill = fill_returning(function(mat) replace(mat,
        is.na(mat), Inf)))
    Condition <rlang_error>
      Error in `fill_returning()`:
      ! The matrix returned by `fill()` of the fill method must contain only finite values.
    Code
      bend(gaps, method_jorjani(), fill = fill_returning(function(mat) replace(mat,
        is.na(mat), 0:1)))
    Condition <rlang_error>
      Error in `fill_returning()`:
      ! The matrix returned by `fill()` of the fill method must be symmetric.
      x Two filled values of the same pair of traits differ by 1.
    Code
      bend(gaps, method_jorjani(), fill = fill_returning(function(mat) stop(
        "Not today.")))
    Condition <rlang_error>
      Error in `fill_returning()`:
      ! Can't fill the missing elements.
      Caused by error in `fill()`:
      ! Not today.

# bend() says that it filled, with a classed message

    Code
      fit <- bend(with_gaps(V), method_jorjani(), fill = fill_zero())
    Message <bendR_message_filled>
      Filled 1 missing element with `fill_zero()`.
    Code
      fit <- bend(with_gaps(V, rbind(c(1, 3), c(2, 5))), method_jorjani(), fill = fill_zero())
    Message <bendR_message_filled>
      Filled 2 missing elements with `fill_zero()`.

