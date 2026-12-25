# fill_value() checks its value

    Code
      fill_value(2)
    Condition
      Error in `fill_value()`:
      ! `value` must be a number between -1 and 1, not the number 2.
    Code
      fill_value("a")
    Condition
      Error in `fill_value()`:
      ! `value` must be a number, not the string "a".
    Code
      fill_value(non_symmetric_matrix())
    Condition
      Error in `fill_value()`:
      ! `value` must be a symmetric matrix.
      x `value[2, 3]` and `value[3, 2]` differ by 2.38.
      i If that is rounding error, use `(value + t(value)) / 2`.
    Code
      bend(gaps, method_jorjani(), fill = fill_value(one_sided_na), type = "R")
    Condition
      Error in `fill_value()`:
      ! `value` must be a symmetric matrix.
      x `value[1, 2]` is NA but `value[2, 1]` is not.
    Code
      bend(gaps, method_jorjani(), fill = fill_value(RG[1:5, 1:5]), type = "R")
    Condition
      Error in `fill_value()`:
      ! Can't fill the missing elements.
      Caused by error in `fill()`:
      ! `value` must have the same dimensions as `mat`.
      i `mat` is a 14x14 matrix.
      x `value` is a 5x5 matrix.
    Code
      bend(gaps, method_jorjani(), fill = fill_value(gaps), type = "R")
    Condition
      Error in `fill_value()`:
      ! Can't fill the missing elements.
      Caused by error in `fill()`:
      ! `value` must have a value for every missing element of `mat`.
      x It is NA at 1 missing element.
    Code
      bend(gaps, method_jorjani(), fill = fill_value(other_names), type = "R")
    Condition
      Error in `fill_value()`:
      ! Can't fill the missing elements.
      Caused by error in `fill()`:
      ! `value` must have the same row and column names as `mat`, in any order.
      x Names in only one of them: "other" and "MAS".
      i Remove the names of one of them to match by position.
    Code
      bend(gaps, method_jorjani(), fill = fill_value(replace(RG, TRUE, 1.5)), type = "R")
    Condition
      Error in `fill_value()`:
      ! The values filled by `fill_value(replace(RG, TRUE, 1.5))` must be correlations in [-1, 1].
      x 1 filled value is outside that range; the largest absolute value is 1.5.

