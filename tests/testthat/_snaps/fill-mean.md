# fill_mean() checks its groups

    Code
      fill_mean(groups = list(1, 2))
    Condition <rlang_error>
      Error in `fill_mean()`:
      ! `groups` must be a vector or `NULL`, not a list.
    Code
      fill_mean(groups = c("a", NA))
    Condition <rlang_error>
      Error in `fill_mean()`:
      ! `groups` can't contain NA values.
    Code
      bend(gaps, method_jorjani(), fill = fill_mean(groups = 1:3))
    Condition <bendR_error_input>
      Error in `fill_mean()`:
      ! `groups` must have a group for each of the 14 traits of `mat`.
      x It has 3 elements.
    Code
      bend(gaps, method_jorjani(), fill = fill_mean(groups = other_names))
    Condition <bendR_error_input>
      Error in `fill_mean()`:
      ! The names of `groups` must be the row names of `mat`, in any order.
      x Names in only one of them: "other" and "MAS".
      i Remove the names of `groups` to match by position.
    Code
      bend(all_missing, method_jorjani(), fill = fill_mean(), type = "R")
    Condition <bendR_error_input>
      Error in `fill_mean()`:
      ! Can't take the mean of the known correlations: all are missing.

