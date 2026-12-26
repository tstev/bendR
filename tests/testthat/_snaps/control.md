# bend_control() checks its input

    Code
      bend_control(trace = "yes")
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `trace` must be `TRUE` or `FALSE`, not the string "yes".
    Code
      bend_control(max_iter = 0)
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `max_iter` must be a whole number between 1 and 2147483646, not the number 0.
    Code
      bend_control(max_iter = 1e+10)
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `max_iter` must be a whole number between 1 and 2147483646, not the number 1e+10.
    Code
      bend_control(max_condition = 0.5)
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `max_condition` must be a number greater than 1, not 0.5.
    Code
      bend_control(max_condition = 1)
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `max_condition` must be a number greater than 1, not 1.
    Code
      bend_control(max_condition = NA)
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `max_condition` must be a number or `NULL`, not `NA`.
    Code
      bend_control(max_condition = "1e3")
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `max_condition` must be a number or `NULL`, not the string "1e3".
    Code
      bend_control(max_correlation = 1)
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `max_correlation` must be greater than 0 and less than 1, not 1.
      i Use `max_correlation = NULL` for no limit.
    Code
      bend_control(max_correlation = 0)
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `max_correlation` must be greater than 0 and less than 1, not 0.
      i Use `max_correlation = NULL` for no limit.
    Code
      bend_control(max_correlation = 1.5)
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `max_correlation` must be greater than 0 and less than 1, not 1.5.
      i Use `max_correlation = NULL` for no limit.
    Code
      bend_control(max_correlation = NA)
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `max_correlation` must be a number or `NULL`, not `NA`.
    Code
      bend_control(max_correlation = "0.8")
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `max_correlation` must be a number or `NULL`, not the string "0.8".
    Code
      bend_control(digits = -1)
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `digits` must be a whole number larger than or equal to 0 or `NULL`, not the number -1.
    Code
      bend_control(digits = 2.5)
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `digits` must be a whole number or `NULL`, not the number 2.5.
    Code
      bend_control(digits = "4")
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `digits` must be a whole number or `NULL`, not the string "4".
    Code
      bend_control(digits = 1e+10)
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `digits` must be at most 324 decimals, not 1e+10.
      i R stores no decimals beyond the 324th.
    Code
      bend_control(rounding = "round")
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `rounding` must be one of "decimals" or "significant", not "round".
    Code
      bend_control(rounding = 1)
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `rounding` must be a single string or `NULL`, not the number 1.
    Code
      bend_control(rounding = "significant")
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `rounding` says what `digits` counts, so it needs `digits`.
      i Give both, e.g. `bend_control(digits = 4, rounding = "significant")`.
    Code
      bend_control(digits = 0, rounding = "significant")
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `digits` must be at least 1 to round to significant digits, not 0.
      i Use `rounding = "decimals"` to round to 0 decimals.
    Code
      bend_control(digits = 23, rounding = "significant")
    Condition <rlang_error>
      Error in `bend_control()`:
      ! `digits` must be at most 22 to round to significant digits, not 23.
      i R stores about 16 significant digits, and `write_matrix()` writes at most 22.

