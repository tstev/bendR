# write_matrix() chooses 6 digits when none are given

    Code
      write_matrix(fit, file)
    Message <bendR_message_digits>
      Writing the matrix with 6 significant digits.
      i Choose the digits with `digits` here, or bend with `bend_control(digits = )` so that the result is checked as it is written.

# write_matrix() warns when rounding undoes the bend

    Code
      write_matrix(fit, file, digits = 4)
    Condition <bendR_warning_not_pd_as_written>
      Warning:
      The matrix isn't positive-definite as written with 4 significant digits.
      i Write more digits, or bend with `bend_control(digits = )`, which checks the rounded result.

# write_matrix() checks its input

    Code
      write_matrix(matrix(1:6, 2), file)
    Condition <rlang_error>
      Error in `write_matrix()`:
      ! `x` must be a square matrix, not a 2x3 matrix.
    Code
      write_matrix(diag(2), file, form = "upper")
    Condition <rlang_error>
      Error in `write_matrix()`:
      ! `form` must be one of "lower" or "sparse", not "upper".
    Code
      write_matrix(diag(2), file, digits = -1)
    Condition <rlang_error>
      Error in `write_matrix()`:
      ! `digits` must be a whole number larger than or equal to 0 or `NULL`, not the number -1.
    Code
      write_matrix(2 * diag(2), file, digits = 0)
    Condition <rlang_error>
      Error in `write_matrix()`:
      ! `digits` must be at least 1 to round to significant digits, not 0.
      i Use `rounding = "decimals"` to round to 0 decimals.
    Code
      write_matrix(diag(2), file, digits = 23, rounding = "significant")
    Condition <rlang_error>
      Error in `write_matrix()`:
      ! `digits` must be at most 22 to round to significant digits, not 23.
      i R stores about 16 significant digits, and `write_matrix()` writes at most 22.
    Code
      write_matrix(diag(2), file, digits = 325)
    Condition <rlang_error>
      Error in `write_matrix()`:
      ! `digits` must be at most 324 decimals, not 325.
      i R stores no decimals beyond the 324th.

