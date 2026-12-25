# plot_matrix() checks its arguments

    Code
      plot_matrix(matrix(1:4, 2))
    Condition <rlang_error>
      Error in `plot_matrix()`:
      ! `x` must be a symmetric matrix.
      x `x[1, 2]` and `x[2, 1]` differ by 1.
      i If that is rounding error, use `(x + t(x)) / 2`.
    Code
      plot_matrix(V, diag_fill = 1)
    Condition <rlang_error>
      Error in `plot_matrix()`:
      ! `diag_fill` must be a single string or `NULL`, not the number 1.
    Code
      plot_matrix(V, diag_fill = "gray850")
    Condition <rlang_error>
      Error in `plot_matrix()`:
      ! `diag_fill` must be a colour.
      x R doesn't know the colour "gray850".
      i Use a name from `colours()` or a code such as "#D9D9D9".
    Code
      plot_matrix(V, limit = -1)
    Condition <rlang_error>
      Error in `plot_matrix()`:
      ! `limit` must be a positive numeric scalar.

