# tidy() checks its arguments

    Code
      tidy(fit, "variances")
    Condition <rlang_error>
      Error in `tidy()`:
      ! A correlation matrix has no variances.
      i Use `type = "correlations"` for the changes.
    Code
      tidy(fit, "covariances")
    Condition <rlang_error>
      Error in `tidy()`:
      ! A correlation matrix has no covariances.
      i Use `type = "correlations"` for the changes.
    Code
      tidy(fit, "trace")
    Condition <rlang_error>
      Error in `tidy()`:
      ! `type` must be one of "correlations", "covariances", "variances", or "eigen", not "trace".

# tidy_matrix() checks its input

    Code
      tidy_matrix(matrix(1:4, 2))
    Condition <rlang_error>
      Error in `tidy_matrix()`:
      ! `x` must be a symmetric matrix.
      x `x[1, 2]` and `x[2, 1]` differ by 1.
      i If that is rounding error, use `(x + t(x)) / 2`.
    Code
      tidy_matrix(bend(V, method_jorjani()))
    Condition <rlang_error>
      Error in `tidy_matrix()`:
      ! `x` must be a matrix, not a <bend> object.
    Code
      tidy_matrix(V, diag = NA)
    Condition <rlang_error>
      Error in `tidy_matrix()`:
      ! `diag` must be `TRUE` or `FALSE`, not `NA`.

