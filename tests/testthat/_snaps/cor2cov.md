# cor2cov() checks the variances

    Code
      cor2cov(diag(2), c(1, -1))
    Condition <rlang_error>
      Error in `cor2cov()`:
      ! `var` must be a numeric vector of 2 non-negative variances.
    Code
      cor2cov(diag(2), diag(2))
    Condition <rlang_error>
      Error in `cor2cov()`:
      ! `var` must be a numeric vector of 2 non-negative variances.
    Code
      cor2cov(diag(2), c(1, 2, 3))
    Condition <rlang_error>
      Error in `cor2cov()`:
      ! `var` must be a numeric vector of 2 non-negative variances.

