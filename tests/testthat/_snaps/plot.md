# autoplot() checks its arguments and the variances

    Code
      ggplot2::autoplot(fit, type = "trace")
    Condition <rlang_error>
      Error in `ggplot2::autoplot()`:
      ! `type` must be one of "both", "difference", "result", "input", or "eigen", not "trace".
    Code
      ggplot2::autoplot(negative)
    Condition <rlang_error>
      Error in `ggplot2::autoplot()`:
      ! Can't show the input on the correlation scale.
      x The variance of trait 1 is not positive.
      i Use `type = "result"` or `type = "eigen"`, and `summary()` for the changes in variance.

