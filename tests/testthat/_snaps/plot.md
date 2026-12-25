# autoplot() checks its arguments and the variances

    Code
      ggplot2::autoplot(fit, type = "trace")
    Condition <rlang_error>
      Error in `ggplot2::autoplot()`:
      ! `type` must be one of "both", "difference", "result", "input", "se", "variances", or "eigen", not "trace".
    Code
      ggplot2::autoplot(negative)
    Condition <rlang_error>
      Error in `ggplot2::autoplot()`:
      ! Can't show the input on the correlation scale.
      x The variance of trait 1 is not positive.
      i Use `type = "result"`, `type = "variances"` or `type = "eigen"`.
    Code
      ggplot2::autoplot(fit, type = "se")
    Condition <rlang_error>
      Error in `ggplot2::autoplot()`:
      ! `type = "se"` needs the standard errors.
      i Give them in `se`, e.g. `se = RG_SE`.
    Code
      ggplot2::autoplot(fit, type = "se", se = matrix(0, 5, 5))
    Condition <rlang_error>
      Error in `ggplot2::autoplot()`:
      ! `se` has no standard error above 0 to plot the changes against.
    Code
      ggplot2::autoplot(fit, type = "se", se = matrix(1, 2, 2))
    Condition <rlang_error>
      Error in `ggplot2::autoplot()`:
      ! `se` must have the same dimensions as the bent matrix.
      i The bent matrix is a 5x5 matrix.
      x `se` is a 2x2 matrix.
    Code
      ggplot2::autoplot(fit, type = "eigen", se = matrix(1, 5, 5))
    Condition <rlang_error>
      Error in `ggplot2::autoplot()`:
      ! `se` can only be used with `type = "se"`.
    Code
      ggplot2::autoplot(bend(RG, method_jorjani(), type = "R"), type = "variances")
    Condition <rlang_error>
      Error in `ggplot2::autoplot()`:
      ! A correlation matrix has no variances to plot.

