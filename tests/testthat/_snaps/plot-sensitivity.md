# autoplot() of bend_sensitivity() checks its arguments

    Code
      ggplot2::autoplot(sens, n = 0)
    Condition <rlang_error>
      Error in `ggplot2::autoplot()`:
      ! `n` must be a whole number larger than or equal to 1, not the number 0.
    Code
      ggplot2::autoplot(one_trait)
    Condition <rlang_error>
      Error in `ggplot2::autoplot()`:
      ! There are no correlations to plot.

