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
    Code
      ggplot2::autoplot(sens, bend = 3)
    Condition <rlang_error>
      Error in `ggplot2::autoplot()`:
      ! `bend` must be a whole number between 1 and 2, not the number 3.
    Code
      ggplot2::autoplot(sens, n = 5, bend = 1)
    Condition <rlang_error>
      Error in `ggplot2::autoplot()`:
      ! `n` can't be used with `bend`.

