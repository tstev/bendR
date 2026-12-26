# fill_mix = TRUE says when there is nothing to mix

    Code
      sens <- bend_sensitivity(with_gaps(V), method = method_jorjani(), fill = trio_places(),
      fill_mix = TRUE)
    Message <bendR_message_filled>
      Filled 1 missing element with each of 3 fill methods.
    Message <bendR_message_nothing_to_mix>
      `fill_mix = TRUE` has nothing to mix.
      i `mat` has one missing element.
    Code
      sens <- bend_sensitivity(with_gaps(V, rbind(c(1, 3), c(2, 5))), method = method_jorjani(),
      weights = two_weights(), fill = fill_trio(), fill_mix = TRUE)
    Message <bendR_message_filled>
      Filled 2 missing elements with `fill_trio()`.
    Message <bendR_message_nothing_to_mix>
      `fill_mix = TRUE` has nothing to mix.
      i Give `fill` a list of fill methods.

# bend_sensitivity() reports the elements it filled

    Code
      sens <- bend_sensitivity(gaps, method_jorjani(), fill = trio_places())
    Message <bendR_message_type>
      Treating `mat` as a correlation matrix, because its diagonal is 1.
      i Set `type = "R"` to confirm this, or `type = "V"` for a (co)variance matrix.
    Message <bendR_message_filled>
      Filled 1 missing element with each of 3 fill methods.
    Code
      sens <- bend_sensitivity(with_gaps(V), method = list(method_jorjani(),
      method_jorjani(eps = 0.01)), fill = fill_value(0))
    Message <bendR_message_filled>
      Filled 1 missing element with `fill_value(0)`.

# bend_sensitivity() says once for which weights elements won't move

    Code
      sens <- bend_sensitivity(V, method = list(method_jorjani(), method_jorjani(eps = 1)),
      weights = list(none = weights_none(), fixed = weights_hadamard(multipliers = one_fixed)))
    Message <bendR_message_fixed>
      1 element won't move with weights "fixed", because its multiplier is 0.
      i The other elements take all the change.
      i If the 0 comes from rounding, use a small value instead, e.g. `pmax(se, 0.005)` for standard errors rounded to two decimals.

# bend_sensitivity() checks what it is asked to compare

    Code
      bend_sensitivity(V, method_jorjani())
    Condition <rlang_error>
      Error in `bend_sensitivity()`:
      ! There is nothing to compare: all arguments are held constant.
      i Give `method`, `weights`, `fill` or `control` a list of two or more, e.g. `weights = list(weights_none(), weights_hadamard(n = n))`.
      i A list in `fill` is only varied when `mat` has missing elements.
    Code
      bend_sensitivity(V, method_jorjani(), fill = trio_places())
    Condition <rlang_error>
      Error in `bend_sensitivity()`:
      ! There is nothing to compare: all arguments are held constant.
      i Give `method`, `weights`, `fill` or `control` a list of two or more, e.g. `weights = list(weights_none(), weights_hadamard(n = n))`.
      i A list in `fill` is only varied when `mat` has missing elements.
    Code
      bend_sensitivity(V, method_jorjani(), weights = "none")
    Condition <rlang_error>
      Error in `bend_sensitivity()`:
      ! `weights` must be a weight method or a list of them, not the string "none".
      i Use a call such as `weights_hadamard(n = n)`.
    Code
      bend_sensitivity(V, method_jorjani(), weights = list())
    Condition <rlang_error>
      Error in `bend_sensitivity()`:
      ! `weights` must be a weight method or a list of them, not an empty list.
      i Use a call such as `weights_hadamard(n = n)`.
    Code
      bend_sensitivity(V, method_jorjani(), weights = list(weights_none(),
      method_jorjani()))
    Condition <rlang_error>
      Error in `bend_sensitivity()`:
      ! `weights[[2]]` must be a weight method, not a bend method.
      i Use a call such as `weights_hadamard(n = n)`.
    Code
      bend_sensitivity(with_gaps(V), method_jorjani(), weights = two_weights())
    Condition <rlang_error>
      Error in `bend_sensitivity()`:
      ! `mat` can't contain NA values.
      i Use `fill` to fill missing elements, e.g. `fill = fill_trio()`; see `fill_missing()`.
    Code
      bend_sensitivity(V, method_jorjani(), weights = two_weights(), max_bends = 1)
    Condition <rlang_error>
      Error in `bend_sensitivity()`:
      ! `max_bends` must be a whole number larger than or equal to 2, not the number 1.
    Code
      bend_sensitivity(V, method_jorjani(), weights = rep(two_weights(), 3),
      max_bends = 5)
    Condition <rlang_error>
      Error in `bend_sensitivity()`:
      ! The lists ask for 6 bends, more than `max_bends = 5`.
      x 6 weights.
      i Shorten a list or increase `max_bends`.
    Code
      bend_sensitivity(gaps, method_jorjani(), fill = trio_places(), fill_mix = TRUE,
      max_bends = 5)
    Condition <rlang_error>
      Error in `bend_sensitivity()`:
      ! `max_bends` is too small to mix the fills.
      x Trying each of the 3 missing elements with each fill method takes 7 bends, more than `max_bends = 5`.
      i Increase `max_bends`, or use `fill_mix = FALSE`.
    Code
      bend_sensitivity(V, method = list(method_jorjani(), failing))
    Condition <rlang_error>
      Error in `bend_sensitivity()`:
      ! Can't bend 1 of the 2 combinations.
      x Bend 2 failed: Can't compute the target of the bend method. Caused by error in `step()`: ! Not today.
    Code
      bend_sensitivity(V, method_jorjani(), bogus = 1)
    Condition <rlib_error_dots_nonempty>
      Error in `bend_sensitivity()`:
      ! `...` must be empty.
      x Problematic argument:
      * bogus = 1

# print() checks the number of ranges to show

    Code
      print(sens, n = 0)
    Condition <rlang_error>
      Error in `print()`:
      ! `n` must be a whole number larger than or equal to 1, not the number 0.

# print() shows what was varied and the largest ranges

    Code
      bend_sensitivity(V, method_jorjani(), weights = two_weights())
    Output
      <bend_sensitivity> 5x5 (co)variance matrix
      v 2 of 2 bends converged
        Varied        weights (2)
        Median range  0.0488
      
      Range of the correlations, largest first
                  all weights
        [2, 4] 0.0983  0.0983
        [1, 2] 0.0749  0.0749
        [4, 5] 0.0735  0.0735
        [3, 4] 0.0576  0.0576
        [1, 3] 0.0523  0.0523
      # 5 more in `$range`
      
      Range of the variances, relative to the reference, largest first
             all weights
        [4] 5.8%    5.8%
        [2] 5.5%    5.5%
        [1] 2.9%    2.9%
        [5] 2.9%    2.9%
        [3] 1.6%    1.6%
      # `summary()` compares the bends, `plot()` draws the ranges
    Code
      print(bend_sensitivity(gaps, method = list(method_jorjani(), method_jorjani(
        eps = 0.01)), fill = trio_places(), fill_mix = TRUE), n = 3)
    Output
      <bend_sensitivity> 14x14 correlation matrix
      v 18 of 18 bends converged
        Varied        method (2), fill (9)
        Mixed fills   9 of 9 combinations
        Median range  0.0203
      
      Range of the filled correlations
                         all   method  fill
        [MAS, MY305]   0.396 0.000683 0.396
        [MET, APROPER] 1.483 0.000330 1.483
      
      Range of the known correlations, largest first
                          all   method   fill
        [MET, MY305]   0.1339 0.000860 0.1266
        [MAS, APROPER] 0.0954 0.000112 0.0913
        [MET, CI]      0.0861 0.000136 0.0845
      # 86 more in `$range`
      # `summary()` compares the bends, `plot()` draws the ranges
    Code
      bend_sensitivity(V, method_jorjani(), weights = list(weights_none(), stalled))
    Output
      <bend_sensitivity> 5x5 (co)variance matrix
      x 1 of 2 bends didn't converge
        Varied        weights (2)
        Median range  0.0442
      
      Range of the correlations, largest first
                  all weights
        [2, 4] 0.1045  0.1045
        [1, 2] 0.0834  0.0834
        [4, 5] 0.0834  0.0834
        [2, 3] 0.0477  0.0477
        [3, 4] 0.0477  0.0477
      # 5 more in `$range`
      
      Range of the variances, relative to the reference, largest first
             all weights
        [2] 6.1%    6.1%
        [4] 6.1%    6.1%
        [1] 3.1%    3.1%
        [5] 3.1%    3.1%
        [3] 2.3%    2.3%
      # `summary()` compares the bends, `plot()` draws the ranges
    Code
      bend_sensitivity(matrix(2), method = list(method_jorjani(), method_schaeffer()))
    Output
      <bend_sensitivity> 1x1 (co)variance matrix
      v 2 of 2 bends converged
        Varied  method (2)
      
      Range of the variances, relative to the reference, largest first
             all method
        [1] 0.0%   0.0%
      # `summary()` compares the bends, `plot()` draws the ranges

