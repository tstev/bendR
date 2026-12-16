# fill_mix = TRUE says when there is nothing to mix

    Code
      sens <- bend_sensitivity(with_gaps(V), fill = trio_places(), fill_mix = TRUE)
    Message
      Filled 1 missing element with each of 3 fill methods.
      `fill_mix = TRUE` has nothing to mix.
      i `mat` has one missing element.
    Code
      sens <- bend_sensitivity(with_gaps(V, rbind(c(1, 3), c(2, 5))), weights = two_weights(),
      fill = fill_trio(), fill_mix = TRUE)
    Message
      Filled 2 missing elements with `fill_trio()`.
      `fill_mix = TRUE` has nothing to mix.
      i Give `fill` a list of fill methods.

# bend_sensitivity() checks what it is asked to compare

    Code
      bend_sensitivity(V)
    Condition
      Error in `bend_sensitivity()`:
      ! There is nothing to compare: all arguments are held constant.
      i Give `method`, `weights`, `fill` or `control` a list of two or more, e.g. `weights = list(weights_none(), weights_hadamard(n = n))`.
      i A list in `fill` is only varied when `mat` has missing elements.
    Code
      bend_sensitivity(V, fill = trio_places())
    Condition
      Error in `bend_sensitivity()`:
      ! There is nothing to compare: all arguments are held constant.
      i Give `method`, `weights`, `fill` or `control` a list of two or more, e.g. `weights = list(weights_none(), weights_hadamard(n = n))`.
      i A list in `fill` is only varied when `mat` has missing elements.
    Code
      bend_sensitivity(V, weights = "none")
    Condition
      Error in `bend_sensitivity()`:
      ! `weights` must be a weight method or a list of them, not the string "none".
    Code
      bend_sensitivity(V, weights = list())
    Condition
      Error in `bend_sensitivity()`:
      ! `weights` must be a weight method or a list of them, not an empty list.
    Code
      bend_sensitivity(V, weights = list(weights_none(), method_jorjani()))
    Condition
      Error in `bend_sensitivity()`:
      ! `weights[[2]]` must be a weight method, not a bend method.
      i Every element of the list must be a weight method.
    Code
      bend_sensitivity(with_gaps(V), weights = two_weights())
    Condition
      Error in `bend_sensitivity()`:
      ! `mat` can't contain NA values.
      i Use `fill` to fill missing elements, e.g. `fill = fill_trio()`; see `fill_missing()`.
    Code
      bend_sensitivity(V, weights = two_weights(), max_bends = 1)
    Condition
      Error in `bend_sensitivity()`:
      ! `max_bends` must be a whole number larger than or equal to 2, not the number 1.
    Code
      bend_sensitivity(V, weights = rep(two_weights(), 3), max_bends = 5)
    Condition
      Error in `bend_sensitivity()`:
      ! The lists ask for 6 bends, more than `max_bends = 5`.
      x 6 weights.
      i Shorten a list or increase `max_bends`.
    Code
      bend_sensitivity(gaps, fill = trio_places(), fill_mix = TRUE, max_bends = 5)
    Condition
      Error in `bend_sensitivity()`:
      ! `max_bends` is too small to mix the fills.
      x Trying each of the 3 missing elements with each fill method takes 7 bends, more than `max_bends = 5`.
      i Increase `max_bends`, or use `fill_mix = FALSE`.
    Code
      bend_sensitivity(V, method = list(method_jorjani(), failing))
    Condition
      Error in `bend_sensitivity()`:
      ! Can't bend 1 of the 2 combinations.
      x Bend 2 failed: Can't compute the target of the bend method. Caused by error in `step()`: ! Not today.

# print() shows what was varied and the largest ranges

    Code
      bend_sensitivity(V, weights = two_weights())
    Output
      <bend_sensitivity> 5x5 (co)variance matrix, 2 bends
      Varied: weights (2)
      
      Range of the 10 bent correlations over the bends (median 0.0488), largest first:
                  all weights
        [2, 4] 0.0983  0.0983
        [1, 2] 0.0749  0.0749
        [4, 5] 0.0735  0.0735
        [3, 4] 0.0576  0.0576
        [1, 3] 0.0523  0.0523
        ... and 5 more in `$range`
      
      Range of the bent variances over the bends, relative to the reference, largest first:
              all weights
        [4] 5.81%   5.81%
        [2] 5.51%   5.51%
        [1] 2.92%   2.92%
        [5] 2.90%   2.90%
        [3] 1.58%   1.58%
    Code
      print(bend_sensitivity(gaps, method = list(method_jorjani(), method_jorjani(
        eps = 0.01)), fill = trio_places(), fill_mix = TRUE), n = 3)
    Output
      <bend_sensitivity> 14x14 correlation matrix, 18 bends
      Varied: method (2), fill (9)
      Mixed fills: 9 of 9 combinations
      
      Range of the filled correlations over the bends:
                         all   method  fill
        [MAS, MY305]   0.396 0.000683 0.396
        [MET, APROPER] 1.483 0.000330 1.483
      
      Range of the 89 known correlations over the bends (median 0.0203), largest first:
                          all   method   fill
        [MET, MY305]   0.1339 0.000860 0.1266
        [MAS, APROPER] 0.0954 0.000112 0.0913
        [MET, CI]      0.0861 0.000136 0.0845
        ... and 86 more in `$range`
    Code
      bend_sensitivity(V, weights = list(weights_none(), stalled))
    Output
      <bend_sensitivity> 5x5 (co)variance matrix, 2 bends
      Varied: weights (2)
      1 of 2 bends didn't converge
      
      Range of the 10 bent correlations over the bends (median 0.0442), largest first:
                  all weights
        [2, 4] 0.1045  0.1045
        [1, 2] 0.0834  0.0834
        [4, 5] 0.0834  0.0834
        [2, 3] 0.0477  0.0477
        [3, 4] 0.0477  0.0477
        ... and 5 more in `$range`
      
      Range of the bent variances over the bends, relative to the reference, largest first:
              all weights
        [2] 6.10%   6.10%
        [4] 6.10%   6.10%
        [1] 3.07%   3.07%
        [5] 3.07%   3.07%
        [3] 2.26%   2.26%
    Code
      bend_sensitivity(matrix(2), method = list(method_jorjani(), method_schaeffer()))
    Output
      <bend_sensitivity> 1x1 (co)variance matrix, 2 bends
      Varied: method (2)
      
      Range of the bent variances over the bends, relative to the reference, largest first:
            all method
        [1]  0%     0%

