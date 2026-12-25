# bend() says when a standard error of 0 keeps elements fixed

    Code
      fit <- bend(RG, method_weighted_nearest(RG_SE), type = "R")
    Message <bendR_message_fixed>
      2 elements won't move, because their standard error is 0.
      i A small value instead of 0 is usually better, because the other elements now take all the change.
      i For standard errors rounded to two decimals, use `pmax(se, 0.005)`.
    Code
      sens <- bend_sensitivity(RG, method = list(published = method_weighted_nearest(
        RG_SE), floored = method_weighted_nearest(pmax(RG_SE, 0.005))), type = "R")
    Message <bendR_message_fixed>
      2 elements won't move with method "published", because their standard error is 0.
      i A small value instead of 0 is usually better, because the other elements now take all the change.
      i For standard errors rounded to two decimals, use `pmax(se, 0.005)`.
    Code
      bend(RG, method_weighted_nearest(RG_SE), type = "R", control = bend_control(
        max_correlation = 0.8))
    Condition <rlang_error>
      Error in `bend()`:
      ! Can't cap fixed elements at `max_correlation = 0.8`.
      x Element [MY305, PY305] has a standard error of 0 and an absolute correlation above 0.8 in the input.
      i Increase `max_correlation` in `bend_control()`, or give this element a positive standard error.

# print() shows the elements that the method keeps fixed

    Code
      print(bend(mat, method_weighted_nearest(se), type = "R"))
    Output
      <bend> 3x3 correlation matrix
      v Positive-definite after 56 iterations
        Method                      method_weighted_nearest(se), 1 element fixed
        Weights                     weights_none()
        Smallest eigenvalue         -0.109 -> 0.0001
        Condition number            22,798
        Largest correlation change  0.800 -> 0.680  [2, 3]
      
            [,1] [,2]  [,3]
      [1,] 1.000 0.90 0.292
      [2,] 0.900 1.00 0.680
      [3,] 0.292 0.68 1.000
      # `summary()` shows all changes, `plot()` draws them

# method_weighted_nearest() checks the matrix against `se`

    Code
      bend(RG, method_weighted_nearest(se[1:3, 1:3]))
    Condition <rlang_error>
      Error in `method_weighted_nearest()`:
      ! Can't set up the bend method.
      Caused by error in `weighted_nearest_init()`:
      ! `mat` must have the same dimensions as `se`.
      i `se` is a 3x3 matrix.
      x `mat` is a 14x14 matrix.
    Code
      bend(RG, method_weighted_nearest(renamed))
    Condition <rlang_error>
      Error in `method_weighted_nearest()`:
      ! Can't set up the bend method.
      Caused by error in `weighted_nearest_init()`:
      ! `se` must have the same row and column names as `mat`, in any order.
      x Names in only one of them: "other" and "MAS".
      i Remove the names of one of them to match by position.
    Code
      bend(RG, method_weighted_nearest(gap))
    Condition <rlang_error>
      Error in `method_weighted_nearest()`:
      ! Can't set up the bend method.
      Caused by error in `weighted_nearest_init()`:
      ! `se` can't contain NA values, except at the missing elements of `mat`.
      x It is NA at 1 element that isn't missing in `mat`.
    Code
      bend(negative, method_weighted_nearest(diag(2)), type = "V")
    Condition <rlang_error>
      Error in `method_weighted_nearest()`:
      ! Can't set up the bend method.
      Caused by error in `weighted_nearest_init()`:
      ! This method needs positive variances.
      x The diagonal of `mat` isn't positive.
    Code
      bend(RG, method_weighted_nearest(se), weights = weights_hadamard(se = se))
    Condition <rlang_error>
      Error in `bend()`:
      ! `method_weighted_nearest(se)` only works with `weights = weights_none()`.
      x `weights_hadamard(se = se)` moves some elements only part of the way to the target.
      i The bend method needs every element to move fully to its target in each iteration.

# method_weighted_nearest() checks its input

    Code
      method_weighted_nearest()
    Condition <rlang_error>
      Error in `method_weighted_nearest()`:
      ! `se` is absent but must be supplied.
    Code
      method_weighted_nearest(se = matrix(1:4, 2))
    Condition <rlang_error>
      Error in `method_weighted_nearest()`:
      ! `se` must be a symmetric matrix.
      x `se[1, 2]` and `se[2, 1]` differ by 1.
      i If that is rounding error, use `(se + t(se)) / 2`.
    Code
      method_weighted_nearest(se = -diag(2))
    Condition <rlang_error>
      Error in `method_weighted_nearest()`:
      ! `se` can't contain negative values.
    Code
      method_weighted_nearest(se = diag(2), eps = 1)
    Condition <rlang_error>
      Error in `method_weighted_nearest()`:
      ! `eps` must be less than 1, not 1.
    Code
      method_weighted_nearest(se = diag(2), conv_tol = 2)
    Condition <rlang_error>
      Error in `method_weighted_nearest()`:
      ! `conv_tol` must be at most 1, not 2.

