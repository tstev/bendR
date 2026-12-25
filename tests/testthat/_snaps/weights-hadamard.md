# the diagonal of n is only needed for covariance matrices

    Code
      bend(V, method_jorjani(), weights = weights_hadamard(n = n_v), type = "V")
    Condition
      Error in `weights_hadamard()`:
      ! Can't set up the weights.
      Caused by error in `init()`:
      ! The diagonal of `n` must be positive for a (co)variance matrix.

# weights can only be missing at the filled elements

    Code
      bend(with_gaps(V), method = method_jorjani(), weights = weights_hadamard(n = with_gaps(
        W, cbind(2, 5))), fill = fill_zero())
    Condition
      Error in `weights_hadamard()`:
      ! Can't set up the weights.
      Caused by error in `init()`:
      ! `n` can't contain NA values, except at the missing elements of `mat`.
      x It is NA at 1 element that isn't missing in `mat`.

# weights_hadamard() checks its input

    Code
      weights_hadamard()
    Condition
      Error in `weights_hadamard()`:
      ! One of `multipliers`, `n`, or `se` must be supplied.
    Code
      weights_hadamard(multipliers = W, n = W)
    Condition
      Error in `weights_hadamard()`:
      ! Exactly one of `multipliers`, `n`, or `se` must be supplied.
      x `multipliers` and `n` were supplied together.
    Code
      weights_hadamard(n = -W)
    Condition
      Error in `weights_hadamard()`:
      ! `n` can't contain negative values.
    Code
      weights_hadamard(n = W, fill_multiplier = 2)
    Condition
      Error in `weights_hadamard()`:
      ! `fill_multiplier` must be a number between 0 and 1, not the number 2.
    Code
      bend(V, method_jorjani(), weights = weights_hadamard(n = W * 0))
    Condition
      Error in `weights_hadamard()`:
      ! Can't set up the weights.
      Caused by error in `init()`:
      ! `n` must be positive off the diagonal.
    Code
      weights_hadamard(n = W, scale = "yes")
    Condition
      Error in `weights_hadamard()`:
      ! `scale` must be `TRUE` or `FALSE`, not the string "yes".
    Code
      bend(V, method_jorjani(), weights = weights_hadamard(n = W[1:2, 1:2]))
    Condition
      Error in `weights_hadamard()`:
      ! Can't set up the weights.
      Caused by error in `init()`:
      ! `mat` must have the same dimensions as `n`.
      i `n` is a 2x2 matrix.
      x `mat` is a 5x5 matrix.
    Code
      bend(V, method_jorjani(), weights = weights_hadamard(multipliers = W * 0))
    Condition
      Error in `weights_hadamard()`:
      ! Can't set up the weights.
      Caused by error in `init()`:
      ! Can't scale multipliers that are all zero.
      i Use `scale = FALSE` to keep the matrix unchanged.

