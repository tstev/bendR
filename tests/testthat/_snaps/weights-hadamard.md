# the diagonal of n is only needed for covariance matrices

    Code
      bend(V, method_jorjani(), weights = weights_hadamard(n = n_v), type = "V")
    Condition <bendR_error_input>
      Error in `weights_hadamard()`:
      ! The diagonal of `n` must be positive for a (co)variance matrix.

# weights can only be missing at the filled elements

    Code
      bend(with_gaps(V), method = method_jorjani(), weights = weights_hadamard(n = with_gaps(
        W, cbind(2, 5))), fill = fill_zero())
    Condition <bendR_error_input>
      Error in `weights_hadamard()`:
      ! `n` can't contain NA values, except at the missing elements of `mat`.
      x It is NA at 1 element that isn't missing in `mat`.

# weights_hadamard() checks its input

    Code
      weights_hadamard()
    Condition <rlang_error>
      Error in `weights_hadamard()`:
      ! One of `multipliers`, `n`, or `se` must be supplied.
    Code
      weights_hadamard(multipliers = W, n = W)
    Condition <rlang_error>
      Error in `weights_hadamard()`:
      ! Exactly one of `multipliers`, `n`, or `se` must be supplied.
      x `multipliers` and `n` were supplied together.
    Code
      weights_hadamard(n = -W)
    Condition <rlang_error>
      Error in `weights_hadamard()`:
      ! `n` can't contain negative values.
    Code
      weights_hadamard(n = W, fill_multiplier = 2)
    Condition <rlang_error>
      Error in `weights_hadamard()`:
      ! `fill_multiplier` must be a number between 0 and 1, not the number 2.
    Code
      bend(V, method_jorjani(), weights = weights_hadamard(n = W * 0))
    Condition <bendR_error_input>
      Error in `weights_hadamard()`:
      ! `n` must be positive off the diagonal.
    Code
      weights_hadamard(n = W, scale = "yes")
    Condition <rlang_error>
      Error in `weights_hadamard()`:
      ! `scale` must be `TRUE` or `FALSE`, not the string "yes".
    Code
      bend(V, method_jorjani(), weights = weights_hadamard(n = W[1:2, 1:2]))
    Condition <bendR_error_input>
      Error in `weights_hadamard()`:
      ! `n` must have the same dimensions as `mat`.
      x It is a 2x2 matrix, not 5x5.
    Code
      bend(V, method_jorjani(), weights = weights_hadamard(multipliers = W * 0))
    Condition <bendR_error_input>
      Error in `weights_hadamard()`:
      ! Can't scale multipliers that are all zero.
      i Use `scale = FALSE` to keep the matrix unchanged.

