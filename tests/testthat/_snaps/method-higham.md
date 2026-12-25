# method_higham() refuses weights that don't move fully

    Code
      bend(RG, method = method_higham(), weights = weights_hadamard(se = RG_SE))
    Condition <rlang_error>
      Error in `bend()`:
      ! `method_higham()` only works with `weights = weights_none()`.
      x `weights_hadamard(se = RG_SE)` gives some elements a multiplier below 1.
      i Leave out `weights`, or use a bend method that works with them, such as `method_jorjani()`.

# method_higham() needs positive variances

    Code
      bend(mat, method = method_higham(), type = "V")
    Condition <bendR_error_input>
      Error in `method_higham()`:
      ! `mat` must have positive variances.
      x The variance of trait 2 isn't positive.

# method_higham() checks its input

    Code
      method_higham(eps = 0)
    Condition <rlang_error>
      Error in `method_higham()`:
      ! `eps` must be greater than 0 and less than 1, not 0.
    Code
      method_higham(eps = 1)
    Condition <rlang_error>
      Error in `method_higham()`:
      ! `eps` must be greater than 0 and less than 1, not 1.
    Code
      method_higham(conv_tol = -1)
    Condition <rlang_error>
      Error in `method_higham()`:
      ! `conv_tol` must be greater than 0 and at most 1, not -1.
    Code
      method_higham(conv_tol = 2)
    Condition <rlang_error>
      Error in `method_higham()`:
      ! `conv_tol` must be greater than 0 and at most 1, not 2.

