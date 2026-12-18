# method_higham() refuses weights that don't move fully

    Code
      bend(RG, method = method_higham(), weights = weights_hadamard(se = RG_SE))
    Condition <rlang_error>
      Error in `bend()`:
      ! `method`, `method_higham()`, only works with `weights = weights_none()`.
      x `weights_hadamard(se = RG_SE)` moves some elements only part of the way to the target.
      i The bend method needs every element to move fully to its target in each iteration.

# method_higham() needs positive variances

    Code
      bend(mat, method = method_higham(), type = "V")
    Condition <rlang_error>
      Error in `method_higham()`:
      ! Can't set up the bend method.
      Caused by error in `higham_init()`:
      ! Higham's method needs positive variances.
      x The diagonal of `mat` isn't positive.
      i It bends a (co)variance matrix on its correlation scale.

# method_higham() checks its input

    Code
      method_higham(eps = 0)
    Condition <rlang_error>
      Error in `method_higham()`:
      ! `eps` must be a positive numeric scalar.
    Code
      method_higham(eps = 1)
    Condition <rlang_error>
      Error in `method_higham()`:
      ! `eps` must be less than 1, not 1.
    Code
      method_higham(conv_tol = -1)
    Condition <rlang_error>
      Error in `method_higham()`:
      ! `conv_tol` must be a positive numeric scalar.
    Code
      method_higham(conv_tol = 2)
    Condition <rlang_error>
      Error in `method_higham()`:
      ! `conv_tol` must be at most 1, not 2.

