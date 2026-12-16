# method_scaled_clip() needs a positive eigenvalue

    Code
      bend(-diag(3), method = method_scaled_clip(), type = "V")
    Condition
      Error in `method_scaled_clip()`:
      ! Can't set up the bend method.
      Caused by error in `scaled_clip_floor()`:
      ! The scaled clip needs a matrix with a positive eigenvalue.
      x The largest eigenvalue of `mat` is -1.

# method_scaled_clip() checks its input

    Code
      method_scaled_clip(eps = -1)
    Condition
      Error in `method_scaled_clip()`:
      ! `eps` must be a positive numeric scalar.
    Code
      method_scaled_clip(eps = 1)
    Condition
      Error in `method_scaled_clip()`:
      ! `eps` must be less than 1, not 1.

