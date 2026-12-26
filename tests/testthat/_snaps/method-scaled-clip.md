# method_scaled_clip() needs a positive eigenvalue

    Code
      bend(-diag(3), method = method_scaled_clip(), type = "V")
    Condition <bendR_error_input>
      Error in `method_scaled_clip()`:
      ! `mat` must have a positive eigenvalue.
      x Its largest eigenvalue is -1.

# method_scaled_clip() checks its input

    Code
      method_scaled_clip(eps = -1)
    Condition <rlang_error>
      Error in `method_scaled_clip()`:
      ! `eps` must be greater than 0 and less than 1, not -1.
    Code
      method_scaled_clip(eps = 1)
    Condition <rlang_error>
      Error in `method_scaled_clip()`:
      ! `eps` must be greater than 0 and less than 1, not 1.

