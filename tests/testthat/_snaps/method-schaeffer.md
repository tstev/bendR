# bend() stops when a step no longer changes the matrix

    Code
      fit <- bend(V, method = method_schaeffer(), weights = weights_hadamard(n = W),
      control = no_trace)
    Condition <bendR_warning_stalled>
      Warning in `bend()`:
      Bending with `method_schaeffer()` and `weights_hadamard(n = W)` stalled at iteration <n> before converging.
      x The result isn't positive-definite: its smallest eigenvalue is <x>.
      i The matrix no longer changes, so more iterations won't help. Try another bend method or other weights.

# small negative eigenvalues can end up below tol

    Code
      fit <- bend(tiny_negative_matrix(), method = method_schaeffer(), type = "V",
      control = no_trace)
    Condition <bendR_warning_stalled>
      Warning in `bend()`:
      Bending with `method_schaeffer()` and `weights_none()` stalled at iteration 2 before converging.
      x The smallest eigenvalue of the result, 1e-08, is positive but not above `tol = 1.49e-08`.
      i Lower `tol` in `bend_control()` if eigenvalues this small are acceptable.

# method_schaeffer() needs a positive eigenvalue

    Code
      bend(-diag(3), method = method_schaeffer(), type = "V")
    Condition <bendR_error_input>
      Error in `method_schaeffer()`:
      ! `mat` must have a positive eigenvalue.
      x Its largest eigenvalue is -1.

