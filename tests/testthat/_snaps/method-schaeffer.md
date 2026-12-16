# bend() stops when a step no longer changes the matrix

    Code
      fit <- bend(V, method = method_schaeffer(), weights = weights_hadamard(n = W),
      control = no_trace)
    Condition
      Warning in `bend()`:
      Bending with `method_schaeffer()` and `weights_hadamard(n = W)` stalled at iteration <n> before converging.
      x The result isn't positive-definite: its smallest eigenvalue is <x>.

# small negative eigenvalues can end up below tol

    Code
      fit <- bend(tiny_negative_matrix(), method = method_schaeffer(), type = "V",
      control = no_trace)
    Condition
      Warning in `bend()`:
      Bending with `method_schaeffer()` and `weights_none()` stalled at iteration 2 before converging.
      x The smallest eigenvalue of the result, 1e-08, is positive but not above `tol = 1.49e-08`.
      i Lower `tol` in `bend_control()` if eigenvalues this small are acceptable.

# method_schaeffer() needs a positive eigenvalue

    Code
      bend(-diag(3), method = method_schaeffer(), type = "V")
    Condition
      Error in `method_schaeffer()`:
      ! Can't compute the target of the bend method.
      Caused by error in `schaeffer_target()`:
      ! Schaeffer's method needs a matrix with a positive eigenvalue.
      x The largest eigenvalue of `mat` is -1.

