# print() summarises the result

    Code
      print(bend(V, method_jorjani(), weights = weights_hadamard(n = W), control = no_trace),
      digits = 3)
    Output
      <bend> 5x5 (co)variance matrix
      v Positive-definite after 428 iterations
        Method                      method_jorjani()
        Weights                     weights_hadamard(n = W)
        Smallest eigenvalue         -18.5 -> 1.21e-06
        Condition number            320,000,000
        Largest correlation change  0.800 -> 0.597  [2, 4]
        Largest variance change     100 -> 101  [3], +0.7%
      
            [,1]  [,2]  [,3]  [,4]  [,5]
      [1,] 100.2  94.5  82.9  43.6  39.2
      [2,]  94.5 100.6  94.0  60.0  45.8
      [3,]  82.9  94.0 100.7  84.9  73.1
      [4,]  43.6  60.0  84.9 100.3  94.2
      [5,]  39.2  45.8  73.1  94.2 100.2
      # `summary()` shows all changes, `plot()` draws them
    Code
      print(bend(V, method_jorjani(), control = bend_control(trace = TRUE)), digits = 3)
    Output
      <bend> 5x5 (co)variance matrix
      v Positive-definite after 1 iteration
        Method                      method_jorjani()
        Weights                     weights_none()
        Smallest eigenvalue         -18.5 -> 0.0001
        Condition number            3,990,000
        Largest correlation change  0.800 -> 0.696  [2, 4]
        Largest variance change     100 -> 106  [2], +6.5%
      
            [,1]  [,2]  [,3]  [,4]  [,5]
      [1,] 103.2  90.8  79.5  44.5  37.1
      [2,]  90.8 106.5  94.2  74.1  44.5
      [3,]  79.5  94.2 102.3  94.2  79.5
      [4,]  44.5  74.1  94.2 106.5  90.8
      [5,]  37.1  44.5  79.5  90.8 103.2
      # `summary()` shows all changes, `plot()` draws them
    Code
      print(unchanged, digits = 3)
    Output
      <bend> 5x5 (co)variance matrix
      x Not positive-definite after 1 iteration
        Method               method_jorjani()
        Weights              weights_hadamard(...), 10 elements fixed
        Smallest eigenvalue  -18.5
        Condition number     NA
      
           [,1] [,2] [,3] [,4] [,5]
      [1,]  100   95   80   40   40
      [2,]   95  100   95   80   40
      [3,]   80   95  100   95   80
      [4,]   40   80   95  100   95
      [5,]   40   40   80   95  100
      # `summary()` shows all changes, `plot()` draws them
    Code
      print(bend(V, method = method_jorjani(), weights = weights_hadamard(
        multipliers = one_fixed), control = no_trace), digits = 3)
    Output
      <bend> 5x5 (co)variance matrix
      v Positive-definite after 439 iterations
        Method                      method_jorjani()
        Weights                     weights_hadamard(multipliers = one_fixed), 1 element fixed
        Smallest eigenvalue         -18.5 -> 1.76e-06
        Condition number            220,000,000
        Largest correlation change  0.800 -> 0.594  [2, 4]
        Largest variance change     100 -> 101  [3], +0.7%
      
            [,1]  [,2]  [,3]  [,4]  [,5]
      [1,] 100.2  95.0  83.3  43.6  39.2
      [2,]  95.0 100.6  94.0  59.7  45.9
      [3,]  83.3  94.0 100.7  84.8  73.1
      [4,]  43.6  59.7  84.8 100.3  94.2
      [5,]  39.2  45.9  73.1  94.2 100.2
      # `summary()` shows all changes, `plot()` draws them
    Code
      print(ill_conditioned, digits = 3)
    Output
      <bend> 5x5 (co)variance matrix
      x Positive-definite but not converged after 2 iterations
        Method                      method_schaeffer()
        Weights                     weights_none()
        Smallest eigenvalue         -18.5 -> 0.0774
        Condition number            5,161
        Largest correlation change  0.800 -> 0.695  [2, 4]
        Largest variance change     100 -> 107  [2], +6.5%
      
            [,1]  [,2]  [,3]  [,4]  [,5]
      [1,] 103.2  90.8  79.4  44.6  37.1
      [2,]  90.8 106.5  94.1  74.1  44.6
      [3,]  79.4  94.1 102.5  94.1  79.4
      [4,]  44.6  74.1  94.1 106.5  90.8
      [5,]  37.1  44.6  79.4  90.8 103.2
      # `summary()` shows all changes, `plot()` draws them
    Code
      print(bend(V, method_jorjani(), control = bend_control(max_correlation = 0.8,
        trace = FALSE)), digits = 3)
    Output
      <bend> 5x5 (co)variance matrix
      v Positive-definite after 1 iteration
        Method                      method_jorjani()
        Weights                     weights_none()
        Smallest eigenvalue         -18.5 -> 0.0001
        Condition number            3,740,000
        Largest correlation change  0.950 -> 0.780  [1, 2]
        Largest variance change     100 -> 102  [2], +1.7%
        Correlations capped at      0.8
      
            [,1]  [,2] [,3]  [,4]  [,5]
      [1,] 100.7  78.9   80  41.1  39.3
      [2,]  78.9 101.7   80  78.3  41.1
      [3,]  80.0  80.0  100  80.0  80.0
      [4,]  41.1  78.3   80 101.7  78.9
      [5,]  39.3  41.1   80  78.9 100.7
      # `summary()` shows all changes, `plot()` draws them
    Code
      print(bend(with_gaps(V), method_jorjani(), fill = fill_trio(), control = no_trace),
      digits = 3)
    Output
      <bend> 5x5 (co)variance matrix
      v Positive-definite after 1 iteration
        Method                      method_jorjani()
        Weights                     weights_none()
        Fill                        fill_trio(), 1 element filled
        Smallest eigenvalue         -18.8 -> 0.0001
        Condition number            3,970,000
        Largest correlation change  0.800 -> 0.696  [2, 4]
        Largest variance change     100 -> 107  [2], +7.1%
      
            [,1]  [,2]  [,3]  [,4]  [,5]
      [1,] 102.8  90.6  74.2  43.9  36.9
      [2,]  90.6 107.1  93.5  74.0  44.9
      [3,]  74.2  93.5 101.0  95.7  79.0
      [4,]  43.9  74.0  95.7 105.6  90.8
      [5,]  36.9  44.9  79.0  90.8 103.4
      # `summary()` shows all changes, `plot()` draws them
    Code
      print(bend(V, method = method_scaled_clip(), control = bend_control(digits = 4,
        trace = FALSE)), digits = 3)
    Output
      <bend> 5x5 (co)variance matrix
      v Positive-definite after 1 iteration
        Method                      method_scaled_clip()
        Weights                     weights_none()
        Smallest eigenvalue         -18.5 -> 0.398
        Condition number            1,004
        Largest correlation change  0.800 -> 0.693  [2, 4]
        Largest variance change     100 -> 107  [2], +6.7%
        Rounded to                  4 significant digits
      
            [,1]  [,2]  [,3]  [,4]  [,5]
      [1,] 103.3  90.8  79.4  44.6  37.0
      [2,]  90.8 106.7  94.1  74.0  44.6
      [3,]  79.4  94.1 102.6  94.1  79.4
      [4,]  44.6  74.0  94.1 106.7  90.8
      [5,]  37.0  44.6  79.4  90.8 103.3
      # `summary()` shows all changes, `plot()` draws them
    Code
      print(bend(RG, method_jorjani(), type = "R", control = no_trace))
    Output
      <bend> 14x14 correlation matrix
      v Positive-definite after 1 iteration
        Method                      method_jorjani()
        Weights                     weights_none()
        Smallest eigenvalue         -0.506 -> 0.000173
        Condition number            25,339
        Largest correlation change  0.970 -> 0.773  [FSTC, CI]
      
                  MAS    MET     KET   MY305   PY305   FY305    ASCS   ADSCC APROPER
      MAS      1.0000 0.4182  0.1529  0.1532  0.0563 -0.0310  0.7646  0.6355 -0.1522
      MET      0.4182 1.0000  0.3461  0.1787  0.1393  0.0359  0.1973  0.1900  0.0118
      KET      0.1529 0.3461  1.0000  0.0140  0.0256  0.0526  0.0915 -0.0558 -0.0212
      MY305    0.1532 0.1787  0.0140  1.0000  0.8381  0.6337 -0.0424  0.0914 -0.3938
      PY305    0.0563 0.1393  0.0256  0.8381  1.0000  0.8126 -0.0743  0.0590 -0.0738
      FY305   -0.0310 0.0359  0.0526  0.6337  0.8126  1.0000 -0.1120 -0.0143  0.0808
      ASCS     0.7646 0.1973  0.0915 -0.0424 -0.0743 -0.1120  1.0000  0.8648  0.0197
      ADSCC    0.6355 0.1900 -0.0558  0.0914  0.0590 -0.0143  0.8648  1.0000 -0.0078
      APROPER -0.1522 0.0118 -0.0212 -0.3938 -0.0738  0.0808  0.0197 -0.0078  1.0000
      # 5 more traits: AFATPER, CTFS, FSTC, NUMS, CI
      # `as.matrix()` gives the whole matrix
      # `summary()` shows all changes, `plot()` draws them

# print() describes a method or the control settings

    Code
      method_scaled_clip(eps = 0.002)
    Output
      <bendR_method> method_scaled_clip(eps = 0.002)
        Matrix types  (co)variance, correlation
        Weights       any
      # use it in `bend(method = )`
    Code
      new_bend_method(step = function(mat) mat, supports = "R", weights = "none",
      call = quote(my_method()))
    Output
      <bendR_method> my_method()
        Matrix types  correlation
        Weights       weights_none() only
      # use it in `bend(method = )`
    Code
      weights_hadamard(n = W)
    Output
      <bendR_weights> weights_hadamard(n = W)
      # use it in `bend(weights = )`
    Code
      new_weight_method(init = function() 1, update = function(mat, target) target,
      call = quote(my_weights()))
    Output
      <bendR_weights> my_weights()
        Update  its own update()
      # use it in `bend(weights = )`
    Code
      fill_within_bounds(fill_mean())
    Output
      <bendR_fill> fill_within_bounds(fill_mean())
      # use it in `bend(fill = )` or `fill_missing()`
    Code
      bend_control()
    Output
      <bendR_control>
        max_iter         10,000
        tol              1.49e-08
        max_condition    no limit
        max_correlation  no limit
        digits           no rounding
        trace            TRUE
    Code
      bend_control(max_iter = 1e+05, max_condition = 1000, digits = 4)
    Output
      <bendR_control>
        max_iter         100,000
        tol              1.49e-08
        max_condition    1,000
        max_correlation  no limit
        digits           4 (decimals or significant digits, by matrix type)
        trace            TRUE
    Code
      bend_control(max_correlation = 0.8, digits = 1, rounding = "decimals")
    Output
      <bendR_control>
        max_iter         10,000
        tol              1.49e-08
        max_condition    no limit
        max_correlation  0.8
        digits           1 decimal
        trace            TRUE

# print() checks its arguments

    Code
      print(fit, SE = W)
    Condition <rlib_error_dots_nonempty>
      Error in `print()`:
      ! `...` must be empty.
      x Problematic argument:
      * SE = W
    Code
      print(method_jorjani(), bogus = 1)
    Condition <rlib_error_dots_nonempty>
      Error in `print()`:
      ! `...` must be empty.
      x Problematic argument:
      * bogus = 1
    Code
      print(weights_none(), bogus = 1)
    Condition <rlib_error_dots_nonempty>
      Error in `print()`:
      ! `...` must be empty.
      x Problematic argument:
      * bogus = 1
    Code
      print(fill_trio(), bogus = 1)
    Condition <rlib_error_dots_nonempty>
      Error in `print()`:
      ! `...` must be empty.
      x Problematic argument:
      * bogus = 1
    Code
      print(bend_control(), bogus = 1)
    Condition <rlib_error_dots_nonempty>
      Error in `print()`:
      ! `...` must be empty.
      x Problematic argument:
      * bogus = 1
    Code
      print(sens, bogus = 1)
    Condition <rlib_error_dots_nonempty>
      Error in `print()`:
      ! `...` must be empty.
      x Problematic argument:
      * bogus = 1
    Code
      print(summary(fit), bogus = 1)
    Condition <rlib_error_dots_nonempty>
      Error in `print()`:
      ! `...` must be empty.
      x Problematic argument:
      * bogus = 1
    Code
      print(summary(sens), bogus = 1)
    Condition <rlib_error_dots_nonempty>
      Error in `print()`:
      ! `...` must be empty.
      x Problematic argument:
      * bogus = 1

# print() checks that digits is a whole number

    Code
      print(fit, digits = "a")
    Condition <rlang_error>
      Error in `print()`:
      ! `digits` must be a whole number, not the string "a".
    Code
      print(summary(fit), digits = "a")
    Condition <rlang_error>
      Error in `print()`:
      ! `digits` must be a whole number, not the string "a".
    Code
      print(sens, digits = "a")
    Condition <rlang_error>
      Error in `print()`:
      ! `digits` must be a whole number, not the string "a".
    Code
      print(summary(sens), digits = "a")
    Condition <rlang_error>
      Error in `print()`:
      ! `digits` must be a whole number, not the string "a".

