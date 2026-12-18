# print() summarises the result

    Code
      print(bend(V, weights = weights_hadamard(n = W), control = no_trace), digits = 3)
    Output
      <bend> 5x5 (co)variance matrix, method_jorjani(), weights_hadamard(n = W)
      positive-definite after 428 iterations; smallest eigenvalue -18.5 -> 1.21e-06; condition number 3.2e+08
      
            [,1]  [,2]  [,3]  [,4]  [,5]
      [1,] 100.2  94.5  82.9  43.6  39.2
      [2,]  94.5 100.6  94.0  60.0  45.8
      [3,]  82.9  94.0 100.7  84.9  73.1
      [4,]  43.6  60.0  84.9 100.3  94.2
      [5,]  39.2  45.8  73.1  94.2 100.2
    Code
      print(bend(V, control = bend_control(trace = TRUE)), digits = 3)
    Output
      <bend> 5x5 (co)variance matrix, method_jorjani(), weights_none()
      positive-definite after 1 iteration; smallest eigenvalue -18.5 -> 1e-04; condition number 3.99e+06
      Iteration trace in `$trace`
      
            [,1]  [,2]  [,3]  [,4]  [,5]
      [1,] 103.2  90.8  79.5  44.5  37.1
      [2,]  90.8 106.5  94.2  74.1  44.5
      [3,]  79.5  94.2 102.3  94.2  79.5
      [4,]  44.5  74.1  94.2 106.5  90.8
      [5,]  37.1  44.5  79.5  90.8 103.2
    Code
      print(unchanged, digits = 3)
    Output
      <bend> 5x5 (co)variance matrix, method_jorjani(), weights_hadamard(...)
      not positive-definite after 1 iteration; smallest eigenvalue -18.5 -> -18.5; condition number NA
      10 elements fixed by the weights (a multiplier of 0)
      
           [,1] [,2] [,3] [,4] [,5]
      [1,]  100   95   80   40   40
      [2,]   95  100   95   80   40
      [3,]   80   95  100   95   80
      [4,]   40   80   95  100   95
      [5,]   40   40   80   95  100
    Code
      print(bend(V, weights = weights_hadamard(multipliers = one_fixed), control = no_trace),
      digits = 3)
    Output
      <bend> 5x5 (co)variance matrix, method_jorjani(), weights_hadamard(multipliers = one_fixed)
      positive-definite after 439 iterations; smallest eigenvalue -18.5 -> 1.76e-06; condition number 2.2e+08
      1 element fixed by the weights (a multiplier of 0)
      
            [,1]  [,2]  [,3]  [,4]  [,5]
      [1,] 100.2  95.0  83.3  43.6  39.2
      [2,]  95.0 100.6  94.0  59.7  45.9
      [3,]  83.3  94.0 100.7  84.8  73.1
      [4,]  43.6  59.7  84.8 100.3  94.2
      [5,]  39.2  45.9  73.1  94.2 100.2
    Code
      print(ill_conditioned, digits = 3)
    Output
      <bend> 5x5 (co)variance matrix, method_schaeffer(), weights_none()
      positive-definite but not converged after 2 iterations; smallest eigenvalue -18.5 -> 0.0774; condition number 5.16e+03
      
            [,1]  [,2]  [,3]  [,4]  [,5]
      [1,] 103.2  90.8  79.4  44.6  37.1
      [2,]  90.8 106.5  94.1  74.1  44.6
      [3,]  79.4  94.1 102.5  94.1  79.4
      [4,]  44.6  74.1  94.1 106.5  90.8
      [5,]  37.1  44.6  79.4  90.8 103.2
    Code
      print(bend(V, control = bend_control(max_correlation = 0.8, trace = FALSE)),
      digits = 3)
    Output
      <bend> 5x5 (co)variance matrix, method_jorjani(), weights_none()
      positive-definite after 1 iteration; smallest eigenvalue -18.5 -> 1e-04; condition number 3.74e+06
      Absolute correlations capped at 0.8
      
            [,1]  [,2] [,3]  [,4]  [,5]
      [1,] 100.7  78.9   80  41.1  39.3
      [2,]  78.9 101.7   80  78.3  41.1
      [3,]  80.0  80.0  100  80.0  80.0
      [4,]  41.1  78.3   80 101.7  78.9
      [5,]  39.3  41.1   80  78.9 100.7
    Code
      print(bend(with_gaps(V), fill = fill_trio(), control = no_trace), digits = 3)
    Output
      <bend> 5x5 (co)variance matrix, method_jorjani(), weights_none()
      positive-definite after 1 iteration; smallest eigenvalue -18.8 -> 1e-04; condition number 3.97e+06
      1 missing element filled with fill_trio()
      
            [,1]  [,2]  [,3]  [,4]  [,5]
      [1,] 102.8  90.6  74.2  43.9  36.9
      [2,]  90.6 107.1  93.5  74.0  44.9
      [3,]  74.2  93.5 101.0  95.7  79.0
      [4,]  43.9  74.0  95.7 105.6  90.8
      [5,]  36.9  44.9  79.0  90.8 103.4
    Code
      print(bend(V, method = method_scaled_clip(), control = bend_control(digits = 4,
        trace = FALSE)), digits = 3)
    Output
      <bend> 5x5 (co)variance matrix, method_scaled_clip(), weights_none()
      positive-definite after 1 iteration; smallest eigenvalue -18.5 -> 0.398; condition number 1e+03
      Rounded to 4 significant digits
      
            [,1]  [,2]  [,3]  [,4]  [,5]
      [1,] 103.3  90.8  79.4  44.6  37.0
      [2,]  90.8 106.7  94.1  74.0  44.6
      [3,]  79.4  94.1 102.6  94.1  79.4
      [4,]  44.6  74.0  94.1 106.7  90.8
      [5,]  37.0  44.6  79.4  90.8 103.3

