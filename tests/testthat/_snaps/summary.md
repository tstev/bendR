# print() of summary() describes the changes

    Code
      summary(bend(V, weights = weights_hadamard(n = W), control = no_trace))
    Output
      <summary.bend> 5x5 (co)variance matrix, method_jorjani(), weights_hadamard(n = W)
      positive-definite after 428 iterations
      
                          before     after
      smallest eigenvalue -18.52  1.21e-06
      condition number        NA 3.203e+08
      
      Changes (upper triangle with the diagonal):
        mean absolute deviation (aad)       3.625
        root mean squared deviation (rmsd)  6.369
        largest absolute change             20 at [2, 4]
      
      Changes in correlations (upper triangle without the diagonal):
        mean absolute deviation (aad)       0.05407
        root mean squared deviation (rmsd)  0.07935
        largest absolute change             0.2028 at [2, 4]
      
      Changes in variances (relative to the input):
        mean absolute change  0.3937%
        largest change        0.6955% at [3]
      
      Distance from the input:
        total (Frobenius norm)                           34.87
        relative to the input                            0.08452
        largest for a trait combination (spectral norm)  22.95
    Code
      summary(bend(V, weights = weights_hadamard(multipliers = fixed), control = no_trace))
    Output
      <summary.bend> 5x5 (co)variance matrix, method_jorjani(), weights_hadamard(multipliers = fixed)
      positive-definite after 813 iterations
      2 elements fixed by the weights (a multiplier of 0)
      
                          before     after
      smallest eigenvalue -18.52 5.625e-07
      condition number        NA 6.871e+08
      
      Changes (upper triangle with the diagonal):
        mean absolute deviation (aad)       3.568
        root mean squared deviation (rmsd)  6.393
        largest absolute change             19.52 at [2, 4]
      
      Changes in correlations (upper triangle without the diagonal):
        mean absolute deviation (aad)       0.05395
        root mean squared deviation (rmsd)  0.08
        largest absolute change             0.1986 at [2, 4]
      
      Changes in variances (relative to the input):
        mean absolute change  0.4695%
        largest change        0.8573% at [2]
      
      Distance from the input:
        total (Frobenius norm)                           34.99
        relative to the input                            0.08482
        largest for a trait combination (spectral norm)  22.5
    Code
      summary(bend(RG, method = method_schaeffer(), control = no_trace))
    Output
      <summary.bend> 14x14 correlation matrix, method_schaeffer(), weights_none()
      positive-definite after 1 iteration
      
                           before    after
      smallest eigenvalue -0.5065 0.000138
      condition number         NA 3.18e+04
      
      Changes (upper triangle without the diagonal):
        mean absolute deviation (aad)       0.03221
        root mean squared deviation (rmsd)  0.05313
        largest absolute change             0.1972 at [FSTC, CI]
      
      Distance from the input:
        total (Frobenius norm)                           0.7168
        relative to the input                            0.1144
        largest for a trait combination (spectral norm)  0.5296
    Code
      print(summary(bend(named, control = no_trace)), digits = 3)
    Output
      <summary.bend> 5x5 (co)variance matrix, method_jorjani(), weights_none()
      positive-definite after 1 iteration
      
                          before    after
      smallest eigenvalue  -18.5   0.0001
      condition number        NA 3.99e+06
      
      Changes (upper triangle with the diagonal):
        mean absolute deviation (aad)       3.37
        root mean squared deviation (rmsd)  3.93
        largest absolute change             6.5 at [t2, t2]
      
      Changes in correlations (upper triangle without the diagonal):
        mean absolute deviation (aad)       0.051
        root mean squared deviation (rmsd)  0.058
        largest absolute change             0.104 at [t2, t4]
      
      Changes in variances (relative to the input):
        mean absolute change  4.33%
        largest change        6.5% at [t2]
      
      Distance from the input:
        total (Frobenius norm)                           18.8
        relative to the input                            0.0455
        largest for a trait combination (spectral norm)  18.5
    Code
      summary(bend(RG, control = bend_control(max_correlation = 0.8, trace = FALSE)))
    Output
      <summary.bend> 14x14 correlation matrix, method_jorjani(), weights_none()
      positive-definite after 1 iteration
      Absolute correlations capped at 0.8
      
                           before     after
      smallest eigenvalue -0.5065 0.0001756
      condition number         NA  2.47e+04
      
      Changes (upper triangle without the diagonal):
        mean absolute deviation (aad)       0.03328
        root mean squared deviation (rmsd)  0.06044
        largest absolute change             0.2717 at [FSTC, CI]
      
      Distance from the input:
        total (Frobenius norm)                           0.8154
        relative to the input                            0.1301
        largest for a trait combination (spectral norm)  0.5342
    Code
      print(summary(bend(with_gaps(RG, rbind(c(1, 4), c(2, 9))), fill = fill_trio(),
      control = no_trace)), digits = 3)
    Output
      <summary.bend> 14x14 correlation matrix, method_jorjani(), weights_none()
      positive-definite after 1 iteration
      2 missing elements filled with fill_trio()
      
                          before    after
      smallest eigenvalue -0.509 0.000174
      condition number        NA 2.54e+04
      
      Changes (upper triangle without the diagonal):
        mean absolute deviation (aad)       0.0326
        root mean squared deviation (rmsd)  0.0532
        largest absolute change             0.197 at [FSTC, CI]
      
      Distance from the input:
        total (Frobenius norm)                           0.71
        relative to the input                            0.113
        largest for a trait combination (spectral norm)  0.532
      
      Filled elements (correlations, with their bounds):
                       filled  result   lower upper
        [MAS, MY305]    0.205  0.1991 -0.0579 0.468
        [MET, APROPER] -0.101 -0.0945 -0.9436 0.742

