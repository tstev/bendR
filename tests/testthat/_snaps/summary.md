# summary() checks its arguments

    Code
      summary(fit, se = 0.1)
    Condition <rlang_error>
      Error in `summary()`:
      ! `se` must be a matrix, not the number 0.1.
    Code
      summary(fit, se = RG_SE[1:3, 1:3])
    Condition <rlang_error>
      Error in `summary()`:
      ! `se` must have the same dimensions as the bent matrix.
      i The bent matrix is a 14x14 matrix.
      x `se` is a 3x3 matrix.
    Code
      summary(fit, se = missing)
    Condition <rlang_error>
      Error in `summary()`:
      ! `se` can't contain NA values, except at the filled elements.
      x It is NA at 1 element that wasn't filled.
    Code
      summary(fit, se = negative)
    Condition <rlang_error>
      Error in `summary()`:
      ! `se` can't contain negative values.
    Code
      summary(fit, se = renamed)
    Condition <rlang_error>
      Error in `summary()`:
      ! `se` must have the same row and column names as the bent matrix, in any order.
      x Names in only one of them: "other" and "MAS".
      i Remove the names of one of them to match by position.
    Code
      summary(fit, SE = RG_SE)
    Condition <rlib_error_dots_nonempty>
      Error in `summary()`:
      ! `...` must be empty.
      x Problematic argument:
      * SE = RG_SE

# print() of summary() describes the changes in standard errors

    Code
      fit <- bend(RG, method_jorjani(), type = "R", control = no_trace)
      summary(fit, se = RG_SE)
    Output
      <summary.bend> 14x14 correlation matrix
      v Positive-definite after 1 iteration
        Method   method_jorjani()
        Weights  weights_none()
      
                            before    after
        Smallest eigenvalue -0.506 0.000173
        Condition number        NA   25,339
      
      Absolute changes
                       mean    rms largest         at
        Correlations 0.0322 0.0531   0.197 [FSTC, CI]
      
      Changes relative to the standard errors
        More than 1 SE    13 of 89 elements
        More than 2 SE    7 of 89 elements
        Root mean square  2.47 SE
        Largest           19.7 SE  [FSTC, CI]
        SE of 0           2 of 2 elements moved, by at most 0.0719
      
      Distance from the input
        Frobenius norm  0.717, 11.4% of the input
        Spectral norm   0.53, the largest for a trait combination
    Code
      print_se(summary(fit, se = only_zero)$se, digits = 3)
    Output
      
      Changes relative to the standard errors
        SE of 0  91 of 91 elements moved, by at most 0.197
    Code
      fit_w <- bend(RG, method_jorjani(), weights = weighted, type = "R", control = no_trace)
      print_se(summary(fit_w, se = RG_SE)$se, digits = 3)
    Output
      
      Changes relative to the standard errors
        More than 1 SE    35 of 89 elements
        More than 2 SE    15 of 89 elements
        Root mean square  1.41 SE
        Largest           4.14 SE  [MY305, CI]
        SE of 0           0 of 2 elements moved

# print() of summary() describes the changes

    Code
      summary(bend(V, method_jorjani(), weights = weights_hadamard(n = W), control = no_trace))
    Output
      <summary.bend> 5x5 (co)variance matrix
      v Positive-definite after 428 iterations
        Method   method_jorjani()
        Weights  weights_hadamard(n = W)
      
                            before       after
        Smallest eigenvalue  -18.5    1.21e-06
        Condition number        NA 320,000,000
      
      Absolute changes
                              mean    rms largest     at
        Correlations        0.0541 0.0794   0.203 [2, 4]
        (Co)variances         3.63   6.37      20 [2, 4]
        Variances, relative   0.4%   0.5%    0.7%    [3]
      
      Distance from the input
        Frobenius norm  34.9, 8.5% of the input
        Spectral norm   23, the largest for a trait combination
    Code
      summary(bend(V, method = method_jorjani(), weights = weights_hadamard(
        multipliers = fixed), control = no_trace))
    Output
      <summary.bend> 5x5 (co)variance matrix
      v Positive-definite after 813 iterations
        Method   method_jorjani()
        Weights  weights_hadamard(multipliers = fixed), 2 elements fixed
      
                            before       after
        Smallest eigenvalue  -18.5    5.62e-07
        Condition number        NA 687,000,000
      
      Absolute changes
                             mean  rms largest     at
        Correlations        0.054 0.08   0.199 [2, 4]
        (Co)variances        3.57 6.39    19.5 [2, 4]
        Variances, relative  0.5% 0.6%    0.9%    [2]
      
      Distance from the input
        Frobenius norm  35, 8.5% of the input
        Spectral norm   22.5, the largest for a trait combination
    Code
      summary(bend(RG, method = method_schaeffer(), control = no_trace))
    Output
      <summary.bend> 14x14 correlation matrix
      v Positive-definite after 1 iteration
        Method   method_schaeffer()
        Weights  weights_none()
      
                            before    after
        Smallest eigenvalue -0.506 0.000138
        Condition number        NA   31,803
      
      Absolute changes
                       mean    rms largest         at
        Correlations 0.0322 0.0531   0.197 [FSTC, CI]
      
      Distance from the input
        Frobenius norm  0.717, 11.4% of the input
        Spectral norm   0.53, the largest for a trait combination
    Code
      print(summary(bend(named, method_jorjani(), control = no_trace)), digits = 3)
    Output
      <summary.bend> 5x5 (co)variance matrix
      v Positive-definite after 1 iteration
        Method   method_jorjani()
        Weights  weights_none()
      
                            before     after
        Smallest eigenvalue  -18.5    0.0001
        Condition number        NA 3,990,000
      
      Absolute changes
                             mean   rms largest       at
        Correlations        0.051 0.058   0.104 [t2, t4]
        (Co)variances        3.37  3.93     6.5 [t2, t2]
        Variances, relative  4.3%  4.7%    6.5%     [t2]
      
      Distance from the input
        Frobenius norm  18.8, 4.6% of the input
        Spectral norm   18.5, the largest for a trait combination
    Code
      summary(bend(RG, method_jorjani(), control = bend_control(max_correlation = 0.8,
        trace = FALSE)))
    Output
      <summary.bend> 14x14 correlation matrix
      v Positive-definite after 1 iteration
        Method                  method_jorjani()
        Weights                 weights_none()
        Correlations capped at  0.8
      
                            before    after
        Smallest eigenvalue -0.506 0.000176
        Condition number        NA   24,696
      
      Absolute changes
                       mean    rms largest         at
        Correlations 0.0333 0.0604   0.272 [FSTC, CI]
      
      Distance from the input
        Frobenius norm  0.815, 13.0% of the input
        Spectral norm   0.534, the largest for a trait combination
    Code
      print(summary(bend(with_gaps(RG, rbind(c(1, 4), c(2, 9))), method = method_jorjani(),
      fill = fill_trio(), control = no_trace)), digits = 3)
    Output
      <summary.bend> 14x14 correlation matrix
      v Positive-definite after 1 iteration
        Method   method_jorjani()
        Weights  weights_none()
        Fill     fill_trio(), 2 elements filled
      
                            before    after
        Smallest eigenvalue -0.509 0.000174
        Condition number        NA   25,428
      
      Absolute changes
                       mean    rms largest         at
        Correlations 0.0326 0.0532   0.197 [FSTC, CI]
      
      Distance from the input
        Frobenius norm  0.71, 11.3% of the input
        Spectral norm   0.532, the largest for a trait combination
      
      Filled correlations
                       filled   bent lower bound upper bound
        [MAS, MY305]    0.205  0.199      -0.058       0.468
        [MET, APROPER] -0.101 -0.095      -0.944       0.742

