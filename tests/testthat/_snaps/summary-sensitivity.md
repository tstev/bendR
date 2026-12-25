# summary() of bend_sensitivity() checks its arguments

    Code
      summary(sens, se = matrix(1, 2, 2))
    Condition <rlang_error>
      Error in `summary()`:
      ! `se` must have the same dimensions as the bent matrix.
      i The bent matrix is a 5x5 matrix.
      x `se` is a 2x2 matrix.
    Code
      summary(sens, SE = W)
    Condition <rlib_error_dots_nonempty>
      Error in `summary()`:
      ! `...` must be empty.
      x Problematic argument:
      * SE = W
    Code
      print(summary(sens), n = "all")
    Condition <rlang_error>
      Error in `print()`:
      ! `n` must be a whole number, not the string "all".

# print() of the comparison shows the bends and marks the best

    Code
      sens <- bend_sensitivity(RG, method_jorjani(), weights = two_se_weights(),
      type = "R")
      summary(sens, se = RG_SE)
    Output
      <summary.bend_sensitivity> 14x14 correlation matrix
      v 2 of 2 bends converged
        Method   method_jorjani()
        Control  bend_control()
      
      Changes from the input, * is the best of a column
          weights change  largest  rms SE  > 2 SE  max SE   condition 
        1 none     11.4%*   0.197*   2.47       7*   19.7      25,339*
        2 se       32.7%    0.536    1.41*     15    4.14* 11,200,000 
      # `plot(bend = )` draws one of the bends
    Code
      print(summary(bend_sensitivity(V, method_jorjani(), weights = two_weights(),
      control = few)), n = 1)
    Output
      <summary.bend_sensitivity> 5x5 (co)variance matrix
      x 1 of 2 bends didn't converge
        Method   method_jorjani()
        Control  bend_control(max_iter = 20)
      
      Changes from the input, * is the best of a column
          weights change  largest  variance  condition 
        1 none      4.6%    0.104      6.5%  3,990,000 
      # 1 more in `$bends`
      # `plot(bend = )` draws one of the bends
    Code
      summary(bend_sensitivity(with_gaps(RG), method = list(low = method_jorjani(),
      high = method_jorjani(eps = 0.1)), fill = fill_trio(), type = "R"))
    Output
      <summary.bend_sensitivity> 14x14 correlation matrix
      v 2 of 2 bends converged
        Weights  weights_none()
        Fill     fill_trio()
        Control  bend_control()
      
      Changes from the input, * is the best of a column
          method change  largest  condition 
        1 low     11.5%*   0.197*    25,317 
        2 high    18.4%    0.286         25*
      # `plot(bend = )` draws one of the bends

