# pool() warns about rows that are never in the same analysis

    Code
      fit <- pool(parts, pool_canonical())
    Condition <bendR_warning_never_together>
      Warning in `pool()`:
      2 pairs of rows are never in the same analysis.
      x "line: a and b" and "plot: a and b".
      i The estimates say nothing about these covariances, so don't use them.

# pool() says which rows it can't place

    Code
      pool(parts, pool_canonical())
    Condition <bendR_error_unknown_rows>
      Error in `pool()`:
      ! Can't tell what row "a_slope" of `line` is.
      x No matrix of `plot` has a row with that name, so it isn't a trait.
      i `pool_canonical()` needs the same rows in both matrices. `pool_likelihood()` can have several effects per trait.
    Code
      pool(parts, pool_likelihood(line = matrix(1, 3, 3), plot = diag(3)))
    Condition <bendR_error_unknown_rows>
      Error in `pool()`:
      ! Can't tell what row "a_slope" of `line` is.
      x No matrix of `plot` has a row with that name, so it isn't a trait.
      i If it is a second effect of a trait, say so in `pool_component()`, for example `slope = pool_effect(Z, TRAIT = "a_slope")`.

# a trait must have the same effects in all analyses

    Code
      pool(parts, pool_likelihood(line = line, plot = diag(3)))
    Condition <bendR_error_different_effects>
      Error in `pool()`:
      ! A trait must have the same effects in all analyses.
      x `parts[[2]]$line` has no row "a_slope", but other analyses do.

# pool() checks its input

    Code
      pool(parts)
    Condition <rlang_error>
      Error in `pool()`:
      ! `method` must be supplied.
      i Choose a pool method: `pool_canonical()` or `pool_likelihood()`.
    Code
      pool(parts[[1]], pool_canonical())
    Condition <rlang_error>
      Error in `pool()`:
      ! Each element of `parts` must be a list of matrices, not a matrix.
      i Give one list per analysis, such as `list(G = , E = )`.
    Code
      pool(unnamed, pool_canonical())
    Condition <rlang_error>
      Error in `pool()`:
      ! `parts[[2]]$plot` must have unique row names, and the same column names.
    Code
      pool(parts, pool_canonical(), weights = c(1, 2))
    Condition <rlang_error>
      Error in `pool()`:
      ! `weights` must have a positive number for each of the 3 analyses.
    Code
      pool(parts, pool_likelihood(G = matrix(1, 3, 3), E = diag(3)))
    Condition <rlang_error>
      Error in `pool()`:
      ! `parts` and `method` must have the same components.
      x `parts` has "line" and "plot".
      x `method` has "G" and "E".

# pool() has a print method

    Code
      print(fit)
    Output
      <pool> 2 components from 3 analyses
      v Positive-definite
        Method                       pool_canonical()
        Weights                      equal
        Smallest eigenvalue of line  -0.0437 -> 0.000442
        Smallest eigenvalue of plot  0.48 -> 0.437
      
      line
            a     b     c
      a 0.414 0.343 0.092
      b 0.343 0.420 0.306
      c 0.092 0.306 0.410
      
      plot
            a     b     c
      a 0.586 0.137 0.108
      b 0.137 0.580 0.134
      c 0.108 0.134 0.590

