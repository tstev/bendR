# pool_likelihood() refuses estimates with negative eigenvalues

    Code
      pool(parts, method)
    Condition <bendR_error_part_not_pd>
      Error in `pool()`:
      ! The matrices of `parts[[2]]` aren't positive-definite.
      i Make them positive-definite first, for example with `bend()`.

# pool_likelihood() warns when it hasn't converged

    Code
      fit <- pool(contradicting_parts(), method)
    Condition <bendR_warning_not_converged>
      Warning:
      Pooling hasn't converged after 2 iterations.
      i The result is positive-definite, but may not be the best fit.

# pool_likelihood() checks the components

    Code
      pool_likelihood(matrix(1, 3, 3))
    Condition <rlang_error>
      Error in `pool_likelihood()`:
      ! `...` must have one named argument per component.
      i For example, `pool_likelihood(line = matrix(1, 3, 3), plot = diag(3))`.
    Code
      pool_likelihood(line = matrix(1, 3, 3), plot = diag(4))
    Condition <rlang_error>
      Error in `pool_likelihood()`:
      ! All components must describe the same group of records.
      x The number of records is 3 and 4 for `line` and `plot`.
    Code
      pool_likelihood(line = matrix(-1, 3, 3), plot = diag(3))
    Condition <rlang_error>
      Error in `pool_likelihood()`:
      ! `line` can't have negative eigenvalues, because it describes covariances.
    Code
      pool_likelihood(line = 1, plot = 1)
    Condition <bendR_error_not_separable>
      Error in `pool_likelihood()`:
      ! This group of records can't tell the components apart.
      x A trait has 2 variances and covariances over `line` and `plot`, and the group only shows 1 of them.
      i Use a larger group, or one with records that are related in more ways.

# pool_component() checks the effects

    Code
      pool_component(1, intercept = c(1, 1), slope = c(0, 1))
    Condition <rlang_error>
      Error in `pool_component()`:
      ! Can't tell which rows belong to effect `slope`.
      i Use `slope = pool_effect(Z, TRAIT = "ROW")`. Only the first effect has the rows that are named after a trait.
    Code
      pool_component(1, slope = pool_effect(c(0, 1), a = "a_slope"))
    Condition <rlang_error>
      Error in `pool_component()`:
      ! The first effect, `slope`, must be a matrix. Its rows are the ones that are named after a trait.
    Code
      pool_component(diag(2), direct = diag(3))
    Condition <rlang_error>
      Error in `pool_component()`:
      ! `direct` must have a column for each of the 2 levels in `K`, and a row for each record.
    Code
      pool_effect(c(0, 1))
    Condition <rlang_error>
      Error in `pool_effect()`:
      ! `...` must name the row of each trait that has this effect.
      i For example, `pool_effect(Z, yield = "yield_slope")`.

# a pool method and a component print their effects

    Code
      line
    Output
      <bendR_pool_component>
        3 records per group
          intercept: the rows named after a trait
          slope: a in row a_slope
    Code
      pool_likelihood(line = line, plot = diag(3), min_eigenvalue = 0.01)
    Output
      <bendR_pool_method> pool_likelihood(...)
        line: 3 records per group
          intercept: the rows named after a trait
          slope: a in row a_slope
        plot: 3 records per group

