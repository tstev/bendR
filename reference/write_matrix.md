# Write a matrix to a file as its lower triangle

Writes a symmetric matrix, such as a bent matrix, to a text file that
other software can read, for example as the (co)variance matrix of a
mixed model. The values are rounded, and `write_matrix()` checks that
the matrix is still positive-definite as it is written.

## Usage

``` r
write_matrix(
  x,
  file,
  form = c("lower", "sparse"),
  digits = NULL,
  rounding = NULL
)
```

## Arguments

- x:

  A [`bend()`](https://tstev.github.io/bendR/reference/bend.md) result,
  or a symmetric numeric matrix.

- file:

  The path of the file to write.

- form:

  `"lower"` for the full lower triangle or `"sparse"` for lines of row,
  column and value. See "Forms".

- digits:

  The number of digits to write, a whole number of at least 0, or `NULL`
  (the default) to take it from `x`. Significant digits go up to 22. See
  "Digits".

- rounding:

  What `digits` counts, `"decimals"` or `"significant"` digits, or
  `NULL` (the default) to take it from `x`.

## Value

`file`, invisibly.

## Forms

- `"lower"`: the full lower triangle. Line `i` has the `i` values of row
  `i`, from the first column to the diagonal, separated by spaces.

- `"sparse"`: one line per element of the lower triangle, with the row
  number, the column number and the value. Elements that are 0 are left
  out.

Traits are numbered by their position in the matrix; names are not
written. Values are in fixed notation, without exponents.

## Digits

Rounding can undo a bend; see "Rounding the result" in
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md).
The digits are, in this order:

1.  `digits` and `rounding` as given here.

2.  Those of the bend, when `x` is a
    [`bend()`](https://tstev.github.io/bendR/reference/bend.md) result
    made with `bend_control(digits = )`. What is written is then what
    [`bend()`](https://tstev.github.io/bendR/reference/bend.md) checked.

3.  6 digits, with a message. They are decimals for a correlation matrix
    and significant digits for a (co)variance matrix.

Whatever the digits, `write_matrix()` warns when the matrix as written
is not positive-definite. This also covers a matrix that
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) didn't
check, such as a (co)variance matrix made with
[`cor2cov()`](https://tstev.github.io/bendR/reference/cor2cov.md) from a
bent correlation matrix.

## See also

Other bending functions:
[`autoplot.bend()`](https://tstev.github.io/bendR/reference/autoplot.bend.md),
[`autoplot.bend_sensitivity()`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md),
[`bend()`](https://tstev.github.io/bendR/reference/bend.md),
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md),
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md),
[`summary.bend_sensitivity()`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md),
[`tidy.bend()`](https://tstev.github.io/bendR/reference/tidy.bend.md)

## Examples

``` r
fit <- bend(
  V,
  method = method_scaled_clip(),
  control = bend_control(digits = 4),
  type = "V"
)

file <- tempfile(fileext = ".txt")
write_matrix(fit, file)
writeLines(readLines(file))
#> 103.3
#> 90.76 106.7
#> 79.4 94.09 102.6
#> 44.65 73.97 94.09 106.7
#> 37.02 44.65 79.4 90.76 103.3

write_matrix(fit, file, form = "sparse")
writeLines(readLines(file))
#> 1 1 103.3
#> 2 1 90.76
#> 2 2 106.7
#> 3 1 79.4
#> 3 2 94.09
#> 3 3 102.6
#> 4 1 44.65
#> 4 2 73.97
#> 4 3 94.09
#> 4 4 106.7
#> 5 1 37.02
#> 5 2 44.65
#> 5 3 79.4
#> 5 4 90.76
#> 5 5 103.3
```
