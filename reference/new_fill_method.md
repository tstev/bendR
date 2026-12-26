# Create a fill method

A fill method proposes a value for each missing element (`NA`) of a
matrix. The methods all act on a correlation matrix. Use
`new_fill_method()` to add your own.
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md),
[`fill_mean()`](https://tstev.github.io/bendR/reference/fill_mean.md)
and
[`fill_value()`](https://tstev.github.io/bendR/reference/fill_value.md)
are built the same way.

## Usage

``` r
new_fill_method(fill, call = rlang::caller_call())
```

## Arguments

- fill:

  A function filling the missing elements. It has the argument `mat`, a
  correlation matrix with `NA` at the missing elements, and can have
  `missing`, a logical matrix that is `TRUE` at those elements. It
  returns the filled matrix.

- call:

  The call shown in messages about the fill method and stored in the
  result of [`bend()`](https://tstev.github.io/bendR/reference/bend.md).
  The default, the call that created the method, such as `fill_zero()`,
  rarely needs changing.

## Value

An object of class `bendR_fill`.

## Details

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) and
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md)
call `fill()` once, before bending, and only when the matrix has missing
elements. They check the pattern of missing elements, put the matrix on
the correlation scale and check what `fill()` returns. An error inside
`fill()`, or a result that fails these checks, is reported with the
`call` of the method, such as `fill_zero()`.
[bendR-extending](https://tstev.github.io/bendR/reference/bendR-extending.md)
has the whole contract, including how to
[`force()`](https://rdrr.io/r/base/force.html) the arguments of your
method.

## The `fill()` function

- `fill()` gets `mat` on the correlation scale, with a unit diagonal and
  `NA` at the missing elements.
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) divides a
  (co)variance matrix by the standard deviations of its traits first,
  and scales the filled correlations back, so one fill method works for
  both matrix types. Row and column names are kept.

- `fill()` can also have `missing`, a logical matrix that is `TRUE` at
  the missing elements, the same as `is.na(mat)`.

- `fill()` returns `mat` with every `NA` replaced by a correlation in
  \[-1, 1\], symmetrically, and all known elements unchanged. Changing
  estimates is the job of bending, so the filled matrix doesn't have to
  be positive-definite.

- `fill()` has no state and runs once. Anything else it needs is an
  argument of the function that creates the method.

[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md)
gives the interval that the known correlations allow for each missing
one, as
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md)
uses.
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md)
runs a fill method without bending.

## See also

[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md)
to fill a matrix without bending it.

Other extending bendR:
[`bendR-conditions`](https://tstev.github.io/bendR/reference/bendR-conditions.md),
[`bendR-extending`](https://tstev.github.io/bendR/reference/bendR-extending.md),
[`new_bend_method()`](https://tstev.github.io/bendR/reference/new_bend_method.md),
[`new_weight_method()`](https://tstev.github.io/bendR/reference/new_weight_method.md),
[`reconstruct()`](https://tstev.github.io/bendR/reference/reconstruct.md)

## Examples

``` r
RG_gaps <- RG
RG_gaps[1, 3] <- RG_gaps[3, 1] <- NA

# The smallest possible method: missing correlations are 0
fill_zero <- function() {
  new_fill_method(
    fill = function(mat) {
      mat[is.na(mat)] <- 0
      mat
    }
  )
}

bend(RG_gaps, method_jorjani(), fill = fill_zero(), type = "R")
#> Filled 1 missing element with `fill_zero()`.
#> <bend> 14x14 correlation matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_jorjani()
#>   Weights                     weights_none()
#>   Fill                        fill_zero(), 1 element filled
#>   Smallest eigenvalue         -0.516 → 0.000173
#>   Condition number            25,251
#>   Largest correlation change  0.970 → 0.774  [FSTC, CI]
#> 
#>           MAS    MET     KET   MY305   PY305   FY305    ASCS   ADSCC
#> MAS    1.0000 0.4131  0.0280  0.1583  0.0535 -0.0300  0.7569  0.6310
#> MET    0.4131 1.0000  0.3425  0.1764  0.1401  0.0353  0.1978  0.1916
#> KET    0.0280 0.3425  1.0000  0.0194  0.0236  0.0555  0.0902 -0.0633
#> MY305  0.1583 0.1764  0.0194  1.0000  0.8365  0.6334 -0.0463  0.0917
#> PY305  0.0535 0.1401  0.0236  0.8365  1.0000  0.8121 -0.0720  0.0584
#> FY305 -0.0300 0.0353  0.0555  0.6334  0.8121  1.0000 -0.1122 -0.0142
#> ASCS   0.7569 0.1978  0.0902 -0.0463 -0.0720 -0.1122  1.0000  0.8665
#> ADSCC  0.6310 0.1916 -0.0633  0.0917  0.0584 -0.0142  0.8665  1.0000
#> # 6 more traits: APROPER, AFATPER, CTFS, FSTC, NUMS, CI
#> # `as.matrix()` gives the whole matrix
#> # `summary()` shows all changes, `plot()` draws them

# The `missing` argument lets a method use only the known elements; see
# vignette("extending-bendR") for an example
```
