# Create a weight method

A weight method decides how far each element moves from the current
matrix towards the target proposed by the bend method, with a
*multiplier* for each element between 0 and 1. A multiplier of 0 keeps
the element, and 1 moves it fully to the target. Use
`new_weight_method()` to add your own.
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)
is built the same way, and is the example to read.

## Usage

``` r
new_weight_method(init, update = NULL, call = rlang::caller_call())
```

## Arguments

- init:

  A function returning the state of the weight method. It is called
  once, before the first iteration, and can have `mat`, the input
  matrix, `type`, and `missing`, a logical matrix that is `TRUE` at the
  elements of `mat` that were missing and have been filled. With the
  default `update`, the state is the multipliers, either a single number
  or a matrix the size of `mat`, with values between 0 and 1.

- update:

  `NULL` for the default element-wise update with the multipliers (see
  "How the multipliers work" in
  [`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)),
  or a function returning the next weighted matrix. It has `mat`, the
  current matrix, and `target`, and can have `state`, the result of
  `init()`, which is the same in every iteration.

- call:

  The call shown in messages about the weight method and stored in the
  result of [`bend()`](https://tstev.github.io/bendR/reference/bend.md).
  The default, the call that created the weight method, such as
  `weights_half()`, rarely needs changing.

## Value

An object of class `bendR_weights`.

## Details

Most weight methods only need `init()`, which returns the multipliers
once, before the first iteration. A custom
[`update()`](https://rdrr.io/r/stats/update.html) replaces the
element-wise update.
[bendR-extending](https://tstev.github.io/bendR/reference/bendR-extending.md)
has the full contract, and
[`vignette("extending-bendR")`](https://tstev.github.io/bendR/articles/extending-bendR.md)
writes a weight method step by step.

## See also

Other extending bendR:
[`bendR-conditions`](https://tstev.github.io/bendR/reference/bendR-conditions.md),
[`bendR-extending`](https://tstev.github.io/bendR/reference/bendR-extending.md),
[`new_bend_method()`](https://tstev.github.io/bendR/reference/new_bend_method.md),
[`new_fill_method()`](https://tstev.github.io/bendR/reference/new_fill_method.md),
[`reconstruct()`](https://tstev.github.io/bendR/reference/reconstruct.md)

## Examples

``` r
# Move every element halfway towards the target
weights_half <- function() {
  new_weight_method(init = \() 0.5)
}

bend(V, method_jorjani(), weights = weights_half(), type = "V")
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 18 iterations
#>   Method                      method_jorjani()
#>   Weights                     weights_half()
#>   Smallest eigenvalue         -18.5 → 2.93e-05
#>   Condition number            13,600,000
#>   Largest correlation change  0.800 → 0.696  [2, 4]
#>   Largest variance change     100 → 106  [2], +6.5%
#> 
#>       [,1]  [,2]  [,3]  [,4]  [,5]
#> [1,] 103.2  90.8  79.5  44.5  37.1
#> [2,]  90.8 106.5  94.2  74.1  44.5
#> [3,]  79.5  94.2 102.3  94.2  79.5
#> [4,]  44.5  74.1  94.2 106.5  90.8
#> [5,]  37.1  44.5  79.5  90.8 103.2
#> # `summary()` shows all changes, `plot()` draws them

# A custom `update()` computes the next matrix itself; see
# vignette("extending-bendR") for an example
```
