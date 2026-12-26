# No filling

`fill_none()` is the default of
[`bend()`](https://tstev.github.io/bendR/reference/bend.md). It doesn't
fill missing elements, so
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) stops with
an error when the matrix has `NA`. Choose a fill method, such as
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md),
[`fill_mean()`](https://tstev.github.io/bendR/reference/fill_mean.md) or
[`fill_value()`](https://tstev.github.io/bendR/reference/fill_value.md),
to say how they are filled.

## Usage

``` r
fill_none()
```

## Value

An object of class `bendR_fill`.

## See also

Other fill methods:
[`fill_mean()`](https://tstev.github.io/bendR/reference/fill_mean.md),
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md),
[`fill_value()`](https://tstev.github.io/bendR/reference/fill_value.md),
[`fill_within_bounds()`](https://tstev.github.io/bendR/reference/fill_within_bounds.md)

## Examples

``` r
bend(V, method_jorjani(), fill = fill_none(), type = "V")
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_jorjani()
#>   Weights                     weights_none()
#>   Smallest eigenvalue         -18.5 → 0.0001
#>   Condition number            3,990,000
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
```
