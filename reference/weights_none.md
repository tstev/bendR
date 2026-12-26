# No weighting

`weights_none()` is unweighted bending, the default of
[`bend()`](https://tstev.github.io/bendR/reference/bend.md). Every
element moves fully to the target proposed by the bend method.

## Usage

``` r
weights_none()
```

## Value

An object of class `bendR_weights`.

## See also

Other weight methods:
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)

## Examples

``` r
bend(V, method_jorjani(), weights = weights_none(), type = "V")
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
