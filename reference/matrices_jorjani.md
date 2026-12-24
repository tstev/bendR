# Illustrative covariance and weight matrices

The small example that Jorjani et al. (2003) use to illustrate weighted
bending, with a covariance matrix that is not positive-definite (`V`,
their Matrix \[1\]) and the number of animals used to estimate each
element (`W`, their Matrix \[2\]). They weight by the reciprocal of the
number of animals, which is what `weights_hadamard(n = W)` does, and the
result reproduces their Matrix \[4\]. For a published matrix estimated
from data, see
[matrices_ren](https://tstev.github.io/bendR/reference/matrices_ren.md).

## Usage

``` r
V

W
```

## Format

`V` is a 5x5 covariance matrix for five traits. It is not
positive-definite.

`W` is a 5x5 matrix with the number of animals used to estimate each
element of `V`. Pass it as `weights_hadamard(n = W)`.

## Source

Jorjani H, Klei L, Emanuelson U (2003). “A Simple Method for Weighted
Bending of Genetic (Co)variance Matrices.” *Journal of Dairy Science*,
**86**(2), 677–679.
[doi:10.3168/jds.S0022-0302(03)73646-7](https://doi.org/10.3168/jds.S0022-0302%2803%2973646-7)
.

## See also

Other example data:
[`matrices_ren`](https://tstev.github.io/bendR/reference/matrices_ren.md)

## Examples

``` r
V
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]  100   95   80   40   40
#> [2,]   95  100   95   80   40
#> [3,]   80   95  100   95   80
#> [4,]   40   80   95  100   95
#> [5,]   40   40   80   95  100
is_pd(V)
#> [1] FALSE
W
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,] 1000  500   20   50  200
#> [2,]  500 1000  500    5   50
#> [3,]   20  500 1000   20   20
#> [4,]   50    5   20 1000  200
#> [5,]  200   50   20  200 1000
```
