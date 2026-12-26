# Schaeffer's bending method

Replaces negative eigenvalues by small positive values and reconstructs
the matrix, as described by Schaeffer (2014) .

## Usage

``` r
method_schaeffer()
```

## Value

An object of class `bendR_method`.

## Details

Use it for unweighted bending. With weights it rarely converges; see
"Weighted bending".

## Small negative eigenvalues

The method changes the matrix as little as possible, so a small negative
eigenvalue becomes a very small positive one. With \\p = 1\\, `-1e-4`
becomes about `1e-8`. That is below the default `bend_control(tol = )`
of about `1.5e-8`, so
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) reports
`converged = FALSE` and warns. Lower `tol` if eigenvalues that small are
acceptable, or use
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
whose floor `eps` you choose.

## Condition number

`method_schaeffer()` has no floor to set. It only changes negative
eigenvalues, so it can't lower the condition number of a matrix that is
already positive-definite. Use a method with a floor, or a larger
`max_condition`.

## Weighted bending

Combined with a weight method such as
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md),
this method rarely converges. Use
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
or
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
instead;
[`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md)
shows an example.

With weights, each step moves the matrix only part of the way to the
target, and this method replaces a negative eigenvalue by a value that
shrinks with the square of that eigenvalue. The smaller the negative
eigenvalue gets, the less a step moves it. It approaches 0 from below
but never crosses it, so the iteration stalls and
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) warns. In a
simulation of 2000 realistic matrices, 0.75% of weighted runs converged,
against 100% for weighted
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md).
The mbend package reports convergence because it sets the remaining
negative eigenvalues to a small positive value, but its results then
have a median condition number of about \\10^8\\.

## Algorithm

The published algorithm, for readers who want the details.

Negative eigenvalues are replaced by small positive values chosen so
that the reconstructed matrix remains close to the original.
Specifically, let \\s\\ be twice the sum of the negative eigenvalues,
\\t = 100 s^2 + 1\\, and \\p\\ the smallest positive eigenvalue. Each
negative eigenvalue \\n\\ is replaced by

\$\$n^\* = p (s - n)^2 / t.\$\$

The matrix needs at least one positive eigenvalue. For a correlation
matrix, the updated matrix is rescaled to a unit diagonal after each
iteration, as in
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md).

## References

Schaeffer LR (2014). “Making Covariance Matrices Positive Definite.”
<https://animalbiosciences.uoguelph.ca/~lrs/ELARES/PDforce.pdf>.

## See also

Other bend methods:
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md),
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md),
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md),
[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)

## Examples

``` r
bend(V, method = method_schaeffer(), type = "V")
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_schaeffer()
#>   Weights                     weights_none()
#>   Smallest eigenvalue         -18.5 → 0.0774
#>   Condition number            5,161
#>   Largest correlation change  0.800 → 0.695  [2, 4]
#>   Largest variance change     100 → 107  [2], +6.5%
#> 
#>       [,1]  [,2]  [,3]  [,4]  [,5]
#> [1,] 103.2  90.8  79.4  44.6  37.1
#> [2,]  90.8 106.5  94.1  74.1  44.6
#> [3,]  79.4  94.1 102.5  94.1  79.4
#> [4,]  44.6  74.1  94.1 106.5  90.8
#> [5,]  37.1  44.6  79.4  90.8 103.2
#> # `summary()` shows all changes, `plot()` draws them
```
