# Jorjani's bending method

Floors the eigenvalues at `eps` (`2 * eps` for correlation matrices) and
reconstructs the matrix, as described by Jorjani et al. (2003) . For
correlation matrices the eigenvalues are rescaled to keep the trace.

## Usage

``` r
method_jorjani(eps = 1e-04)
```

## Arguments

- eps:

  The smallest eigenvalue allowed in the target, in the units of the
  matrix. The default is `1e-4`. A larger value gives a
  better-conditioned result but changes the matrix more; see "Floor and
  condition number".

## Value

An object of class `bendR_method`.

## Details

Combine with
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)
for Jorjani's weighted bending.

## Floor and condition number

The floor `eps` is absolute, in the units of the matrix, as published.
The same `eps` floors the eigenvalues of `100 * mat` relatively less
than those of `mat`.
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
has a floor relative to the largest eigenvalue instead.

`method_jorjani()` floors the eigenvalues at `eps`, in the units of the
matrix, so its target has a condition number of about the largest
eigenvalue divided by `eps`. For a (co)variance matrix, choose `eps`
around twice the largest eigenvalue divided by `max_condition`. For a
correlation matrix, choose half that, because the method floors the
eigenvalues of a correlation matrix at `2 * eps`.

Combine it with `bend_control(max_condition = )` to bound the condition
number of the result; see "Choosing max_condition" in
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md).

A result whose smallest eigenvalue is about `eps` may not be
positive-definite once its elements are rounded. With the default `eps`,
rounding to 3 decimals is often enough to undo the bend. "Rounding the
result" in
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md)
explains how to choose `eps` and `digits` together.

## Covariance matrices

All traits of a (co)variance matrix share the floor `eps`, so bending
can change the variances, and the result depends on the units of the
traits.
[`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md)
shows how much this can matter and how to keep the variances.

## Algorithm

The published algorithm, for readers who want the details.

Jorjani et al. (2003) describe two closely related procedures, one for
(co)variance matrices and one for correlation matrices. Both are
iterative and based on eigen-decomposition. Let \\V_n = U_n D_n U_n'\\
be the eigen-decomposition at iteration \\n\\, and let \\W\\ be a matrix
of multipliers (see
[`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md))
the same size as the input.

For **(co)variance matrices** (`type = "V"`):

1.  Replace \\D_n\\ with \\\Delta_n\\, where \\\delta\_{i,i} =
    \max(d\_{i,i}, \varepsilon)\\.

2.  Update: \$\$V\_{n+1} = V_n - \[V_n - U_n \Delta_n U_n'\] \odot
    W,\$\$ where \\\odot\\ is the Hadamard (element-wise) product.

For **correlation matrices** (`type = "R"`), steps 1 and 2 are replaced
to preserve the unit diagonal and fixed trace of a correlation matrix:

1.  Replace \\D_n\\ with \\D^\*\_n\\, where \\d^\*\_{i,i} =
    \max(d\_{i,i}, 2\varepsilon)\\.

2.  Rescale eigenvalues to preserve the trace: \$\$\delta\_{i,i} =
    d^\*\_{i,i} \\ \mathrm{tr}(D) / \mathrm{tr}(D^\*).\$\$

3.  Update: \$\$R^\*\_{n+1} = R_n - \[R_n - U_n \Delta_n U_n'\] \odot
    W.\$\$

4.  Rescale the diagonal to restore unit variances: \$\$r\_{i,j} =
    r^\*\_{i,j} / \sqrt{r^\*\_{i,i} \\ r^\*\_{j,j}}.\$\$

The floor of \\2\varepsilon\\ for correlation matrices is as published.
Without weights, \\W\\ is a matrix of ones.

## References

Jorjani H, Klei L, Emanuelson U (2003). “A Simple Method for Weighted
Bending of Genetic (Co)variance Matrices.” *Journal of Dairy Science*,
**86**(2), 677–679.
[doi:10.3168/jds.S0022-0302(03)73646-7](https://doi.org/10.3168/jds.S0022-0302%2803%2973646-7)
.

## See also

Other bend methods:
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md),
[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md),
[`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md),
[`method_weighted_nearest()`](https://tstev.github.io/bendR/reference/method_weighted_nearest.md)

## Examples

``` r
bend(V, method = method_jorjani(eps = 1e-3), type = "V")
#> <bend> 5x5 (co)variance matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_jorjani(eps = 0.001)
#>   Weights                     weights_none()
#>   Smallest eigenvalue         -18.5 → 0.001
#>   Condition number            399,000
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
