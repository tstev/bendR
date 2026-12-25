# Keep a fill within the bounds of the known correlations

Wraps a fill method so that its fills agree with the known correlations.
A filled value outside the interval of
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md)
is moved to the nearest bound, and a value inside it is left as it is.
Use it with a fill that doesn't look at the known elements around a
missing one, such as a mean from
[`fill_mean()`](https://tstev.github.io/bendR/reference/fill_mean.md), a
prior value from
[`fill_value()`](https://tstev.github.io/bendR/reference/fill_value.md)
or a method of your own.

## Usage

``` r
fill_within_bounds(fill)
```

## Arguments

- fill:

  The fill method to keep within the bounds, created by a `fill_*()`
  function or
  [`new_fill_method()`](https://tstev.github.io/bendR/reference/new_fill_method.md).

## Value

An object of class `bendR_fill`.

## Details

A mean or a prior value can contradict the known correlations. With
correlations of 0.8 between traits A and B and between B and C, the
correlation between A and C can't be below 0.28. A fill of 0 would make
bending move the two known correlations too; within the bounds the fill
is 0.28, and the estimates are disturbed less.

Phenotypic correlations are often usable stand-ins for genetic ones
Cheverud (1988) ; wrapping such a prior in `fill_within_bounds()` keeps
it within what the known genetic correlations allow.

The bounds come from the known elements only, as in
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md),
so the result doesn't depend on the order of the traits. A fill within
them is consistent with every trio of traits, though the whole matrix
may still need bending.
[`summary()`](https://rdrr.io/r/base/summary.html) of the result of
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) shows each
fill with its bounds.

## Intervals that don't overlap

When the known correlations contradict each other, there is no interval
to keep the fill in, only a gap between intervals; see "Intervals that
don't overlap" in
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md).
A fill in the gap is left as it is, and one outside it is moved to the
nearer end of the gap. Every value in the gap violates the trios equally
little in total.

## References

Cheverud JM (1988). “A Comparison of Genetic and Phenotypic
Correlations.” *Evolution*, **42**(5), 958–968.
[doi:10.1111/j.1558-5646.1988.tb02514.x](https://doi.org/10.1111/j.1558-5646.1988.tb02514.x)
.

## See also

[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md) to
fill with the midpoint of the bounds.

Other fill methods:
[`fill_mean()`](https://tstev.github.io/bendR/reference/fill_mean.md),
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`fill_none()`](https://tstev.github.io/bendR/reference/fill_none.md),
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md),
[`fill_value()`](https://tstev.github.io/bendR/reference/fill_value.md)

## Examples

``` r
# Assuming no correlation contradicts two known correlations of 0.8
mat <- matrix(c(1, 0.8, NA, 0.8, 1, 0.8, NA, 0.8, 1), nrow = 3)
fill_missing(mat, fill = fill_value(0), type = "R")[1, 3]
#> Filled 1 missing element with `fill_value(0)`.
#> [1] 0
fill_missing(mat, fill = fill_within_bounds(fill_value(0)), type = "R")[1, 3]
#> Filled 1 missing element with `fill_within_bounds(fill_value(0))`.
#> [1] 0.28

# Phenotypic correlations as prior values for missing genetic ones, kept
# within what the known genetic correlations allow
RG_gaps <- RG
RG_gaps["MAS", "ASCS"] <- RG_gaps["ASCS", "MAS"] <- NA
RP["MAS", "ASCS"]
#> [1] 0.22

fit <- bend(
  RG_gaps,
  method = method_jorjani(),
  fill = fill_within_bounds(fill_value(RP))
)
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with `fill_within_bounds(fill_value(RP))`.
summary(fit)$filled
#>   row  col    filled    result     lower     upper
#> 1 MAS ASCS 0.4926629 0.5070314 0.4926629 0.8341121
```
