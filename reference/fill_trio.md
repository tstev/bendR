# Fill missing elements from the bounds of their trios

Fills each missing correlation from the interval that the known
correlations allow for it, as given by
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md).
It uses the middle by default, or one of the ends or a random point.
Unlike
[`fill_mean()`](https://tstev.github.io/bendR/reference/fill_mean.md),
it uses what the known elements say about the missing one. When traits A
and B are strongly correlated, and B and C too, the filled correlation
between A and C is high as well.

## Usage

``` r
fill_trio(at = c("middle", "lower", "upper", "random"))

fill_lower()

fill_middle()

fill_upper()
```

## Arguments

- at:

  Where in the interval to fill: `"middle"` (the default), `"lower"`,
  `"upper"` or `"random"`.

## Value

An object of class `bendR_fill`.

## Details

For a missing correlation between traits A and C, every trait B whose
correlations with A and C are both known gives an interval; see "Trios"
in
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md).
The fill is the midpoint of the part that all intervals share, between
`lower` and `upper` of
[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md).

- With one such trait, the midpoint is \\r\_{AB} r\_{BC}\\, the value
  for which A and C are uncorrelated given B.

- Without any, the bounds are -1 and 1, and the fill is 0.

- When the known correlations contradict each other, the intervals don't
  overlap and there is a gap between them. The fill is then the middle
  of that gap, the value that violates the trios least, and bending
  resolves the rest.

Only known correlations are used, never other filled values, so the
result doesn't depend on the order of the traits.

## Other places in the interval

The middle is the neutral choice. With `at`, the fill is another place
in the same interval:

- `"lower"` and `"upper"` are its two ends, the most extreme values that
  every trio still accepts. Use them to see how much a result depends on
  the fill, for example with
  [`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md).

- `"random"` draws a value for each missing correlation, uniformly from
  its interval, so the fill differs from call to call; use
  [`set.seed()`](https://rdrr.io/r/base/Random.html) for a result you
  can repeat.

When the intervals don't overlap, the interval is the gap between them.

`fill_lower()`, `fill_middle()` and `fill_upper()` are other names for
`fill_trio(at = "lower")`, `fill_trio()` and `fill_trio(at = "upper")`,
which read well in a list:
`fill = list(fill_middle(), fill_lower(), fill_upper())`.

## See also

[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md)
for the bounds themselves.

Other fill methods:
[`fill_mean()`](https://tstev.github.io/bendR/reference/fill_mean.md),
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`fill_none()`](https://tstev.github.io/bendR/reference/fill_none.md),
[`fill_value()`](https://tstev.github.io/bendR/reference/fill_value.md),
[`fill_within_bounds()`](https://tstev.github.io/bendR/reference/fill_within_bounds.md)

## Examples

``` r
RG_gaps <- RG
RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA

filled <- fill_missing(RG_gaps, fill = fill_trio())
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with `fill_trio()`.
filled["MAS", "MY305"]
#> [1] 0.2052588

# The two ends of the interval
fill_missing(RG_gaps, fill = fill_trio(at = "lower"))["MAS", "MY305"]
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with `fill_trio(at = "lower")`.
#> [1] -0.05794364
fill_missing(RG_gaps, fill = fill_upper())["MAS", "MY305"]
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with `fill_trio(at = "upper")`.
#> [1] 0.4684613

bend(RG_gaps, method_jorjani(), fill = fill_trio())
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with `fill_trio()`.
#> <bend> 14x14 correlation matrix
#> ✔ Positive-definite after 1 iteration
#>   Method                      method_jorjani()
#>   Weights                     weights_none()
#>   Fill                        fill_trio(), 1 element filled
#>   Smallest eigenvalue         -0.507 → 0.000174
#>   Condition number            25,400
#>   Largest correlation change  0.970 → 0.773  [FSTC, CI]
#> 
#>           MAS    MET     KET   MY305   PY305   FY305    ASCS   ADSCC
#> MAS    1.0000 0.4204  0.1508  0.2005  0.0621 -0.0261  0.7682  0.6389
#> MET    0.4204 1.0000  0.3468  0.1823  0.1381  0.0349  0.1971  0.1896
#> KET    0.1508 0.3468  1.0000  0.0117  0.0263  0.0531  0.0927 -0.0552
#> MY305  0.2005 0.1823  0.0117  1.0000  0.8421  0.6358 -0.0370  0.0970
#> PY305  0.0621 0.1381  0.0263  0.8421  1.0000  0.8133 -0.0767  0.0572
#> FY305 -0.0261 0.0349  0.0531  0.6358  0.8133  1.0000 -0.1143 -0.0154
#> ASCS   0.7682 0.1971  0.0927 -0.0370 -0.0767 -0.1143  1.0000  0.8648
#> ADSCC  0.6389 0.1896 -0.0552  0.0970  0.0572 -0.0154  0.8648  1.0000
#> # 6 more traits: APROPER, AFATPER, CTFS, FSTC, NUMS, CI
#> # `as.matrix()` gives the whole matrix
#> # `summary()` shows all changes, `plot()` draws them
```
