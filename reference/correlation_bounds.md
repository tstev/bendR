# Bounds on missing correlations

The known correlations limit what a missing one can be, because a
correlation matrix must be positive semi-definite.
`correlation_bounds()` returns the interval that each missing
correlation must lie in according to its *trios*, the pairs of known
correlations it shares a trait with. A narrow interval means that the
known elements nearly determine the missing one, so how you fill it
hardly matters.
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md)
fills with the midpoint of the interval.

## Usage

``` r
correlation_bounds(mat)
```

## Arguments

- mat:

  A symmetric correlation matrix, with `NA` at the missing elements. For
  a (co)variance matrix, use `stats::cov2cor(mat)`.

## Value

A list with two matrices the size of `mat`, `lower` and `upper`, with
the bounds of each missing correlation. At the known elements both equal
`mat`.

## Trios

For traits A, B and C with known correlations \\r\_{AB}\\ and
\\r\_{BC}\\, the 3x3 correlation matrix of the three traits is only
positive semi-definite if

\$\$r\_{AB} r\_{BC} - \sqrt{(1 - r\_{AB}^2)(1 - r\_{BC}^2)} \le r\_{AC}
\le r\_{AB} r\_{BC} + \sqrt{(1 - r\_{AB}^2)(1 - r\_{BC}^2)}.\$\$

With \\r\_{AB} = r\_{BC} = 0.8\\, \\r\_{AC}\\ lies between 0.28 and 1.
If A and B are strongly correlated, and B and C too, then A and C must
be correlated as well. The midpoint, \\r\_{AB} r\_{BC}\\, is the value
for which A and C are uncorrelated given B. See Ahn and Abbamonte (2020)
for these bounds in meta-analysis, where missing correlations are
common.

Every trait B whose correlations with both A and C are known gives such
an interval. The bounds returned are those of their intersection, the
largest lower bound and the smallest upper bound. Only known
correlations are used, never the bounds of other missing ones. Without
any such trait, the bounds are -1 and 1.

A known estimate outside \[-1, 1\] counts as -1 or 1 here, so the bounds
always lie within \[-1, 1\].

The bounds are necessary but not sufficient. A value inside them makes
every trio positive semi-definite, not necessarily the whole matrix.

## Intervals that don't overlap

Correlations estimated in separate analyses can contradict each other,
so that the intervals of two trios don't overlap. For example, one trio
says the missing correlation is at least 0.8, and another that it is at
most 0.7. No value satisfies all trios then, and the matrix can't be
made positive-definite by filling alone. Bending resolves that.

For such an element, `lower` and `upper` are the two ends of the gap
between the intervals, so `lower` is greater than `upper`; in the
example, 0.8 and 0.7. Use `lower > upper` to find these elements.

## References

Ahn S, Abbamonte JM (2020). “A New Approach for Handling Missing
Correlation Values for Meta-Analytic Structural Equation Modeling:
Corboundary R Package.” *Campbell Systematic Reviews*, **16**(1), e1068.
[doi:10.1002/cl2.1068](https://doi.org/10.1002/cl2.1068) .

## See also

[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md) to
fill with the midpoint of the bounds, and
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md)
for other ways to fill.

Other matrix tools:
[`cor2cov()`](https://tstev.github.io/bendR/reference/cor2cov.md),
[`is_pd()`](https://tstev.github.io/bendR/reference/is_pd.md),
[`plot_matrix()`](https://tstev.github.io/bendR/reference/plot_matrix.md),
[`tidy_matrix()`](https://tstev.github.io/bendR/reference/tidy_matrix.md)

## Examples

``` r
# Two correlations of 0.8 with a third trait
mat <- matrix(c(1, 0.8, NA, 0.8, 1, 0.8, NA, 0.8, 1), nrow = 3)
bounds <- correlation_bounds(mat)
c(bounds$lower[1, 3], bounds$upper[1, 3])
#> [1] 0.28 1.00

# With more traits the bounds are tighter
RG_gaps <- RG
RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA
bounds <- correlation_bounds(RG_gaps)
c(bounds$lower["MAS", "MY305"], bounds$upper["MAS", "MY305"])
#> [1] -0.05794364  0.46846128
```
