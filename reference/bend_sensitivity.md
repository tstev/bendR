# How much a bent matrix depends on the choices made

Bends a matrix several times, each time with another bend method, weight
method, fill method or setting, and reports how much the bent matrices
differ. Use it to see whether a choice matters before you rely on one
result, because a fill is an assumption, standard errors can have
outliers and a floor for the eigenvalues is a judgement.

## Usage

``` r
bend_sensitivity(
  mat,
  method,
  weights = weights_none(),
  fill = fill_none(),
  type = NULL,
  control = bend_control(),
  fill_mix = FALSE,
  max_bends = 250
)
```

## Arguments

- mat:

  A symmetric numeric matrix (covariance or correlation). It can have
  `NA` at missing off-diagonal elements if you choose a fill method with
  `fill`.

- method:

  A bend method, or a list of bend methods to compare. As in
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md), there is
  no default.

- weights:

  A weight method, or a list of weight methods to compare.

- fill:

  A fill method, or a list of fill methods to compare. It is only used
  when `mat` has missing elements.

- type:

  `"V"` for a (co)variance matrix or `"R"` for a correlation matrix,
  which keeps its unit diagonal. With `"R"`, estimates outside \[-1, 1\]
  are allowed and bent back into range with a warning; with `NULL` (the
  default), the type is detected.

- control:

  Iteration settings, created by
  [`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md),
  or a list of them to compare.

- fill_mix:

  If `TRUE`, each missing element can take its value from a different
  fill method of the list in `fill`. See "Missing elements".

- max_bends:

  The largest number of bends to run. It only limits the mixed fills of
  `fill_mix = TRUE`, which are sampled when there are too many
  combinations; if the lists alone ask for more bends,
  `bend_sensitivity()` stops.

## Value

An object of class `bend_sensitivity`: a list with

- `bends`: a data frame with one row per bend, with the labels of its
  `method`, `weights`, `fill` and `control`, whether it `converged` and
  its number of `iterations`. The first row is the reference.

- `results`: the result of
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) for each
  bend, in the order of `bends`, without the iteration trace.
  `as.matrix(sens$results[[3]])` is the third bent matrix.

- `range`: a list of matrices, as in "What is compared".

- `variances`: for a (co)variance matrix, a data frame with one row per
  trait, with the variance in the `reference` bend and its relative
  range over `all` bends and for each varied argument. `NULL` for a
  correlation matrix.

- `varied`: the arguments that were varied.

- `input`, `type`, `missing`: as in the result of
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md).

- `fills`: a data frame with one row per missing element: its `row` and
  `col`, the bounds `lower` and `upper` from
  [`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md),
  and `fill`, a matrix with the correlation each fill method gave it,
  one column per method. `NULL` without missing elements.

- `mix`: with `fill_mix = TRUE`, a list with `methods`, a matrix with
  one row per mixed fill and one column per missing element, naming the
  fill method used; `combinations`, how many there are; and `sampled`,
  whether only some were bent. `NULL` otherwise.

## Details

The arguments are those of
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) and mean the
same, except that `method`, `weights`, `fill` and `control` can each be
a list.

- A single object is held constant, as in
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md).

- A list is varied, with one bend per entry. Lists in several arguments
  are crossed, so two weight methods and three fill methods are six
  bends.

- The first entry of a list is its *reference*, what the others are
  compared with. Reorder the list to change it.

- The names of a list label the output. Without names, the calls that
  created the methods do, and a
  [`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md)
  object is labelled by the settings that differ from the default.

At least one argument must be a list with two or more entries. Otherwise
there is one bend and nothing to compare.

## What is compared

The bent matrices are compared as correlations, also for a (co)variance
matrix, because correlations are comparable between traits. `range`
holds, for every pair of traits, the largest minus the smallest bent
correlation:

- `all`: over all bends.

- One matrix for each varied argument, such as `weights`, over the bends
  that differ in that argument only, with the other arguments at their
  reference. It says which choice a correlation depends on.

A small range says that the choice doesn't matter for that correlation.
A large range doesn't say which choice is right. It says to report the
choice, or to find better information.

For a (co)variance matrix the bends also differ in the variances they
give each trait. `variances` holds, for every trait, the variance in the
reference bend and the range of its bent variance as a fraction of that
variance, over all bends and for each varied argument. A range of 0.02
means that the variance differs by 2% of its reference value between the
bends. Relative ranges can be compared between traits measured in
different units. Together with the correlations they describe the
covariances. Covariances themselves aren't reported, because they aren't
comparable between traits; the bent matrices are in `$results` for any
other comparison.

The ranges say which correlations depend on the choices, not which bend
to use.
[`summary()`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md)
compares the bends on how far they moved the matrix from the input.

## Missing elements

As in [`bend()`](https://tstev.github.io/bendR/reference/bend.md), a
matrix with `NA` needs a fill method, and how much the result depends on
the fill is worth knowing. Give `fill` a list of fill methods. With
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md) at
the two ends and in the middle of the interval that the known
correlations allow, the bends span what is possible; see the examples. A
fill method of your own works the same way.

With `fill_mix = FALSE` (the default), all missing elements are filled
by the same method within one bend, so three fill methods are three
bends. That moves all fills together. The largest effect on an estimate
can come from one fill being high while another is low, and three bends
don't show which fill an estimate depends on.

With `fill_mix = TRUE`, each missing element can take its value from a
different method of the list. With `k` methods and `m` missing elements
there are `k^m` such combinations:

- If there are at most as many as `max_bends` allows, all are bent.

- Otherwise a fixed set is bent, and random combinations up to
  `max_bends`. The fixed set is the reference (every missing element
  filled by the first method), and each missing element in turn filled
  by each other method while the rest keep the reference. In a random
  combination every missing element takes its value from a method drawn
  at random.

With sampled combinations the ranges are lower limits, and the result
depends on the random numbers; use
[`set.seed()`](https://rdrr.io/r/base/Random.html) for a result you can
repeat. A mixed fill can be one that no method would propose, because a
method that fills the missing elements jointly loses that consistency
when one of them comes from another method.

`mix` in the result has the method that filled each missing element in
each mixed fill.

## Running the bends in parallel

The bends are independent. If the mirai package is installed and you
have set up workers with
[`mirai::daemons()`](https://mirai.r-lib.org/reference/daemons.html),
the bends run on them; otherwise they run one after the other. The
result is the same either way. Parallel bends pay off with weighted
bending, which needs many iterations per bend.

The workers need bendR installed, in a library they can see. A method of
your own can't rely on objects in your global environment; see "Checks
and errors" in
[bendR-extending](https://tstev.github.io/bendR/reference/bendR-extending.md).

## See also

[`summary()`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md)
to compare the bends, and
[`plot()`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md)
to draw the ranges or one of the bends.

Other bending functions:
[`autoplot.bend()`](https://tstev.github.io/bendR/reference/autoplot.bend.md),
[`autoplot.bend_sensitivity()`](https://tstev.github.io/bendR/reference/autoplot.bend_sensitivity.md),
[`bend()`](https://tstev.github.io/bendR/reference/bend.md),
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md),
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md),
[`summary.bend()`](https://tstev.github.io/bendR/reference/summary.bend.md),
[`summary.bend_sensitivity()`](https://tstev.github.io/bendR/reference/summary.bend_sensitivity.md),
[`tidy.bend()`](https://tstev.github.io/bendR/reference/tidy.bend.md),
[`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md)

## Examples

``` r
# Does it matter whether the bending is weighted?
sens <- bend_sensitivity(
  V,
  method = method_jorjani(),
  weights = list(none = weights_none(), records = weights_hadamard(n = W))
)
sens
#> <bend_sensitivity> 5x5 (co)variance matrix
#> ✔ 2 of 2 bends converged
#>   Varied        weights (2)
#>   Median range  0.0488
#> 
#> Range of the correlations, largest first
#>             all weights
#>   [2, 4] 0.0983  0.0983
#>   [1, 2] 0.0749  0.0749
#>   [4, 5] 0.0735  0.0735
#>   [3, 4] 0.0576  0.0576
#>   [1, 3] 0.0523  0.0523
#> # 5 more in `$range`
#> 
#> Range of the variances, relative to the reference, largest first
#>        all weights
#>   [4] 5.8%    5.8%
#>   [2] 5.5%    5.5%
#>   [1] 2.9%    2.9%
#>   [5] 2.9%    2.9%
#>   [3] 1.6%    1.6%
#> # `summary()` compares the bends, `plot()` draws the ranges
sens$range$all
#>             [,1]       [,2]       [,3]        [,4]       [,5]
#> [1,] 0.000000000 0.07491267 0.05233424 0.009757014 0.03182503
#> [2,] 0.074912669 0.00000000 0.03131789 0.098303664 0.03172727
#> [3,] 0.052334239 0.03131789 0.00000000 0.057636198 0.04535398
#> [4,] 0.009757014 0.09830366 0.05763620 0.000000000 0.07346857
#> [5,] 0.031825027 0.03172727 0.04535398 0.073468574 0.00000000

# A missing genetic correlation: how much does the result depend on where
# in its interval it is filled?
RG_gaps <- RG
RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA

bend_sensitivity(
  RG_gaps,
  method = method_jorjani(),
  fill = list(
    middle = fill_trio(),
    lower = fill_trio(at = "lower"),
    upper = fill_trio(at = "upper")
  )
)
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with each of 3 fill methods.
#> <bend_sensitivity> 14x14 correlation matrix
#> ✔ 3 of 3 bends converged
#>   Varied        fill (3)
#>   Median range  0.00706
#> 
#> Range of the filled correlations
#>                  all  fill
#>   [MAS, MY305] 0.372 0.372
#> 
#> Range of the known correlations, largest first
#>                     all   fill
#>   [MY305, CI]    0.0781 0.0781
#>   [MAS, PY305]   0.0470 0.0470
#>   [MAS, AFATPER] 0.0457 0.0457
#>   [MY305, ASCS]  0.0427 0.0427
#>   [MY305, ADSCC] 0.0420 0.0420
#> # 85 more in `$range`
#> # `summary()` compares the bends, `plot()` draws the ranges

# Different fill methods, with two floors for the eigenvalues
bend_sensitivity(
  RG_gaps,
  method = list(method_jorjani(eps = 1e-4), method_jorjani(eps = 1e-2)),
  fill = list(trio = fill_trio(), mean = fill_mean())
)
#> Detected a correlation matrix (`type = "R"`).
#> ℹ Pass `type` to skip the detection and this message.
#> Filled 1 missing element with each of 2 fill methods.
#> <bend_sensitivity> 14x14 correlation matrix
#> ✔ 4 of 4 bends converged
#>   Varied        method (2), fill (2)
#>   Median range  0.00215
#> 
#> Range of the filled correlations
#>                   all   method   fill
#>   [MAS, MY305] 0.0139 0.000822 0.0131
#> 
#> Range of the known correlations, largest first
#>                      all  method     fill
#>   [MY305, PY305] 0.01180 0.01126 8.85e-04
#>   [FSTC, NUMS]   0.00995 0.00972 2.24e-04
#>   [MY305, CI]    0.00966 0.00669 3.06e-03
#>   [FSTC, CI]     0.00869 0.00861 8.13e-05
#>   [MY305, FY305] 0.00837 0.00786 4.49e-04
#> # 85 more in `$range`
#> # `summary()` compares the bends, `plot()` draws the ranges
```
