# Check how much your choices matter

Bending involves choices, such as whether to weight, how to fill and
which floor to use. This article shows how to check how much the bent
matrix depends on those choices with
[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md),
and how to compare the bends with
[`summary()`](https://rdrr.io/r/base/summary.html) to choose one.
[`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md)
works through the same matrix and shows the basic use.

``` r

library(bendR)

# a missing element, for the first example
RG_gaps <- RG
RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA

has_ggplot2 <- rlang::is_installed("ggplot2")
```

[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
takes the arguments of
[`bend()`](https://tstev.github.io/bendR/reference/bend.md), bends once
for every entry of the lists you give it, and shows how much the bent
correlations differ. Start with the fill, at the two ends and in the
middle of the interval that the known correlations allow:

``` r

sens <- bend_sensitivity(
  RG_gaps,
  method = method_jorjani(),
  fill = list(
    middle = fill_trio(),
    lower = fill_trio(at = "lower"),
    upper = fill_trio(at = "upper")
  ),
  type = "R"
)
#> Filled 1 missing element with each of 3 fill methods.
sens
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
```

The range of a correlation is its largest minus its smallest bent value
over the three bends. The filled correlation itself has a large range,
as expected. Most known correlations don’t depend on the fill, as the
median range shows, but a few that share a trait with the missing
element do.

A small range says that the choice doesn’t matter for that correlation.
A large range doesn’t say which choice is right. It says to report the
choice, or to find better information.

The same works for the weight method, the bend method and the settings
of
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md),
and for several of them at once. The first entry of each list is the
reference, here weighting with the standard errors and
[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md):

``` r

sens_w <- bend_sensitivity(
  RG,
  method = list(
    jorjani = method_jorjani(eps = 0.005),
    scaled_clip = method_scaled_clip(eps = 2e-3)
  ),
  weights = list(
    se = weights_hadamard(se = RG_SE),
    none = weights_none()
  ),
  type = "R",
  control = bend_control(max_condition = 1000)
)
#> 2 elements won't move with weights "se", because their multiplier is 0.
#> ℹ The other elements take all the change.
#> ℹ If the 0 comes from rounding, use a small value instead, e.g. `pmax(se,
#>   0.005)` for standard errors rounded to two decimals.
sens_w
#> <bend_sensitivity> 14x14 correlation matrix
#> ✔ 4 of 4 bends converged
#>   Varied        method (2), weights (2)
#>   Median range  0.0553
#> 
#> Range of the correlations, largest first
#>                  all method weights
#>   [CTFS, CI]   0.398  0.348   0.398
#>   [MY305, CI]  0.359  0.329   0.359
#>   [PY305, CI]  0.341  0.288   0.341
#>   [CTFS, FSTC] 0.308  0.295   0.308
#>   [KET, CI]    0.291  0.276   0.291
#> # 86 more in `$range`
#> # `summary()` compares the bends, `plot()` draws the ranges
```

The columns say which choice a correlation depends on. `weights` is the
range over the two weight methods with the reference bend method, and
`method` the range over the two bend methods with the reference weights.
For `RG`, both matter, most for the imprecise correlations of `CI`,
which absorb most of the change. With several missing elements,
`fill_mix = TRUE` also tries fills that differ between them, and the
bends can run in parallel; see
[`?bend_sensitivity`](https://tstev.github.io/bendR/reference/bend_sensitivity.md).

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
correlations that depend most on the choices, from their lowest to their
highest value over all bends:

``` r

plot(sens_w)
```

![Range chart of the 15 correlations of RG that depend most on the
choices, over 4 bends, with markers for the input and the reference
bend. The correlation of CTFS with CI has the widest range, from 0.11 to
0.51, and is 0.66 in the input. Nine of the 15 correlations are those of
CI.](choices_files/figure-html/plot-sensitivity-1.png)

## Compare the bends

The ranges show how much the choices matter, not what each bend did to
the matrix. [`summary()`](https://rdrr.io/r/base/summary.html) compares
the bends on that:

``` r

comparison <- summary(sens_w, se = RG_SE)
comparison
#> <summary.bend_sensitivity> 14x14 correlation matrix
#> ✔ 4 of 4 bends converged
#>   Control  bend_control(max_condition = 1000)
#> 
#> Changes from the input, * is the best of a column
#>     method      weights change  largest  rms SE  > 2 SE  max SE  condition 
#>   1 jorjani     se       33.5%    0.546    1.46      17    4.27        998 
#>   2 scaled_clip se       16.1%    0.427   0.833*      3*   3.46*       998 
#>   3 jorjani     none     11.7%*   0.201*   2.54       8    20.1        507*
#>   4 scaled_clip none     11.7%*   0.201*   2.53       8    20.1        536 
#> # `plot(bend = )` draws one of the bends
```

The `*` marks the best value of each column. Here no bend is best in all
of them, so it depends on which criteria matter for your analysis.

### Distance from the input

Nilforooshan (2020) compares bending methods on how far they move the
matrix, and calls absolute distances, such as the root mean square of
the changes, the most important statistics to judge them by. `change`
and `largest` are distances of this kind. For weighted bending the paper
uses distances that are weighted by the precision of the elements, as
`rms SE` is.

In the examples of that paper, weighted bending had smaller weighted
distances than unweighted bending, at the cost of larger unweighted
ones. `RG` shows the same. The weighted bends, 1 and 2, have the larger
`change` and the smaller `rms SE`. The paper recommends weighted bending
when the precision of the elements is known. It also notes that the
preferable method might differ between matrices, depending on the type
of matrix, its size and its negative eigenvalues.

All these distances are from the input, which has errors of its own.
They don’t say which bend is closest to the true matrix.

### Condition number

A bend can be close to the input and still be nearly singular. How low
the condition number should be depends on what you use the matrix for;
see
[`vignette("condition-number")`](https://tstev.github.io/bendR/articles/condition-number.md).
Here `max_condition` gave all bends the same limit, so that their
distances are comparable.

### Your own criteria

`bends` in the summary is a data frame, so you can set your own limits.
As an example, these are the bends with a condition number of at most
1000 and at most 10 correlations that changed by more than 2 standard
errors, in order of `rms SE`:

``` r

chosen <- subset(
  comparison$bends,
  converged & condition <= 1000 & se_over_2 <= 10
)
chosen <- chosen[order(chosen$se_rmsd), ]
chosen[c("bend", "method", "weights", "se_rmsd", "se_over_2", "condition")]
#>   bend      method weights   se_rmsd se_over_2 condition
#> 2    2 scaled_clip      se 0.8332457         3  998.0888
#> 4    4 scaled_clip    none 2.5342963         8  535.5869
#> 3    3     jorjani    none 2.5380692         8  506.9359
```

You may also want some correlations to change as little as possible,
because you trust them more than their standard errors say or because
they matter most for your analysis.
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) has the
change of every correlation in every bend. This is the largest change of
the correlations between milk, protein and fat yield:

``` r

yields <- c("MY305", "PY305", "FY305")
trusted <- subset(tidy(sens_w), row %in% yields & col %in% yields)
aggregate(abs(change) ~ bend, data = trusted, FUN = max)
#>   bend abs(change)
#> 1    1  0.02130676
#> 2    2  0.01987360
#> 3    3  0.07696622
#> 4    4  0.07669298
```

### Look at one bend

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) with the number
of a bend draws that bend, with the same `type` as for a
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) result. This
is the last one, scaled clip without weights:

``` r

plot(sens_w, bend = 4, type = "difference")
```

![Heat map of the change from bending RG with method_scaled_clip()
without weights. The largest changes are in the row of CI, from about
-0.2 to 0.2, and most others are close to
0.](choices_files/figure-html/plot-one-bend-1.png)

`sens_w$results[[4]]` is the
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) result
itself, for [`summary()`](https://rdrr.io/r/base/summary.html) or
[`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md).

## References

Nilforooshan, Mohammad Ali. 2020. “Mbend: An R Package for Bending
Non-Positive-Definite Symmetric Matrices to Positive-Definite.” *BMC
Genetics* 21: 97. <https://doi.org/10.1186/s12863-020-00881-z>.
