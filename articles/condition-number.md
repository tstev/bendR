# Condition numbers

A bent matrix is positive-definite, but that does not make it safe to
use. A matrix with a tiny positive eigenvalue is positive-definite and
still nearly singular, and inverting it, for example to set up the mixed
model equations, amplifies rounding errors. The *condition number*
measures this risk. This article explains what it is, what it costs, why
it is worth keeping well below what the arithmetic alone would allow,
and how to control it with
[`bend()`](https://tstev.github.io/bendR/reference/bend.md).
[`vignette("bendR")`](https://tstev.github.io/bendR/articles/bendR.md)
shows the basic use.

``` r

library(bendR)
```

## What the condition number is

The condition number $`\kappa`$ of a positive-definite matrix is its
largest eigenvalue divided by its smallest. A matrix of 1 on the
diagonal and 0 elsewhere has $`\kappa = 1`$, the best possible. The
closer the smallest eigenvalue is to 0, the larger $`\kappa`$ becomes.

[`summary()`](https://rdrr.io/r/base/summary.html) of a
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) result
reports $`\kappa`$ before and after bending. It is `NA` before, because
it is only defined for a positive-definite matrix. This article uses
`V`, the small covariance matrix that Jorjani et al. (2003) use to
illustrate bending:

``` r

fit <- bend(V, method_jorjani(), type = "V")
summary(fit)$condition
#>  before   after 
#>      NA 3994760
```

The unweighted result is positive-definite, but its smallest eigenvalue
is 1e-04, so $`\kappa`$ is about 4,000,000.

For a matrix that is not a
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) result, the
same number is:

``` r

condition_number <- function(x) {
  ev <- eigen(x, symmetric = TRUE, only.values = TRUE)$values
  max(ev) / min(ev)
}
```

## What it costs

Solving a system of linear equations $`Ax = b`$ on a computer involves
rounding errors. The relative error of the computed solution $`\hat{x}`$
is bounded by roughly $`\kappa`$ times the unit roundoff $`u`$(Higham
2002):

``` math
\| \hat{x} - x \| / \| x \| \lesssim \kappa \, u.
```

In double precision $`u`$ is about $`10^{-16}`$, so up to about
$`\log_{10}(\kappa)`$ of the roughly 16 significant digits can be lost.

To see this, build matrices with a chosen $`\kappa`$, pick a known
solution $`x`$, compute $`b = Ax`$, solve for $`x`$ again and measure
the error:

``` r

set.seed(1)
n <- 50
Q <- qr.Q(qr(matrix(rnorm(n * n), n)))

error_for <- function(kappa) {
  eigenvalues <- exp(seq(log(kappa), 0, length.out = n))
  A <- Q %*% diag(eigenvalues) %*% t(Q)
  A <- (A + t(A)) / 2
  errors <- replicate(200, {
    x <- rnorm(n)
    x_hat <- solve(A, A %*% x)
    sqrt(sum((x_hat - x)^2)) / sqrt(sum(x^2))
  })
  c(
    kappa = kappa,
    bound = kappa * .Machine$double.eps,
    observed = median(errors)
  )
}

signif(t(sapply(c(1e2, 1e6, 1e10), error_for)), 2)
#>      kappa   bound observed
#> [1,] 1e+02 2.2e-14  2.5e-15
#> [2,] 1e+06 2.2e-10  9.1e-12
#> [3,] 1e+10 2.2e-06  5.9e-08
```

The observed error stays below the bound and grows in proportion to
$`\kappa`$. With $`\kappa = 10^6`$ about 11 digits are correct, and with
$`\kappa = 10^{10}`$ only about 7. Even $`\kappa = 10^3`$, the limit in
the examples of this article, can lose up to about 3 of the 16 digits.
That alone would allow much larger values than 1000, but there are
reasons to aim lower.

## Why aim lower

### Condition numbers multiply

In the mixed model equations, a covariance matrix is combined with a
relationship matrix $`A`$ through the Kronecker product
$`G_0^{-1} \otimes A^{-1}`$ of their inverses. The condition number of a
Kronecker product is the product of the condition numbers:

``` math
\kappa(G_0 \otimes A) = \kappa(G_0) \, \kappa(A).
```

Pedigree and especially genomic relationship matrices are often badly
conditioned themselves, so the covariance matrix should use little of
the budget. A small example with a well-conditioned $`G_0`$:

``` r

G0 <- as.matrix(bend(
  V,
  method = method_jorjani(eps = 0.8),
  weights = weights_hadamard(n = W),
  control = bend_control(max_condition = 1000),
  type = "V"
))
A <- matrix(c(1, 0.5, 0.5, 0.5, 1, 0.25, 0.5, 0.25, 1), nrow = 3)

c(
  G0 = condition_number(G0),
  A = condition_number(A),
  product = condition_number(G0) * condition_number(A),
  kronecker = condition_number(kronecker(G0, A))
)
#>          G0           A     product   kronecker 
#>  989.182158    4.529211 4480.214702 4480.214702
```

### Iterative solvers need more iterations

Large evaluations solve the equations with iterative methods such as
preconditioned conjugate gradients. The number of iterations they need
grows with $`\kappa`$; for conjugate gradients roughly with
$`\sqrt{\kappa}`$(Saad 2003). A lower limit therefore saves iterations
as well as digits.

### Sampling error spreads the eigenvalues

Estimated covariance matrices have eigenvalues that are spread more
widely than those of the true matrix. The largest are biased upwards and
the smallest downwards (Meyer 2011). For genetic covariance matrices
estimated from limited data this makes non-positive-definite estimates
common, especially with many traits (Hill and Thompson 1978; Meyer and
Kirkpatrick 2010).

A simulation shows the effect. The true covariance matrix is the
identity for 8 traits, so every eigenvalue is 1 and $`\kappa = 1`$.
Estimate it from 15 observations, 2000 times:

``` r

set.seed(2)
eigenvalues <- replicate(
  2000,
  eigen(
    cov(matrix(rnorm(15 * 8), nrow = 15)),
    symmetric = TRUE,
    only.values = TRUE
  )$values
)

c(
  mean_largest = mean(eigenvalues[1, ]),
  mean_smallest = mean(eigenvalues[8, ]),
  median_kappa = median(eigenvalues[1, ] / eigenvalues[8, ])
)
#>  mean_largest mean_smallest  median_kappa 
#>     2.4927964     0.1211446    21.5847438
```

A near-zero eigenvalue, a combination of traits with almost no genetic
variance, therefore often reflects sampling error and not a true absence
of genetic variance. Bounding the condition number limits this spread.
It is a cruder relative of the penalised estimation of Meyer and
Kirkpatrick (2010), who shrink the eigenvalues towards their mean during
estimation (their “bending”), whereas the methods in this package only
raise the smallest eigenvalues.

## Choose the limit with bendR

There is no limit that suits every analysis; the examples here use 1000.
A limit also depends on the units of the traits. The condition number of
a covariance matrix changes when a trait is measured in other units, and
that of the correlation matrix does not.
[`vignette("covariance-or-correlation")`](https://tstev.github.io/bendR/articles/covariance-or-correlation.md)
shows this. Ask for a limit with `bend_control(max_condition = )`.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) then keeps
bending until the matrix is both positive-definite and has a condition
number of at most `max_condition`.

Whether it can reach the limit depends on the bend method, because the
method decides how well-conditioned the target of each step is, and
weighted bending stops before it reaches the target. Set the floor of
the method for a target with about half of `max_condition` (“Choosing
max_condition” in
[`?bend_control`](https://tstev.github.io/bendR/reference/bend_control.md)):

[`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
floors the eigenvalues at `eps`, in the units of the matrix, so its
target has a condition number of about the largest eigenvalue divided by
`eps`. For a (co)variance matrix, choose `eps` around twice the largest
eigenvalue divided by `max_condition`. For a correlation matrix, choose
half that, because the method floors the eigenvalues of a correlation
matrix at `2 * eps`.

[`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
floors the eigenvalues at `eps` times the largest eigenvalue of the
input, so its target has a condition number of about `1 / eps`, whatever
the units of the traits. Choose `eps` around `2 / max_condition`. You
don’t need to compute an eigenvalue.

[`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md)
has no floor to set. It only changes negative eigenvalues, so it can’t
lower the condition number of a matrix that is already
positive-definite. Use a method with a floor, or a larger
`max_condition`.

The largest eigenvalue of `V` is about 400, so a limit of 1000 needs
`eps` of about 0.8:

``` r

fit_default <- bend(
  V,
  method_jorjani(),
  weights = weights_hadamard(n = W),
  type = "V"
)
fit_limit <- bend(
  V,
  method = method_jorjani(eps = 0.8),
  weights = weights_hadamard(n = W),
  control = bend_control(max_condition = 1000),
  type = "V"
)

rbind(
  default = summary(fit_default)$condition,
  max_condition = summary(fit_limit)$condition
)
#>               before        after
#> default           NA 3.202590e+08
#> max_condition     NA 9.891822e+02
```

The default `eps` of `1e-4` is tiny next to the largest eigenvalue, and
a weighted bend stops as soon as the matrix is positive-definite, so its
condition number is 320,000,000. With the limit it is 989, at the price
of a slightly larger change to the matrix. The relative change from `V`
goes from 8.5% to 8.8%.

## Correlations close to 1 or -1

A correlation close to 1 or -1 also makes a matrix nearly singular. For
two traits with correlation $`r`$, the eigenvalues are $`1 + r`$ and
$`1 - r`$, so $`\kappa = (1 + r) / (1 - r)`$:

``` r

r <- c(0.9, 0.99, 0.999)
setNames((1 + r) / (1 - r), r)
#>   0.9  0.99 0.999 
#>    19   199  1999
```

Such correlations are not necessarily implausible, since genetic
correlations can be 1 or -1 for very similar traits, but mixed model
software struggles to solve a system that verges on singularity.
`bend_control(max_correlation = )` caps every off-diagonal correlation
at that absolute value, keeping its sign, and keeps the variances. It is
a separate tool from `max_condition`. Capping limits the correlations,
but on its own it does not make the matrix well-conditioned. In `V`,
whose largest correlation is 0.95, a cap of 0.8 gives:

``` r

fit_cap <- bend(
  V,
  method = method_jorjani(),
  control = bend_control(max_correlation = 0.8),
  type = "V"
)
summary(fit_cap)$condition
#>  before   after 
#>      NA 3744675
```

The condition number of the unweighted result stays at about 3,700,000.
Use both limits when you need both:

``` r

fit_both <- bend(
  V,
  method = method_jorjani(eps = 0.8),
  control = bend_control(max_condition = 1000, max_correlation = 0.8),
  type = "V"
)
summary(fit_both)$condition
#>   before    after 
#>       NA 468.0843
max(abs(stats::cov2cor(as.matrix(fit_both))[upper.tri(V)]))
#> [1] 0.7969652
```

## Summary

- A positive-definite matrix can still be nearly singular. The condition
  number, the largest eigenvalue divided by the smallest, measures how
  close.
- Inverting a matrix loses up to about $`\log_{10}(\kappa)`$ of the
  roughly 16 significant digits of double precision.
- Aim well below what the digits alone allow, because condition numbers
  multiply with those of the relationship matrix, iterative solvers slow
  down, and sampling error spreads the eigenvalues.
- Set the limit with `bend_control(max_condition = )` and choose `eps`
  of
  [`method_jorjani()`](https://tstev.github.io/bendR/reference/method_jorjani.md)
  around $`2 \lambda_{\max} / \text{max\_condition}`$, or `eps` of
  [`method_scaled_clip()`](https://tstev.github.io/bendR/reference/method_scaled_clip.md)
  around $`2 / \text{max\_condition}`$.
- Cap implausible correlations with `bend_control(max_correlation = )`.
  It is separate from the condition number.

## References

Higham, Nicholas J. 2002. *Accuracy and Stability of Numerical
Algorithms*. Second. Society for Industrial and Applied Mathematics.
<https://doi.org/10.1137/1.9780898718027>.

Hill, W. G., and R. Thompson. 1978. “Probabilities of Non-Positive
Definite Between-Group or Genetic Covariance Matrices.” *Biometrics* 34
(3): 429–39. <https://doi.org/10.2307/2530605>.

Jorjani, H., L. Klei, and U. Emanuelson. 2003. “A Simple Method for
Weighted Bending of Genetic (Co)variance Matrices.” *Journal of Dairy
Science* 86 (2): 677–79.
<https://doi.org/10.3168/jds.S0022-0302(03)73646-7>.

Meyer, Karin. 2011. “Performance of Penalized Maximum Likelihood in
Estimation of Genetic Covariances Matrices.” *Genetics Selection
Evolution* 43: 39. <https://doi.org/10.1186/1297-9686-43-39>.

Meyer, Karin, and Mark Kirkpatrick. 2010. “Better Estimates of Genetic
Covariance Matrices by "Bending" Using Penalized Maximum Likelihood.”
*Genetics* 185 (3): 1097–110.
<https://doi.org/10.1534/genetics.109.113381>.

Saad, Yousef. 2003. *Iterative Methods for Sparse Linear Systems*.
Second. Society for Industrial and Applied Mathematics.
<https://doi.org/10.1137/1.9780898718003>.
