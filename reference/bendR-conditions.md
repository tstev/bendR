# Messages, warnings and errors of bendR

bendR gives its messages and warnings a class of their own, so that your
code can silence one of them or respond to it. You don't need this page
to read the messages.

## Messages

- `bendR_message_type`: a correlation matrix was detected, because
  `type` wasn't given.

- `bendR_message_filled`: missing elements were filled.

- `bendR_message_fixed`: elements won't move, because their multiplier
  or standard error is 0.

- `bendR_message_nothing_to_mix`: `fill_mix = TRUE` of
  [`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
  has no effect.

- `bendR_message_digits`:
  [`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md)
  chose the number of digits.

## Warnings

- `bendR_warning_not_converged`:
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) stopped
  before the result had converged. It also has the class
  `bendR_warning_max_iter` when it ran out of iterations, or
  `bendR_warning_stalled` when a step no longer changed the matrix.

- `bendR_warning_out_of_range`: a correlation matrix has estimates
  outside \[-1, 1\].

- `bendR_warning_not_pd_as_written`: the matrix that
  [`write_matrix()`](https://tstev.github.io/bendR/reference/write_matrix.md)
  wrote isn't positive-definite after rounding.

[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
doesn't warn about each bend that hasn't converged. The column
`converged` of `bends` in its result has that.

## Errors

Errors don't have a documented class, and their text can change. An
error inside a bend, weight or fill method of your own is the `parent`
of the error that
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) gives.

## See also

Other extending bendR:
[`bendR-extending`](https://tstev.github.io/bendR/reference/bendR-extending.md),
[`new_bend_method()`](https://tstev.github.io/bendR/reference/new_bend_method.md),
[`new_fill_method()`](https://tstev.github.io/bendR/reference/new_fill_method.md),
[`new_weight_method()`](https://tstev.github.io/bendR/reference/new_weight_method.md),
[`reconstruct()`](https://tstev.github.io/bendR/reference/reconstruct.md)

## Examples

``` r
# Silence one message, and keep the others
fit <- suppressMessages(
  bend(RG, method_jorjani()),
  classes = "bendR_message_type"
)

# Respond to a bend that hasn't converged
fit <- withCallingHandlers(
  bend(
    V,
    method = method_jorjani(),
    weights = weights_hadamard(n = W),
    control = bend_control(max_iter = 5),
    type = "V"
  ),
  bendR_warning_not_converged = function(cnd) {
    message("Not converged, so this matrix is skipped.")
    invokeRestart("muffleWarning")
  }
)
#> Not converged, so this matrix is skipped.
fit$converged
#> [1] FALSE
```
