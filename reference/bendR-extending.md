# Writing bend, weight and fill methods

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) splits
bending into parts, so that a new method doesn't have to re-implement
the shared work:

- A **bend method**, created with
  [`new_bend_method()`](https://tstev.github.io/bendR/reference/new_bend_method.md),
  proposes a *target* from the current matrix.

- A **weight method**, created with
  [`new_weight_method()`](https://tstev.github.io/bendR/reference/new_weight_method.md),
  decides how far each element moves towards the target.

- A **fill method**, created with
  [`new_fill_method()`](https://tstev.github.io/bendR/reference/new_fill_method.md),
  proposes a value for each missing element of the input, once, before
  bending.

- The **driver**,
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md), checks
  the input, runs the iterations, checks the results of your functions,
  rescales a correlation matrix to a unit diagonal after each update,
  caps correlations with `bend_control(max_correlation = )`, decides
  when to stop and builds the result.

Any bend method works with any weight method and any fill method, unless
it declares `weights = "none"` (see "Methods that do their own
weighting"). This page is the full contract for the functions you give
[`new_bend_method()`](https://tstev.github.io/bendR/reference/new_bend_method.md),
[`new_weight_method()`](https://tstev.github.io/bendR/reference/new_weight_method.md)
and
[`new_fill_method()`](https://tstev.github.io/bendR/reference/new_fill_method.md).
[`vignette("extending-bendR")`](https://tstev.github.io/bendR/articles/extending-bendR.md)
writes methods step by step.

New features of this interface come as optional arguments of the
constructors and optional elements of the results, so methods written
for this version keep working.

## One iteration

In outline, [`bend()`](https://tstev.github.io/bendR/reference/bend.md)
does this:

    if (input has missing elements) {
      input <- fill(mat = input, missing = missing)               # fill method
    }
    state   <- init(mat = input, type = type, missing = missing)  # bend method
    weights <- init(mat = input, type = type, missing = missing)  # weight method
    current <- input
    done    <- TRUE
    while (current isn't positive-definite, or max_condition isn't met, or
           not done, and fewer than max_iter iterations ran) {
      out     <- step(mat = current, type = type, state = state)
      state   <- out$state                      # passed to the next step()
      done    <- out$done                       # TRUE if step() doesn't say
      current <- update(mat = current, target = out$target, state = weights)
      # bend() rescales "R" to a unit diagonal, symmetrises, and caps
      # correlations with max_correlation
    }

The default [`update()`](https://rdrr.io/r/stats/update.html) is \\M -
(M - T) \odot w\\, where \\M\\ is the current matrix, \\T\\ the target
and \\w\\ the multipliers returned by the weight method's `init()`. A
multiplier of 0 keeps an element, and 1 moves it fully to the target.

## The functions

|  |  |  |  |
|----|----|----|----|
| Function | Called | Arguments it can have | Returns |
| [`step()`](https://rdrr.io/r/stats/step.html) | every iteration | `mat` (required), `type`, `state` | the target, or `list(target = , state = )` if it has `state`, optionally with `done` |
| `init()` of a bend method | once, before the first iteration | `mat`, `type`, `missing` | the state of the first [`step()`](https://rdrr.io/r/stats/step.html) |
| `init()` of a weight method | once, before the first iteration | `mat`, `type`, `missing` | the state of the weight method, which is the multipliers with the default update |
| [`update()`](https://rdrr.io/r/stats/update.html) | every iteration | `mat` and `target` (required), `state` | the next weighted matrix |
| `fill()` | once, before `init()`, if the input has missing elements | `mat` (required), `missing` | the filled matrix |

The arguments are:

- `mat`: the input matrix for `init()`, and the current matrix for
  [`step()`](https://rdrr.io/r/stats/step.html) and
  [`update()`](https://rdrr.io/r/stats/update.html). When the input had
  missing elements, `init()` gets the matrix with those elements filled.

- `missing`: a logical matrix the size of `mat`, `TRUE` at the elements
  that were missing in the input and have been filled by the fill method
  (see
  [`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md)),
  and `FALSE` everywhere without missing elements. A weight method can
  use it to let filled elements move more freely, as
  [`weights_hadamard()`](https://tstev.github.io/bendR/reference/weights_hadamard.md)
  does.

- `type`: `"V"` for a (co)variance matrix or `"R"` for a correlation
  matrix.

- `state`: for [`step()`](https://rdrr.io/r/stats/step.html), the state
  returned by the previous
  [`step()`](https://rdrr.io/r/stats/step.html), or the result of the
  bend method's `init()` for the first call (`NULL` without `init()`);
  for [`update()`](https://rdrr.io/r/stats/update.html), the result of
  the weight method's `init()`, the same in every iteration.

- `target`: the target proposed by
  [`step()`](https://rdrr.io/r/stats/step.html).

The result of [`step()`](https://rdrr.io/r/stats/step.html) can have
`done`, `TRUE` or `FALSE`, besides `target` and `state`; see "Stopping".

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) passes each
function only the arguments it has, so list only the ones you need; a
function with `...` receives them all. A function must not require other
arguments.

Every matrix a function returns must be numeric, with the dimensions of
`mat` and only finite values.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) symmetrises
the result of each iteration. Multipliers are a single number or a
matrix the size of `mat`, between 0 and 1; a multiplier above 1 moves an
element past the target, so bending could diverge. When the multipliers
and `mat` both have row and column names,
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) matches them
by name, otherwise by position.

## The `fill()` function

- `fill()` gets `mat` on the correlation scale, with a unit diagonal and
  `NA` at the missing elements.
  [`bend()`](https://tstev.github.io/bendR/reference/bend.md) divides a
  (co)variance matrix by the standard deviations of its traits first,
  and scales the filled correlations back, so one fill method works for
  both matrix types. Row and column names are kept.

- `fill()` can also have `missing`, a logical matrix that is `TRUE` at
  the missing elements, the same as `is.na(mat)`.

- `fill()` returns `mat` with every `NA` replaced by a correlation in
  \[-1, 1\], symmetrically, and all known elements unchanged. Changing
  estimates is the job of bending, so the filled matrix doesn't have to
  be positive-definite.

- `fill()` has no state and runs once. Anything else it needs is an
  argument of the function that creates the method.

[`correlation_bounds()`](https://tstev.github.io/bendR/reference/correlation_bounds.md)
gives the interval that the known correlations allow for each missing
one, as
[`fill_trio()`](https://tstev.github.io/bendR/reference/fill_trio.md)
uses.
[`fill_missing()`](https://tstev.github.io/bendR/reference/fill_missing.md)
runs a fill method without bending.

## State

`mat` is all most bend methods need. The state is for a method that
needs more than the current matrix. That can be a value computed once
from the input, which [`step()`](https://rdrr.io/r/stats/step.html) no
longer sees after the first iteration, or a value that changes from one
iteration to the next, such as the correction term of an alternating
projection method. The next
[`step()`](https://rdrr.io/r/stats/step.html) gets exactly the state
that this one returns, so a value that every call needs must be returned
by every call.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) checks the
shape of the result of [`step()`](https://rdrr.io/r/stats/step.html) at
every call, so a [`step()`](https://rdrr.io/r/stats/step.html) with
`state` can't lose its state by returning only the target.

A weight method's state can't change, because
[`update()`](https://rdrr.io/r/stats/update.html) gets the result of
`init()` in every iteration.

The state of the built-in
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
changes in every iteration. It is Dykstra's correction of Higham's
alternating projections.

## Stopping

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) stops as
soon as the matrix is positive-definite and meets
`bend_control(max_condition = )`. That suits a method whose result is
the first such matrix, but not an iterative algorithm whose result is
the matrix it converges to. Such a method returns `done = FALSE` from
[`step()`](https://rdrr.io/r/stats/step.html) until it has converged, by
a criterion of its own, such as that the matrix no longer changes, and
`done = TRUE` from then on. A
[`step()`](https://rdrr.io/r/stats/step.html) that doesn't return `done`
is done in every iteration.

`done` can only make
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) go on. The
result must still be positive-definite and meet `max_condition`, and
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) still stops
after `bend_control(max_iter = )` iterations, or when a step no longer
changes the matrix. If it stops before the method is done, it warns, and
`converged` in its result is `FALSE`. Before the first iteration no step
has run, so a positive-definite input is returned as it is.

## Correlation matrices

A correlation matrix keeps its unit diagonal. After each update,
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) rescales it
to \\D^{-1/2} M D^{-1/2}\\, where \\D\\ is the diagonal of the updated
matrix \\M\\, as step 4 of Jorjani et al. (2003) does. Rescaling keeps a
positive-definite matrix positive-definite. A matrix whose diagonal is
already 1, for example after a target with a unit diagonal as
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
proposes, is left as it is. So a bend method for correlation matrices
only needs targets with a positive diagonal, and the same method works
for both types.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) stops with
an error if the diagonal isn't positive after the update.

For a correlation matrix,
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) sets the
diagonal of a matrix of multipliers to 0, because the unit diagonal is
known exactly.

## Checks and errors

The functions are checked when the method is created, and their results
each time [`bend()`](https://tstev.github.io/bendR/reference/bend.md)
calls them. An error inside one of them is reported by
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) with the
`call` of the method, such as `method_floor()`, so that the user sees
which method failed. The `call` argument of the constructors sets that
call, and it is stored in the result of
[`bend()`](https://tstev.github.io/bendR/reference/bend.md). It defaults
to the call of the function that created the method, which is almost
always what you want.

R evaluates an argument only when it is first used, which for an
argument used in [`step()`](https://rdrr.io/r/stats/step.html) is during
[`bend()`](https://tstev.github.io/bendR/reference/bend.md). Force the
arguments of your method's constructor with
[`force()`](https://rdrr.io/r/base/force.html), or by checking them, so
that methods created in a loop each keep their own value.

[`bend_sensitivity()`](https://tstev.github.io/bendR/reference/bend_sensitivity.md)
can run the bends on mirai workers. bendR is attached there, so your
method can call its functions, such as
[`reconstruct()`](https://tstev.github.io/bendR/reference/reconstruct.md),
by name. It can't rely on objects in your global environment, so pass
everything it needs as arguments of its constructor.

## Methods that do their own weighting

[`step()`](https://rdrr.io/r/stats/step.html) doesn't receive the
weights. A method that weights the change itself takes its weight data
as arguments of its constructor, returns the next matrix as its target,
and is used with the default `weights = weights_none()`, which moves the
matrix fully to the target. Combined with another weight method, the
change would be weighted twice.

Declare such a method with `weights = "none"` in
[`new_bend_method()`](https://tstev.github.io/bendR/reference/new_bend_method.md).
Then [`bend()`](https://tstev.github.io/bendR/reference/bend.md) stops
with an error unless the weights move every element fully to the target,
which takes the default update with every off-diagonal multiplier 1, as
with
[`weights_none()`](https://tstev.github.io/bendR/reference/weights_none.md).
Do the same for a method whose algorithm needs full steps, as
[`method_higham()`](https://tstev.github.io/bendR/reference/method_higham.md)
does.

## Condition number

To let `bend_control(max_condition = )` work with your method, give it a
setting that bounds the condition number of its target, usually a floor
under the eigenvalues, and apply the rule of "Choosing max_condition" in
[`bend_control()`](https://tstev.github.io/bendR/reference/bend_control.md)
to it. A method without one behaves like
[`method_schaeffer()`](https://tstev.github.io/bendR/reference/method_schaeffer.md).
It can't lower the condition number of a matrix that is already
positive-definite.

## Fixed elements and capping

Elements with a multiplier of 0 are never capped by
`bend_control(max_correlation = )`.
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) stops with
an error if the implied correlation of a fixed element is above the
limit, in the input or during bending, when bending changed its
variances. The built-in methods only raise eigenvalues, so they never
lower a variance; only a method of your own can cause this.

[`bend()`](https://tstev.github.io/bendR/reference/bend.md) finds the
fixed elements from the multipliers, which it only has with the default
update. A custom [`update()`](https://rdrr.io/r/stats/update.html) can
change the matrix in any way, so
[`bend()`](https://tstev.github.io/bendR/reference/bend.md) then treats
no element as fixed. All elements are capped, and the
`weighted_distance` of the iteration trace is `NA`.

## References

Jorjani H, Klei L, Emanuelson U (2003). “A Simple Method for Weighted
Bending of Genetic (Co)variance Matrices.” *Journal of Dairy Science*,
**86**(2), 677–679.
[doi:10.3168/jds.S0022-0302(03)73646-7](https://doi.org/10.3168/jds.S0022-0302%2803%2973646-7)
.

## See also

Other extending bendR:
[`bendR-conditions`](https://tstev.github.io/bendR/reference/bendR-conditions.md),
[`new_bend_method()`](https://tstev.github.io/bendR/reference/new_bend_method.md),
[`new_fill_method()`](https://tstev.github.io/bendR/reference/new_fill_method.md),
[`new_weight_method()`](https://tstev.github.io/bendR/reference/new_weight_method.md),
[`reconstruct()`](https://tstev.github.io/bendR/reference/reconstruct.md)
