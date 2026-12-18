#' Writing bend, weight and fill methods
#'
#' @description
#' [bend()] splits bending into parts, so that a new method doesn't have to
#' re-implement the shared work:
#'
#' * A **bend method**, created with [new_bend_method()], proposes a
#'   *target* from the current matrix.
#' * A **weight method**, created with [new_weight_method()], decides how far
#'   each element moves towards the target.
#' * A **fill method**, created with [new_fill_method()], proposes a value
#'   for each missing element of the input, once, before bending.
#' * The **driver**, [bend()], checks the input, runs the iterations, checks
#'   the results of your functions, rescales a correlation matrix to a unit
#'   diagonal after each update, caps correlations with
#'   `bend_control(max_correlation = )`, decides when to stop and builds the
#'   result.
#'
#' Any bend method works with any weight method and any fill method, unless
#' it declares `weights = "none"` (see "Methods that do their own
#' weighting"). This page is the full contract for the functions you give
#' [new_bend_method()], [new_weight_method()] and [new_fill_method()].
#' `vignette("extending-bendR")` writes methods step by step.
#'
#' New features of this interface come as optional arguments of the
#' constructors and optional elements of the results, so methods written for
#' this version keep working.
#'
#' @section One iteration:
#'
#' In outline, [bend()] does this:
#'
#' ```r
#' if (input has missing elements) {
#'   input <- fill(mat = input, missing = missing)               # fill method
#' }
#' state   <- init(mat = input, type = type, missing = missing)  # bend method
#' weights <- init(mat = input, type = type, missing = missing)  # weight method
#' current <- input
#' done    <- TRUE
#' while (current isn't positive-definite, or max_condition isn't met, or
#'        not done, and fewer than max_iter iterations ran) {
#'   out     <- step(mat = current, type = type, state = state)
#'   state   <- out$state                      # passed to the next step()
#'   done    <- out$done                       # TRUE if step() doesn't say
#'   current <- update(mat = current, target = out$target, state = weights)
#'   # bend() rescales "R" to a unit diagonal, symmetrises, and caps
#'   # correlations with max_correlation
#' }
#' ```
#'
#' The default `update()` is \eqn{M - (M - T) \odot w}{M - (M - T) * w}, where
#' \eqn{M} is the current matrix, \eqn{T} the target and \eqn{w} the multipliers
#' returned by the weight method's `init()`. A multiplier of 0 keeps an element,
#' and 1 moves it fully to the target.
#'
#' @section The functions:
#'
#' | Function | Called | Arguments it can have | Returns |
#' |---|---|---|---|
#' | `step()` | every iteration | `mat` (required), `type`, `state` | the target, or `list(target = , state = )` if it has `state`, optionally with `done` |
#' | `init()` of a bend method | once, before the first iteration | `mat`, `type`, `missing` | the state of the first `step()` |
#' | `init()` of a weight method | once, before the first iteration | `mat`, `type`, `missing` | the state of the weight method, which is the multipliers with the default update |
#' | `update()` | every iteration | `mat` and `target` (required), `state` | the next weighted matrix |
#' | `fill()` | once, before `init()`, if the input has missing elements | `mat` (required), `missing` | the filled matrix |
#'
#' The arguments are:
#'
#' * `mat`: the input matrix for `init()`, and the current matrix for `step()`
#'   and `update()`. When the input had missing elements, `init()` gets the
#'   matrix with those elements filled.
#' * `missing`: a logical matrix the size of `mat`, `TRUE` at the elements
#'   that were missing in the input and have been filled by the fill method
#'   (see [fill_missing()]), and `FALSE` everywhere without missing elements.
#'   A weight method can use it to let filled elements move more freely, as
#'   [weights_hadamard()] does.
#' * `type`: `"V"` for a (co)variance matrix or `"R"` for a correlation
#'   matrix.
#' * `state`: for `step()`, the state returned by the previous `step()`, or
#'   the result of the bend method's `init()` for the first call (`NULL`
#'   without `init()`); for `update()`, the result of the weight method's
#'   `init()`, the same in every iteration.
#' * `target`: the target proposed by `step()`.
#'
#' The result of `step()` can have `done`, `TRUE` or `FALSE`, besides `target`
#' and `state`; see "Stopping".
#'
#' [bend()] passes each function only the arguments it has, so list only the
#' ones you need; a function with `...` receives them all. A function must not
#' require other arguments.
#'
#' Every matrix a function returns must be numeric, with the dimensions of
#' `mat` and only finite values. [bend()] symmetrises the result of each
#' iteration. Multipliers are a single number or a matrix the size of `mat`,
#' between 0 and 1; a multiplier above 1 moves an element past the target, so
#' bending could diverge. When the multipliers and `mat` both have row and
#' column names, [bend()] matches them by name, otherwise by position.
#'
#' @section The `fill()` function:
#'
#' * `fill()` gets `mat` on the correlation scale, with a unit diagonal and `NA`
#'   at the missing elements. [bend()] divides a (co)variance matrix by the
#'   standard deviations of its traits first, and scales the filled correlations
#'   back, so one fill method works for both matrix types. Row and column names
#'   are kept.
#' * `fill()` can also have `missing`, a logical matrix that is `TRUE` at the
#'   missing elements, the same as `is.na(mat)`.
#' * `fill()` returns `mat` with every `NA` replaced by a correlation in
#'   \[-1, 1\], symmetrically, and all known elements unchanged. Changing
#'   estimates is the job of bending, so the filled matrix doesn't have to be
#'   positive-definite.
#' * `fill()` has no state and runs once. Anything else it needs is an argument
#'   of the function that creates the method.
#'
#' [correlation_bounds()] gives the interval that the known correlations allow
#' for each missing one, as [fill_trio()] uses. [fill_missing()] runs a fill
#' method without bending.
#'
#' @section State:
#'
#' `mat` is all most bend methods need. The state is for a method that needs
#' more than the current matrix. That can be a value computed once from the
#' input, which `step()` no longer sees after the first iteration, or a value
#' that changes from one iteration to the next, such as the correction term of
#' an alternating projection method. The next `step()` gets exactly the state
#' that this one returns, so a value that every call needs must be returned by
#' every call. [bend()] checks the shape of the result of `step()` at every
#' call, so a `step()` with `state` can't lose its state by returning only the
#' target.
#'
#' A weight method's state can't change, because `update()` gets the result of
#' `init()` in every iteration.
#'
#' The state of a bend method can change in every iteration.
#' `vignette("extending-bendR")` has an example, Dykstra's correction of
#' Higham's alternating projections.
#'
#' @section Stopping:
#'
#' [bend()] stops as soon as the matrix is positive-definite and meets
#' `bend_control(max_condition = )`. That suits a method whose result is the
#' first such matrix, but not an iterative algorithm whose result is the
#' matrix it converges to. Such a method returns `done = FALSE` from `step()`
#' until it has converged, by a criterion of its own, such as that the matrix
#' no longer changes, and `done = TRUE` from then on. A `step()` that doesn't
#' return `done` is done in every iteration.
#'
#' `done` can only make [bend()] go on. The result must still be
#' positive-definite and meet `max_condition`, and [bend()] still stops after
#' `bend_control(max_iter = )` iterations, or when a step no longer changes
#' the matrix. If it stops before the method is done, it warns, and
#' `converged` in its result is `FALSE`. Before the first iteration no step
#' has run, so a positive-definite input is returned as it is.
#'
#' @section Correlation matrices:
#'
#' A correlation matrix keeps its unit diagonal. After each update, [bend()]
#' rescales it to \eqn{D^{-1/2} M D^{-1/2}}{D^(-1/2) M D^(-1/2)}, where
#' \eqn{D} is the diagonal of the updated matrix \eqn{M}, as step 4 of
#' \insertCite{jorjani2003;textual}{bendR} does. Rescaling keeps a
#' positive-definite matrix positive-definite. A matrix whose diagonal is
#' already 1, for example after a target with a unit diagonal, is left as it
#' is. So a bend method for correlation matrices only needs targets with a
#' positive diagonal, and the same method works for both types. [bend()]
#' stops with an error if the diagonal isn't positive after the update.
#'
#' For a correlation matrix, [bend()] sets the diagonal of a matrix of
#' multipliers to 0, because the unit diagonal is known exactly.
#'
#' @section Checks and errors:
#'
#' The functions are checked when the method is created, and their results
#' each time [bend()] calls them. An error inside one of them is reported by
#' [bend()] with the `call` of the method, such as `method_floor()`, so that the
#' user sees which method failed. The `call` argument of the constructors sets
#' that call, and it is stored in the result of [bend()]. It defaults to the
#' call of the function that created the method, which is almost always what
#' you want.
#'
#' R evaluates an argument only when it is first used, which for an argument
#' used in `step()` is during [bend()]. Force the arguments of your method's
#' constructor with [force()], or by checking them, so that methods created in
#' a loop each keep their own value.
#'
#' [bend_sensitivity()] can run the bends on mirai workers. bendR is attached
#' there, so your method can call its functions, such as [reconstruct()], by
#' name. It can't rely on objects in your global environment, so pass
#' everything it needs as arguments of its constructor.
#'
#' @section Methods that do their own weighting:
#'
#' `step()` doesn't receive the weights. A method that weights the change
#' itself takes its weight data as arguments of its constructor, returns the
#' next matrix as its target, and is used with the default
#' `weights = weights_none()`, which moves the matrix fully to the target.
#' Combined with another weight method, the change would be weighted twice.
#'
#' Declare such a method with `weights = "none"` in [new_bend_method()]. Then
#' [bend()] stops with an error unless the weights move every element fully
#' to the target, which takes the default update with every off-diagonal
#' multiplier 1, as with [weights_none()]. Do the same for a method whose
#' algorithm needs full steps, such as alternating projections.
#'
#' @section Condition number:
#'
#' To let `bend_control(max_condition = )` work with your method, give it a
#' setting that bounds the condition number of its target, usually a floor
#' under the eigenvalues, and apply the rule of "Choosing max_condition" in
#' [bend_control()] to it. A method without one behaves like
#' [method_schaeffer()]. It can't lower the condition number of a matrix that
#' is already positive-definite.
#'
#' @section Fixed elements and capping:
#'
#' Elements with a multiplier of 0 are never capped by
#' `bend_control(max_correlation = )`. [bend()] stops with an error if the
#' implied correlation of a fixed element is above the limit, in the input or
#' during bending, when bending changed its variances. The built-in methods
#' only raise eigenvalues, so they never lower a variance; only a method of
#' your own can cause this.
#'
#' [bend()] finds the fixed elements from the multipliers, which it only has
#' with the default update. A custom `update()` can change the matrix in any
#' way, so [bend()] then treats no element as fixed. All elements are capped,
#' and the `weighted_distance` of the iteration trace is `NA`.
#'
#' @references
#' \insertAllCited{}
#'
#' @family extending bendR
#'
#' @name bendR-extending
NULL
