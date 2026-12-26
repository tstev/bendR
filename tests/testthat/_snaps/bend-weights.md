# user-supplied functions are checked when weight methods are created

    Code
      new_weight_method(init = function(x) 1)
    Condition <rlang_error>
      Error in `new_weight_method()`:
      ! `init` must be a function that `bend()` can call.
      x It requires the argument `x`, which `bend()` doesn't supply.
      i It can have `mat`, `type`, and `missing`.
    Code
      new_weight_method(init = function() 1, update = function(x) x)
    Condition <rlang_error>
      Error in `new_weight_method()`:
      ! `update` must be a function that `bend()` can call.
      x It lacks the arguments `mat` and `target`.
      x It requires the argument `x`, which `bend()` doesn't supply.
      i It must have `mat` and `target` and can have `state`.

