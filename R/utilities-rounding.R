# Rounding a matrix to `digits` decimals or significant digits, in bend() and
# write_matrix()

# the elements of a correlation matrix are on one scale; those of a
# (co)variance matrix follow the units of the traits
default_rounding <- function(type) {
  if (identical(type, "R")) "decimals" else "significant"
}

# `control` with the rounding that suits the matrix type, when the user left the
# choice to bend()
resolve_rounding <- function(control, type, call) {
  if (!is.null(control$digits) && is.null(control$rounding)) {
    control$rounding <- default_rounding(type)
    check_digits(control$digits, control$rounding, arg = "digits", call = call)
  }
  control
}

round_matrix <- function(x, digits, rounding) {
  if (is.null(digits)) {
    x
  } else if (identical(rounding, "significant")) {
    signif(x, digits)
  } else {
    round(x, digits)
  }
}

# `digits` of `bend_control()` and `write_matrix()` as an integer: `NULL`, or
# a whole number of decimals or, with `rounding = "significant"`, of
# significant digits. Without `rounding` it may still count decimals, so only
# their limit applies; `bend()` checks again once it has chosen the rounding
# for the matrix type.
#
# A double has no decimals beyond the 324th: the smallest is about 5e-324.
# `signif()` treats 0 digits as 1, so 0 can only mean decimals. A double holds
# at most 22 significant digits, and `format()` won't write more.
check_digits <- function(
  digits,
  rounding = NULL,
  arg = rlang::caller_arg(digits),
  call = rlang::caller_env()
) {
  rlang::check_number_whole(
    digits,
    min = 0,
    allow_null = TRUE,
    arg = arg,
    call = call
  )
  if (is.null(digits)) {
    return(NULL)
  }
  if (!identical(rounding, "significant")) {
    if (digits > 324) {
      cli::cli_abort(
        c(
          "{.arg {arg}} must be at most 324 decimals, not {digits}.",
          "i" = "A double has no decimals beyond the 324th."
        ),
        call = call
      )
    }
    return(as.integer(digits))
  }
  if (digits == 0) {
    cli::cli_abort(
      c(
        "{.arg {arg}} must be at least 1 to round to significant digits, not 0.",
        "i" = "Use {.code rounding = \"decimals\"} to round to 0 decimals."
      ),
      call = call
    )
  }
  if (digits > 22) {
    cli::cli_abort(
      c(
        "{.arg {arg}} must be at most 22 to round to significant digits, not {digits}.",
        "i" = "A double holds about 16 significant digits, and {.fn write_matrix} writes at most 22."
      ),
      call = call
    )
  }
  as.integer(digits)
}

# "4 decimals" or "4 significant digits"; `digits` of `bend_control()`, not the
# significant digits that are printed
rounding_label <- function(digits, rounding) {
  unit <- if (identical(rounding, "significant")) {
    "significant digit"
  } else {
    "decimal"
  }
  paste0(digits, " ", unit, if (digits == 1L) "" else "s")
}
