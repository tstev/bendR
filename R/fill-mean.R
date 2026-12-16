#' Fill missing elements with the mean of the known correlations
#'
#' Fills each missing element with the mean of the known off-diagonal
#' correlations: of the whole matrix, or, with `groups`, of the same pair of
#' trait groups.
#'
#' With `groups`, a missing correlation between a trait of group A and a trait
#' of group B is filled with the mean of the known correlations between
#' traits of A and traits of B, and one between two traits of A with the mean
#' of the known correlations within A. When a pair of groups has no known
#' correlation, the mean of the whole matrix is used.
#'
#' The mean ignores what the known elements say about a missing one: with
#' correlations of 0.9 between traits 1 and 2 and between traits 2 and 3,
#' the correlation between traits 1 and 3 can't be below 0.62, whatever the
#' mean of the matrix is. Wrap the method in [fill_within_bounds()] to move
#' such a fill to the nearest value that the known correlations allow, or
#' use [fill_trio()], which fills from those bounds. Bending moves a fill
#' that doesn't fit the other elements, as far as the matrix requires.
#'
#' A filled value is an assumption, not an estimate. Report which elements
#' were filled and how.
#'
#' @param groups `NULL` (the default) for the mean of the whole matrix, or a
#'   vector with the group of each trait, in the order of the rows of the
#'   matrix. A named vector is matched to the row names of the matrix when it
#'   has them.
#'
#' @inherit new_fill_method return
#'
#' @family fill methods
#'
#' @examples
#' RG_gaps <- RG
#' RG_gaps["MAS", "MY305"] <- RG_gaps["MY305", "MAS"] <- NA
#'
#' # The mean of all known correlations
#' filled <- fill_missing(RG_gaps, fill = fill_mean())
#' filled["MAS", "MY305"]
#'
#' # The mean of the known correlations between disease and milk production
#' # traits
#' groups <- stats::setNames(ren_traits$group, ren_traits$trait)
#' filled <- fill_missing(RG_gaps, fill = fill_mean(groups = groups))
#' filled["MAS", "MY305"]
#'
#' bend(RG_gaps, fill = fill_mean(groups = groups))
#'
#' @export
fill_mean <- function(groups = NULL) {
  check_groups(groups)

  new_fill_method(
    fill = function(mat, missing) {
      known <- !missing & row(mat) != col(mat)
      if (!any(known)) {
        cli::cli_abort(
          "Can't take the mean of the known correlations: all are missing."
        )
      }
      overall <- mean(mat[known])

      if (is.null(groups)) {
        mat[missing] <- overall
        return(mat)
      }

      group <- match_groups(groups, mat)
      # one key per unordered pair of groups
      low <- pmin(group[row(mat)], group[col(mat)])
      high <- pmax(group[row(mat)], group[col(mat)])
      pair <- paste(low, high)

      means <- tapply(mat[known], pair[known], mean)
      values <- unname(means[pair[missing]])
      values[is.na(values)] <- overall

      mat[missing] <- values
      mat
    }
  )
}

# `NULL`, or a vector of groups without missing values
check_groups <- function(
  x,
  ...,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (!missing(x)) {
    if (is.null(x)) {
      return(invisible(NULL))
    }

    if (rlang::is_atomic(x)) {
      if (anyNA(x)) {
        cli::cli_abort(
          "{.arg {arg}} can't contain NA values.",
          arg = arg,
          call = call
        )
      }
      return(invisible(NULL))
    }
  }

  rlang::stop_input_type(
    x,
    "a vector",
    ...,
    allow_null = TRUE,
    arg = arg,
    call = call
  )
}

# the group of each row of `mat` as an integer code; `groups` is matched by
# name when it and `mat` both have names, otherwise by position
match_groups <- function(groups, mat, call = rlang::caller_env()) {
  if (length(groups) != nrow(mat)) {
    cli::cli_abort(
      c(
        "{.arg groups} must have a group for each of the {nrow(mat)} traits of {.arg mat}.",
        "x" = "It has {length(groups)} element{?s}."
      ),
      call = call
    )
  }

  names_mat <- rownames(mat)
  if (!is.null(names(groups)) && !is.null(names_mat)) {
    only_one <- union(
      setdiff(names(groups), names_mat),
      setdiff(names_mat, names(groups))
    )
    if (length(only_one) || anyDuplicated(names(groups))) {
      cli::cli_abort(
        c(
          "The names of {.arg groups} must be the row names of {.arg mat}, in any order.",
          "x" = if (length(only_one)) {
            "Names in only one of them: {.val {only_one}}."
          } else {
            "Names appear more than once."
          },
          "i" = "Remove the names of {.arg groups} to match by position."
        ),
        call = call
      )
    }
    groups <- groups[names_mat]
  }

  as.integer(factor(groups))
}
