#' Pool by correcting the average of two components
#'
#' Averages the estimates of the analyses, and then corrects both matrices
#' together. Their sum stays the same, unless it isn't positive-definite
#' itself.
#'
#' With \eqn{P} the sum of the two averages and \eqn{G} the first of them, the
#' eigenvalues of \eqn{P^{-1}G} are between 0 and 1 when both matrices are
#' positive-definite. `pool_canonical()` moves eigenvalues outside that range
#' to the nearest limit. This is method 2A of Meyer (2013,
#' \doi{10.1111/jbg.12004}).
#'
#' @param min_eigenvalue How far the eigenvalues must be from 0 and from 1, a
#'   number between 0 and 0.5.
#'
#' @return A pool method for [pool()].
#' @family pooling functions
#' @inherit pool examples
#' @export
pool_canonical <- function(min_eigenvalue = 1e-3) {
  check_min_eigenvalue(min_eigenvalue)
  compute <- function(parts, w, start, rows, call) {
    if (length(start) != 2L) {
      cli::cli_abort(
        c(
          "{.fn pool_canonical} needs two components, not {length(start)}.",
          "i" = "{.fn pool_likelihood} pools any number of components."
        ),
        call = call
      )
    }
    names <- rownames(start[[1]])
    first <- start[[1]]
    total <- first + start[[2]][names, names]
    ev <- eigen(total, symmetric = TRUE)
    root <- sqrt(pmax(ev$values, min_eigenvalue))
    back <- ev$vectors %*% (root * t(ev$vectors))
    inverse <- ev$vectors %*% (t(ev$vectors) / root)
    ev <- eigen(inverse %*% first %*% inverse, symmetric = TRUE)
    share <- pmin(pmax(ev$values, min_eigenvalue), 1 - min_eigenvalue)
    vectors <- back %*% ev$vectors
    result <- lapply(list(share, 1 - share), \(l) {
      m <- vectors %*% (l * t(vectors))
      dimnames(m) <- dimnames(first)
      (m + t(m)) / 2
    })
    names(result) <- names(start)
    list(result = result, converged = TRUE, iterations = NA_integer_)
  }
  new_pool_method(compute, NULL, sys.call())
}

#' Pool all components together by maximum likelihood
#'
#' Finds the matrices of all components together that fit the estimates of the
#' analyses best, as in Meyer (2013, \doi{10.1111/jbg.12004}).
#'
#' The method describes a small group of records by how they covary through each
#' component. With \eqn{K} that matrix and \eqn{S} the covariance matrix of the
#' component, the covariance matrix of the records is the sum of
#' \eqn{K \otimes S} over the components. Each analysis counts as an estimate
#' of that matrix, for its own traits.
#'
#' For example, plots of the same line have the same line effect and their own
#' residual. With 3 plots per line, that is a matrix of ones for the lines and
#' an identity matrix for the plots.
#'
#' @param ... One argument per component, with the name it has in the `parts`
#'   of [pool()]. Each is the matrix \eqn{K}, with a row for each record of the
#'   group, or a [pool_component()] if a trait has several effects.
#' @param min_eigenvalue A lower limit for the eigenvalues of the result, for
#'   traits that are scaled to a total variance of 1.
#' @param max_iter The maximum number of iterations.
#'
#' @return A pool method for [pool()].
#' @family pooling functions
#' @inherit pool examples
#' @export
pool_likelihood <- function(..., min_eigenvalue = 1e-3, max_iter = 5000) {
  components <- rlang::list2(...)
  check_min_eigenvalue(min_eigenvalue)
  rlang::check_number_whole(max_iter, min = 1)
  if (length(components) == 0L || !rlang::is_dictionaryish(components)) {
    cli::cli_abort(
      c(
        "{.arg ...} must have one named argument per component.",
        "i" = "For example, {.code pool_likelihood(line = matrix(1, 3, 3), plot = diag(3))}."
      )
    )
  }
  for (x in names(components)) {
    if (!inherits(components[[x]], "bendR_pool_component")) {
      components[[x]] <- as_component(components[[x]], x, rlang::current_env())
    }
  }
  check_group_size(components, rlang::current_env())
  check_separable(components, rlang::current_env())
  strata <- pool_strata(components)

  compute <- function(parts, w, start, rows, call) {
    maximise_likelihood(
      parts,
      w,
      start,
      rows,
      strata,
      min_eigenvalue,
      max_iter,
      call
    )
  }
  new_pool_method(compute, components, sys.call())
}

#' Describe a component with several effects per trait
#'
#' Use `pool_component()` in [pool_likelihood()] for a component in which a
#' trait has more than one effect, and so more than one row. Examples are an
#' intercept and a slope over environments, or the effects of an individual on
#' its own records and on those of others.
#'
#' As in a mixed model, the records of the group are \eqn{Z} times the effects,
#' and the effects covary through \eqn{K}.
#'
#' The first effect is the one of the rows that are named after a trait. For
#' the other effects, `pool_effect()` says which row belongs to which trait. A
#' trait without that effect is left out.
#'
#' @param K The matrix with the covariances between the levels of an effect,
#'   such as a relationship matrix, or 1 if there is one level.
#' @param ... The effects, with names of your choice. The first is a matrix
#'   \eqn{Z}, with a row for each record of the group and a column for each
#'   level in `K`. The others are created by `pool_effect()`.
#' @param Z The matrix \eqn{Z} of the effect, or a vector if `K` is 1.
#'
#' @return A component for [pool_likelihood()], or an effect for
#'   `pool_component()`.
#' @family pooling functions
#'
#' @examples
#' # a line in 4 environments; yield has a slope and height hasn't
#' line <- pool_component(
#'   K = 1,
#'   intercept = c(1, 1, 1, 1),
#'   slope = pool_effect(c(-1.5, -0.5, 0.5, 1.5), yield = "yield_slope")
#' )
#' pool_likelihood(line = line, plot = diag(4))
#' @export
pool_component <- function(K, ...) {
  K <- check_covariance_pattern(K, "K")
  effects <- rlang::list2(...)
  if (length(effects) == 0L || !rlang::is_dictionaryish(effects)) {
    cli::cli_abort("{.arg ...} must have one named argument per effect.")
  }
  z <- list()
  extra <- NULL
  for (i in seq_along(effects)) {
    name <- names(effects)[i]
    effect <- effects[[i]]
    is_effect <- inherits(effect, "bendR_pool_effect")
    if (i > 1L && !is_effect) {
      cli::cli_abort(
        c(
          "Can't tell which rows belong to effect {.arg {name}}.",
          "i" = "Use {.code {name} = pool_effect(Z, TRAIT = \"ROW\")}. Only the first effect has the rows that are named after a trait."
        )
      )
    }
    if (i == 1L && is_effect) {
      cli::cli_abort(
        "The first effect, {.arg {name}}, must be a matrix. Its rows are the ones that are named after a trait."
      )
    }
    if (is_effect) {
      extra <- rbind(
        extra,
        data.frame(
          row = unname(effect$rows),
          trait = names(effect$rows),
          effect = i
        )
      )
      effect <- effect$Z
    }
    check_numeric(effect, arg = name)
    effect <- as.matrix(effect)
    if (ncol(effect) != nrow(K) || (i > 1L && nrow(effect) != nrow(z[[1]]))) {
      cli::cli_abort(
        "{.arg {name}} must have a column for each of the {nrow(K)} level{?s} in {.arg K}, and a row for each record."
      )
    }
    z[[i]] <- effect
  }
  if (anyDuplicated(extra$row)) {
    cli::cli_abort("A row can belong to only one effect.")
  }
  z_all <- do.call(rbind, z)
  new_pool_component(z_all %*% K %*% t(z_all), names(effects), extra)
}

#' @rdname pool_component
#' @export
pool_effect <- function(Z, ...) {
  check_numeric(Z)
  rows <- rlang::list2(...)
  is_row <- vapply(rows, rlang::is_string, logical(1))
  if (length(rows) == 0L || !rlang::is_dictionaryish(rows) || !all(is_row)) {
    cli::cli_abort(
      c(
        "{.arg ...} must name the row of each trait that has this effect.",
        "i" = "For example, {.code pool_effect(Z, yield = \"yield_slope\")}."
      )
    )
  }
  structure(list(Z = Z, rows = unlist(rows)), class = "bendR_pool_effect")
}

#' @export
print.bendR_pool_method <- function(x, ...) {
  cat_cli({
    cli::cli_text("{.cls bendR_pool_method} {call_link(x$call)}")
    for (name in names(x$components)) {
      component <- x$components[[name]]
      cli::cli_verbatim(component_label(component, name))
    }
  })
  invisible(x)
}

#' @export
print.bendR_pool_component <- function(x, ...) {
  cat_cli({
    cli::cli_text("{.cls bendR_pool_component}")
    cli::cli_verbatim(component_label(x))
  })
  invisible(x)
}

# one line per effect, with the rows it has
component_label <- function(x, name = NULL) {
  size <- nrow(x$K) / length(x$effects)
  head <- paste0(
    "  ",
    name,
    if (!is.null(name)) ": ",
    size,
    " records per group"
  )
  if (length(x$effects) == 1L) {
    return(head)
  }
  lines <- vapply(seq_along(x$effects), character(1), FUN = \(i) {
    own <- x$extra[x$extra$effect == i, ]
    what <- if (i == 1L) {
      "the rows named after a trait"
    } else {
      paste0(own$trait, " in row ", own$row, collapse = ", ")
    }
    paste0("    ", x$effects[i], ": ", what)
  })
  c(head, lines)
}

# constructors and checks -------------------------------------------------------

new_pool_method <- function(compute, components, call) {
  structure(
    list(compute = compute, components = components, call = call),
    class = "bendR_pool_method"
  )
}

# `K` has a block of records x records for each pair of effects
new_pool_component <- function(K, effects, extra = NULL) {
  structure(
    list(K = K, effects = effects, extra = extra),
    class = "bendR_pool_component"
  )
}

as_component <- function(x, name, call) {
  new_pool_component(check_covariance_pattern(x, name, call), "effect")
}

check_covariance_pattern <- function(x, arg, call = rlang::caller_env()) {
  check_numeric(x, arg = arg, call = call)
  if (length(x) == 1L) {
    x <- as.matrix(x)
  }
  check_symmetric_matrix(x, arg = arg, call = call)
  ev <- eigen(x, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < -1e-8 * max(abs(ev)) || max(ev) <= 0) {
    cli::cli_abort(
      "{.arg {arg}} can't have negative eigenvalues, because it describes covariances.",
      call = call
    )
  }
  unname(x)
}

check_min_eigenvalue <- function(x, call = rlang::caller_env()) {
  check_positive_number(x, arg = "min_eigenvalue", call = call)
  if (x >= 0.5) {
    cli::cli_abort("{.arg min_eigenvalue} must be below 0.5.", call = call)
  }
}

group_sizes <- function(components) {
  vapply(components, \(x) nrow(x$K) / length(x$effects), numeric(1))
}

check_group_size <- function(components, call) {
  sizes <- group_sizes(components)
  if (length(unique(sizes)) > 1L) {
    cli::cli_abort(
      c(
        "All components must describe the same group of records.",
        "x" = "The number of records is {.val {sizes}} for {.code {names(sizes)}}."
      ),
      call = call
    )
  }
}

# For one trait with all effects, the variances and covariances are the
# coefficients of these patterns. If the patterns depend on each other, no data
# can tell the components apart.
check_separable <- function(components, call) {
  size <- group_sizes(components)[[1]]
  patterns <- unlist(
    lapply(components, \(x) {
      n <- length(x$effects)
      block <- \(i) (i - 1) * size + seq_len(size)
      pairs <- which(lower.tri(diag(n), diag = TRUE), arr.ind = TRUE)
      lapply(seq_len(nrow(pairs)), \(p) {
        k <- x$K[block(pairs[p, 1]), block(pairs[p, 2])]
        c(k + t(k))
      })
    }),
    recursive = FALSE
  )
  patterns <- do.call(cbind, patterns)
  rank <- qr(patterns)$rank
  if (rank < ncol(patterns)) {
    cli::cli_abort(
      c(
        "This group of records can't tell the components apart.",
        "x" = "A trait has {ncol(patterns)} variances and covariances over {.code {names(components)}}, and the group only shows {rank} of them.",
        "i" = "Use a larger group, or one with records that are related in more ways."
      ),
      class = "bendR_error_not_separable",
      call = call
    )
  }
}

# likelihood ------------------------------------------------------------------

# With one effect per component, matrices `K` that share their eigenvectors
# split the group into independent records. Records with the same coefficients
# are counted together, which makes large groups as fast as small ones.
pool_strata <- function(components) {
  ks <- lapply(components, `[[`, "K")
  whole <- list(list(K = ks, times = 1))
  if (any(lengths(lapply(components, `[[`, "effects")) > 1L)) {
    return(whole)
  }
  mix <- Reduce(`+`, Map(`*`, ks, sqrt(seq_along(ks) + 1)))
  vectors <- eigen(mix, symmetric = TRUE)$vectors
  rotated <- lapply(ks, \(k) crossprod(vectors, k %*% vectors))
  off <- vapply(rotated, \(k) max(abs(k - diag(diag(k), nrow(k)))), numeric(1))
  if (max(off) > 1e-8 * max(abs(unlist(ks)))) {
    return(whole)
  }
  values <- do.call(cbind, lapply(rotated, diag))
  key <- apply(signif(round(values, 8), 6), 1, paste, collapse = " ")
  lapply(unique(key), \(k) {
    first <- values[match(k, key), ]
    list(K = lapply(first, as.matrix), times = sum(key == k))
  })
}

# the linear map from the elements of a component to the covariance matrix of
# the records, with the traits within a record together
pool_map <- function(k, rows, traits, n_effects) {
  size <- nrow(k) / n_effects
  block <- function(e) (e - 1) * size + seq_len(size)
  n <- nrow(rows)
  out <- matrix(0, (size * length(traits))^2, n^2)
  trait <- match(rows$trait, traits)
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      unit <- matrix(0, length(traits), length(traits))
      unit[trait[i], trait[j]] <- 1
      pattern <- k[block(rows$effect[i]), block(rows$effect[j]), drop = FALSE]
      out[, i + (j - 1) * n] <- kronecker(pattern, unit)
    }
  }
  out
}

maximise_likelihood <- function(
  parts,
  w,
  start,
  rows,
  strata,
  min_eigenvalue,
  max_iter,
  call
) {
  names <- names(start)
  n <- vapply(start, nrow, integer(1))
  n_effects <- vapply(rows, \(r) max(r$effect), numeric(1))
  low <- lapply(n, \(k) lower.tri(diag(k), diag = TRUE))
  owner <- rep(seq_along(names), vapply(low, sum, integer(1)))

  # each analysis as covariance matrices of the records, one per stratum
  terms <- list()
  for (i in seq_along(parts)) {
    traits <- part_traits(parts[[i]], rows)
    index <- lapply(names, \(x) which(rows[[x]]$trait %in% traits))
    has <- which(lengths(index) > 0L)
    for (stratum in strata) {
      maps <- lapply(has, \(x) {
        own <- rows[[x]][index[[x]], ]
        k <- stratum$K[[names[x]]]
        pool_map(k, own, traits, max(n_effects[x], 1))
      })
      s <- Reduce(
        `+`,
        Map(
          \(map, x) {
            own <- rows[[x]]$row[index[[x]]]
            map %*% c(parts[[i]][[names[x]]][own, own])
          },
          maps,
          has
        )
      )
      s <- matrix(s, sqrt(length(s)))
      check_usable_part(s, i, call)
      terms[[length(terms) + 1L]] <- list(
        s = s,
        maps = maps,
        has = has,
        index = index,
        w = w[i] * stratum$times
      )
    }
  }

  build <- function(theta) {
    lapply(seq_along(names), \(x) {
      l <- matrix(0, n[x], n[x])
      l[low[[x]]] <- theta[owner == x]
      l
    })
  }
  value <- \(l) tcrossprod(l) + diag(min_eigenvalue, nrow(l))

  # optim() asks for the value and the gradient of the same point separately
  last <- NULL
  evaluate <- function(theta) {
    if (identical(last$theta, theta)) {
      return(last)
    }
    ls <- build(theta)
    vs <- lapply(ls, value)
    f <- 0
    d <- lapply(n, \(k) matrix(0, k, k))
    for (term in terms) {
      v <- 0
      for (j in seq_along(term$has)) {
        r <- term$index[[term$has[j]]]
        v <- v + term$maps[[j]] %*% c(vs[[term$has[j]]][r, r])
      }
      ch <- chol(matrix(v, nrow(term$s)))
      inverse <- chol2inv(ch)
      f <- f + term$w * (2 * sum(log(diag(ch))) + sum(inverse * term$s))
      slope <- c(inverse - inverse %*% term$s %*% inverse)
      for (j in seq_along(term$has)) {
        x <- term$has[j]
        r <- term$index[[x]]
        d[[x]][r, r] <- d[[x]][r, r] +
          term$w * c(crossprod(term$maps[[j]], slope))
      }
    }
    gradient <- unlist(Map(\(d, l, k) ((d + t(d)) %*% l)[k], d, ls, low))
    last <<- list(theta = theta, f = f, gradient = unname(gradient))
    last
  }

  theta <- unlist(Map(
    \(x, k) {
      ev <- eigen(x, symmetric = TRUE)
      values <- pmax(ev$values - min_eigenvalue, min_eigenvalue / 10)
      t(chol(ev$vectors %*% (values * t(ev$vectors))))[k]
    },
    start,
    low
  ))
  out <- stats::optim(
    unname(theta),
    \(x) evaluate(x)$f,
    \(x) evaluate(x)$gradient,
    method = "BFGS",
    control = list(maxit = max_iter, reltol = 1e-13)
  )
  result <- Map(
    \(l, x) {
      m <- value(l)
      dimnames(m) <- dimnames(x)
      m
    },
    build(out$par),
    start
  )
  names(result) <- names
  list(
    result = result,
    converged = out$convergence == 0L,
    iterations = as.integer(out$counts[[2]])
  )
}

# the likelihood has no maximum for an estimate with negative eigenvalues
check_usable_part <- function(s, i, call) {
  ev <- eigen(s, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < -1e-8 * max(ev)) {
    cli::cli_abort(
      c(
        "The matrices of {.code parts[[{i}]]} aren't positive-definite.",
        "i" = "Make them positive-definite first, for example with {.fn bend}."
      ),
      class = "bendR_error_part_not_pd",
      call = call
    )
  }
}
