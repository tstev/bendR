# The filled matrices of bend_sensitivity(), and mixes of them

# The fill side: nothing without missing elements; otherwise the matrix as
# correlations, filled by each fill method, and a table of those fills
fill_choices <- function(mat, type, fill, fill_mix, call) {
  if (!anyNA(mat)) {
    return(list(choices = fill[1L], values = NULL))
  }

  missing <- is.na(mat)
  values <- lapply(fill, function(method) {
    filled <- fill_matrix(mat, missing, type, method, call)
    stats::cov2cor(filled)
  })
  inform_filled_choices(missing, fill)

  known <- stats::cov2cor(replace(mat, missing, 0))
  bounds <- trio_bounds(replace(known, missing, NA))
  where <- unname(which(missing & upper.tri(missing), arr.ind = TRUE))
  table <- data.frame(
    row = element_label(rownames(mat), where[, 1]),
    col = element_label(colnames(mat), where[, 2]),
    lower = bounds$lower[where],
    upper = bounds$upper[where]
  )
  # one column per fill method, kept apart from the bounds
  table$fill <- matrix(
    unlist(lapply(values, \(x) x[where])),
    nrow = nrow(where),
    dimnames = list(NULL, names(values))
  )

  list(
    choices = fill,
    values = values,
    missing = missing,
    where = where,
    table = table
  )
}

# say that missing elements were filled, once for each fill method: a filled
# value is an assumption, and the fill is one of the choices compared
inform_filled_choices <- function(missing, fill) {
  if (length(fill) == 1L) {
    inform_filled(missing, fill[[1L]])
    return(invisible(NULL))
  }

  n <- count_missing(missing)
  cli::cli_inform(
    "Filled {n} missing element{?s} with each of {length(fill)} fill methods.",
    class = "bendR_message_filled"
  )
  invisible(NULL)
}

# Mixed fills: each missing element takes its value from one of the fill
# methods. All combinations when at most `max_fill`, else the reference, one
# missing element at a time, and random ones.
mix_fills <- function(fills, max_fill, n_other, max_bends, call) {
  k <- length(fills$values)
  m <- nrow(fills$where)
  if (k == 1L || m == 1L) {
    cli::cli_inform(
      c(
        "{.code fill_mix = TRUE} has nothing to mix.",
        "i" = if (k == 1L) {
          "Give {.arg fill} a list of fill methods."
        } else {
          "{.arg mat} has one missing element."
        }
      ),
      class = "bendR_message_nothing_to_mix"
    )
    return(NULL)
  }

  combinations <- k^m
  sampled <- combinations > max_fill
  if (!sampled) {
    picks <- as.matrix(expand.grid(rep(list(seq_len(k)), m)))
  } else {
    # each missing element in turn with each other method
    single <- do.call(
      rbind,
      lapply(seq_len(m), function(g) {
        rows <- matrix(1L, nrow = k - 1L, ncol = m)
        rows[, g] <- seq_len(k)[-1L]
        rows
      })
    )
    picks <- rbind(rep(1L, m), single)
    if (nrow(picks) > max_fill) {
      n <- nrow(picks) * n_other
      cli::cli_abort(
        c(
          "{.arg max_bends} is too small to mix the fills.",
          "x" = "Trying each of the {m} missing elements with each fill method takes {n} bends, more than {.code max_bends = {max_bends}}.",
          "i" = "Increase {.arg max_bends}, or use {.code fill_mix = FALSE}."
        ),
        call = call
      )
    }
    while (nrow(picks) < max_fill) {
      draws <- matrix(sample.int(k, m * max_fill, replace = TRUE), ncol = m)
      picks <- unique(rbind(picks, draws))
    }
    picks <- picks[seq_len(max_fill), , drop = FALSE]
  }
  picks <- unname(picks)

  values <- lapply(seq_len(nrow(picks)), function(i) {
    out <- fills$values[[1L]]
    for (g in seq_len(m)) {
      a <- fills$where[g, 1]
      c <- fills$where[g, 2]
      out[a, c] <- out[c, a] <- fills$values[[picks[i, g]]][a, c]
    }
    out
  })

  labels <- paste("mix", seq_len(nrow(picks)))
  methods <- matrix(
    names(fills$values)[picks],
    nrow = nrow(picks),
    dimnames = list(
      labels,
      sprintf("[%s, %s]", fills$table$row, fills$table$col)
    )
  )

  list(
    values = values,
    choices = rlang::set_names(vector("list", length(labels)), labels),
    methods = methods,
    combinations = combinations,
    sampled = sampled
  )
}
