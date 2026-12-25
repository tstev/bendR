# The simulation behind vignettes/articles/simulation.Rmd, which explains it.
# It compares the bend methods on estimated genetic (co)variance matrices whose
# true values are known.
#
# Run from the package root, on Linux or macOS:
#   Rscript data-raw/simulation-bend-methods.R [matrices] [cores] [folder]
# 400 matrices on 6 cores take about 3 minutes. The results don't depend on the
# number of cores, because every matrix has a seed of its own.
#
# Writes two files to vignettes/articles/, or to `folder`:
# - simulation-matrices.csv: one row per simulated matrix
# - simulation-results.csv: one row per way of bending, over all matrices

args <- commandArgs(trailingOnly = TRUE)
n_matrices <- if (length(args) >= 1) as.integer(args[[1]]) else 400L
cores <- if (length(args) >= 2) as.integer(args[[2]]) else 6L
folder <- if (length(args) >= 3) args[[3]] else "vignettes/articles"

# one thread per process, as the matrices already run in parallel
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1)
pkgload::load_all(quiet = TRUE)

upper <- function(x) x[upper.tri(x)]
rms <- function(x) sqrt(mean(x^2))
eigenvalues <- function(x) eigen(x, symmetric = TRUE, only.values = TRUE)$values

# Simulate --------------------------------------------------------------------

# A true correlation matrix with groups of related traits. In half of the
# matrices the last trait is nearly the sum of the first two, as the calving
# interval in `RG` nearly is of two other intervals.
true_correlations <- function(p) {
  n_groups <- max(2, round(p / 3.5))
  group <- sample(rep_len(seq_len(n_groups), p))
  between_groups <- cov2cor(tcrossprod(
    matrix(rnorm(3 * n_groups^2), n_groups)
  ))
  loading <- runif(p, 0.6, 0.98) *
    sample(c(-1, 1), p, replace = TRUE, prob = c(0.25, 0.75))
  r <- between_groups[group, group] * tcrossprod(loading)
  diag(r) <- 1
  if (runif(1) < 0.5) {
    sum_of_two <- diag(p)
    sum_of_two[p, ] <- 0
    sum_of_two[p, 1:2] <- 1
    r <- sum_of_two %*% r %*% t(sum_of_two)
    r[p, p] <- r[p, p] * 1.02
    r <- cov2cor(r)
  }
  r
}

# The true parameters, on the scale of phenotypic standard deviations, and the
# size of the data
true_parameters <- function() {
  p <- sample(5:20, 1)
  h2 <- 10^runif(p, log10(0.05), log10(0.6))
  r <- true_correlations(p)
  list(
    p = p,
    r = r,
    genetic = r * tcrossprod(sqrt(h2)),
    residual = true_correlations(p) * tcrossprod(sqrt(1 - h2)),
    sires = sample(20:80, 1),
    daughters = sample(20:60, 1),
    # the probability that a farm records each trait
    recorded = runif(p, 0.5, 1)
  )
}

# Estimate every pair of traits in an analysis of its own: an analysis of
# variance of sires within farms, on the farms that recorded both traits. The
# sums of squares of balanced half-sib families have a Wishart distribution, so
# they are drawn directly instead of simulating each cow. Returns `NULL` when an
# estimated variance isn't positive.
estimate <- function(truth, farms = 13) {
  p <- truth$p
  n <- truth$daughters
  df_sires <- truth$sires - 1
  df_within <- truth$sires * (n - 1)
  within <- truth$genetic * 3 / 4 + truth$residual
  root <- chol(within + n * truth$genetic / 4)
  ss_sires <- replicate(
    farms,
    crossprod(matrix(rnorm(df_sires * p), df_sires) %*% root)
  )
  ss_within <- rWishart(farms, df_within, within)
  recorded <- matrix(
    runif(farms * p) < rep(truth$recorded, each = farms),
    farms
  )
  # so that each pair of traits shares at least three farms
  recorded[1:3, ] <- TRUE

  r <- diag(p)
  r_se <- matrix(0, p, p)
  cov_se <- matrix(0, p, p)
  # row i, column j: the variance of trait i in its analysis with trait j
  variances <- matrix(NA_real_, p, p)
  for (i in seq_len(p)) {
    for (j in i:p) {
      ij <- c(i, j)
      both <- recorded[, i] & recorded[, j]
      df_s <- sum(both) * df_sires
      df_w <- sum(both) * df_within
      ms_s <- rowSums(ss_sires[ij, ij, both, drop = FALSE], dims = 2) / df_s
      ms_w <- rowSums(ss_within[ij, ij, both, drop = FALSE], dims = 2) / df_w
      g <- 4 * (ms_s - ms_w) / n
      if (min(diag(g)) <= 0) {
        return(NULL)
      }
      # standard errors from the estimates, as in practice
      v <- function(ms, df) (ms[1, 1] * ms[2, 2] + ms[1, 2]^2) / df
      se <- 4 / n * sqrt(v(ms_s, df_s) + v(ms_w, df_w))
      cov_se[i, j] <- cov_se[j, i] <- se
      variances[i, j] <- g[1, 1]
      variances[j, i] <- g[2, 2]
      if (i == j) {
        next
      }
      sds <- sqrt(g[1, 1] * g[2, 2])
      # estimates by REML stay within the bounds too
      r_ij <- max(-0.99, min(0.99, g[1, 2] / sds))
      # delta method for a ratio
      gradient <- matrix(
        c(
          -r_ij / (2 * g[1, 1]),
          1 / (2 * sds),
          1 / (2 * sds),
          -r_ij / (2 * g[2, 2])
        ),
        2
      )
      v <- function(ms, df) {
        2 * sum((gradient %*% ms) * t(gradient %*% ms)) / df
      }
      r[i, j] <- r[j, i] <- r_ij
      se <- 4 / n * sqrt(v(ms_s, df_s) + v(ms_w, df_w))
      r_se[i, j] <- r_se[j, i] <- max(se, 0.005)
    }
  }
  # a trait has a variance from each analysis; use their mean
  sds <- sqrt(rowMeans(variances))
  list(r = r, r_se = r_se, g = r * tcrossprod(sds), g_se = cov_se)
}

# Estimates that aren't positive-definite, with the parameters behind them
simulate <- function(i) {
  set.seed(20261225 + i)
  tries <- 0L
  repeat {
    tries <- tries + 1L
    truth <- true_parameters()
    estimates <- estimate(truth)
    if (!is.null(estimates) && min(eigenvalues(estimates$r)) < 0) {
      # where each trait lies in the range of units
      units <- runif(truth$p, -0.5, 0.5)
      return(list(
        id = i,
        truth = truth,
        estimates = estimates,
        units = units,
        tries = tries
      ))
    }
  }
}

describe <- function(x) {
  r <- upper(x$estimates$r)
  se <- upper(x$estimates$r_se)
  values <- eigenvalues(x$estimates$r)
  data.frame(
    traits = x$truth$p,
    cows = 13 * x$truth$sires * x$truth$daughters,
    tries = x$tries,
    median_correlation = median(abs(r)),
    high_correlation = quantile(abs(r), 0.9, names = FALSE),
    median_se = median(se),
    # about 1 when the standard errors are right
    error_over_se = rms((r - upper(x$truth$r)) / se),
    negative_eigenvalues = sum(values < 0),
    smallest_eigenvalue = min(values)
  )
}

# Bend ------------------------------------------------------------------------

no_trace <- bend_control(trace = FALSE)

# errors are those of the correlations, because covariances in different units
# can't be compared
measure <- function(x, input, fit, bent) {
  r <- cov2cor(bent)
  before <- upper(cov2cor(input) - x$truth$r)
  after <- upper(r - x$truth$r)
  # variances relative to the truth, in the units of the input
  true_variances <- diag(x$truth$genetic) *
    diag(input) /
    diag(x$estimates$g)
  if (isTRUE(all.equal(diag(input), rep(1, x$truth$p)))) {
    true_variances <- rep(NA_real_, x$truth$p)
  }
  data.frame(
    id = x$id,
    converged = fit$converged,
    iterations = fit$iterations,
    error = rms(after) / rms(before),
    variance_error = rms(diag(bent) / true_variances - 1) /
      rms(diag(input) / true_variances - 1),
    max_change = max(abs(upper(r - cov2cor(input)))),
    max_variance_change = max(abs(diag(bent) / diag(input) - 1)),
    condition = if (fit$positive_definite) kappa_r(r) else NA_real_
  )
}

kappa_r <- function(r) {
  values <- eigenvalues(r)
  max(values) / min(values)
}

# warnings about convergence are recorded in `converged`
bend_quietly <- function(mat, method, type, weights = weights_none()) {
  suppressMessages(suppressWarnings(
    bend(mat, method, weights = weights, type = type, control = no_trace)
  ))
}

methods <- list(
  jorjani = method_jorjani,
  scaled_clip = method_scaled_clip,
  higham = method_higham
)
floors <- c(1e-5, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1)
orders <- c(0, 1, 2, 3, 4, 6)

# correlation matrices, over a range of floors
bend_correlations <- function(x) {
  r <- x$estimates$r
  by_se <- weights_hadamard(se = x$estimates$r_se)
  one <- function(name, method, eps, weights, weighted) {
    fit <- bend_quietly(r, method, "R", weights)
    cbind(
      matrix = "correlation",
      route = "direct",
      method = name,
      eps = eps,
      weighted = weighted,
      orders = NA,
      measure(x, r, fit, fit$result)
    )
  }
  rows <- list(
    one("schaeffer", method_schaeffer(), NA, weights_none(), FALSE),
    one("schaeffer", method_schaeffer(), NA, by_se, TRUE)
  )
  for (name in names(methods)) {
    for (eps in floors) {
      method <- methods[[name]](eps = eps)
      rows <- c(rows, list(one(name, method, eps, weights_none(), FALSE)))
      if (name != "higham" && eps >= 1e-4 && eps <= 3e-2) {
        rows <- c(rows, list(one(name, method, eps, by_se, TRUE)))
      }
    }
  }
  # this method has the standard errors itself
  for (eps in floors) {
    method <- method_weighted_nearest(x$estimates$r_se, eps = eps)
    rows <- c(
      rows,
      list(one("weighted_nearest", method, eps, weights_none(), TRUE))
    )
  }
  do.call(rbind, rows)
}

# covariance matrices with the default floors, over a range of units
bend_covariances <- function(x) {
  one <- function(k, route, name, weighted, bend_it) {
    units <- tcrossprod(10^(k * x$units / 2))
    g <- x$estimates$g * units
    fit <- bend_it(g, x$estimates$g_se * units)
    bent <- fit$result
    if (route == "correlation") {
      bent <- cor2cov(bent, diag(g))
    }
    cbind(
      matrix = "covariance",
      route = route,
      method = name,
      eps = NA,
      weighted = weighted,
      orders = k,
      measure(x, g, fit, bent)
    )
  }
  rows <- list()
  add <- function(...) rows[[length(rows) + 1L]] <<- one(...)
  fixed_diagonal <- weights_hadamard(
    multipliers = 1 - diag(x$truth$p),
    scale = FALSE
  )
  for (k in orders) {
    for (name in c(names(methods), "schaeffer")) {
      method <- c(methods, schaeffer = method_schaeffer)[[name]]()
      add(k, "direct", name, FALSE, \(g, se) bend_quietly(g, method, "V"))
    }
    add(k, "fixed diagonal", "jorjani", FALSE, function(g, se) {
      bend_quietly(g, method_jorjani(), "V", fixed_diagonal)
    })
    add(k, "correlation", "jorjani", FALSE, function(g, se) {
      bend_quietly(cov2cor(g), method_jorjani(), "R")
    })
    add(k, "direct", "weighted_nearest", TRUE, function(g, se) {
      bend_quietly(g, method_weighted_nearest(se), "V")
    })
    add(k, "fixed diagonal", "weighted_nearest", TRUE, function(g, se) {
      diag(se) <- 0
      bend_quietly(g, method_weighted_nearest(se), "V")
    })
    # these often run into `max_iter`, which takes most of the time, so only
    # the first matrices get them
    if (k %in% c(0, 2, 4) && x$id <= 40) {
      for (name in c("jorjani", "scaled_clip")) {
        method <- methods[[name]]()
        add(k, "direct", name, TRUE, function(g, se) {
          bend_quietly(g, method, "V", weights_hadamard(se = se))
        })
      }
    }
  }
  do.call(rbind, rows)
}

# Run -------------------------------------------------------------------------

started <- proc.time()[["elapsed"]]
simulated <- parallel::mclapply(
  seq_len(n_matrices),
  simulate,
  mc.cores = cores
)
bent <- parallel::mclapply(
  simulated,
  \(x) rbind(bend_correlations(x), bend_covariances(x)),
  mc.cores = cores,
  mc.preschedule = FALSE
)
failed <- !vapply(bent, is.data.frame, logical(1))
if (any(failed)) {
  stop(sum(failed), " matrices failed: ", bent[failed][[1]])
}
bent <- do.call(rbind, bent)

ways <- c("matrix", "route", "method", "eps", "weighted", "orders")
groups <- split(
  bent,
  do.call(paste, bent[ways]) |> (\(x) factor(x, unique(x)))()
)
results <- do.call(
  rbind,
  lapply(groups, function(x) {
    middle <- function(name) signif(median(x[[name]], na.rm = TRUE), 4)
    data.frame(
      x[1, ways],
      matrices = nrow(x),
      converged = signif(100 * mean(x$converged), 4),
      iterations = middle("iterations"),
      error = middle("error"),
      error_10 = signif(quantile(x$error, 0.1, names = FALSE), 4),
      error_90 = signif(quantile(x$error, 0.9, names = FALSE), 4),
      # above rounding error, which leaves kept values a little off
      worse = signif(100 * mean(x$error > 1 + 1e-9), 4),
      variance_error = middle("variance_error"),
      max_change = middle("max_change"),
      max_variance_change = middle("max_variance_change"),
      condition = middle("condition")
    )
  })
)

matrices <- do.call(rbind, lapply(simulated, describe))
matrices[] <- lapply(matrices, signif, 4)
write.csv(
  matrices,
  file.path(folder, "simulation-matrices.csv"),
  row.names = FALSE
)
write.csv(
  results,
  file.path(folder, "simulation-results.csv"),
  row.names = FALSE
)
cat(
  n_matrices,
  "matrices in",
  round(proc.time()[["elapsed"]] - started),
  "seconds\n"
)
