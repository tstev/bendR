# Running the bends of bend_sensitivity(), in parallel when there are workers

# bend `mat` once per job, on the workers of mirai when there are any
run_bends <- function(jobs, mat, type, call) {
  args <- list(mat = mat, type = type)
  if (parallel_ready()) {
    fits <- parallel_map(jobs, bend_job, args)
  } else {
    fits <- lapply(jobs, bend_job, mat = mat, type = type)
  }

  failed <- vapply(fits, inherits, logical(1), "bend_job_error")
  if (any(failed)) {
    first <- which(failed)[1L]
    cli::cli_abort(
      c(
        "Can't bend {sum(failed)} of the {length(jobs)} combination{?s}.",
        "x" = "Bend {first} failed: {fits[[first]]$message}",
        "i" = if (parallel_ready()) {
          "The workers of mirai need bendR installed, in a library they can see."
        }
      ),
      call = call
    )
  }
  fits
}

# one bend of a job, keeping only what the comparison needs. Errors are
# returned, not signaled, so that they come back from a worker too.
bend_job <- function(job, mat, type) {
  tryCatch(
    withCallingHandlers(
      {
        fit <- bend(
          mat,
          method = job$method,
          weights = job$weights,
          fill = job$fill,
          type = type,
          # the trace of many bends takes time and memory
          control = replace(job$control, "trace", FALSE)
        )
        list(
          fit = fit,
          # a matrix that needed no bending wasn't affected by fixed elements
          n_fixed = if (fit$iterations > 0L) count_missing(fit$fixed) else 0L
        )
      },
      # reported once for all bends, by the caller
      bendR_message_filled = \(cnd) invokeRestart("muffleMessage"),
      bendR_message_fixed = \(cnd) invokeRestart("muffleMessage"),
      bendR_warning_not_converged = \(cnd) invokeRestart("muffleWarning"),
      bendR_warning_out_of_range = \(cnd) invokeRestart("muffleWarning")
    ),
    error = function(cnd) {
      structure(
        list(message = conditionMessage(cnd)),
        class = "bend_job_error"
      )
    }
  )
}

# mirai is optional: wrapped so that the tests can stand in for it
parallel_ready <- function() {
  rlang::is_installed("mirai") && mirai::daemons_set()
}

parallel_map <- function(x, f, args) {
  # a method of your own may call bendR's functions by their bare name; attach
  # the package on the worker, so that they resolve there too
  out <- mirai::mirai_map(
    x,
    function(job, f, args) {
      library("bendR")
      do.call(f, c(list(job), args))
    },
    .args = list(f = f, args = args)
  )[]
  lapply(out, function(value) {
    if (mirai::is_error_value(value)) {
      structure(list(message = as.character(value)), class = "bend_job_error")
    } else {
      value
    }
  })
}
