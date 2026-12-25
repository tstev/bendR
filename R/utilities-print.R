# Helpers for the print methods, so that they all look alike. No information
# depends on a colour alone, because knitr and log files leave colours out.

# layout ----------------------------------------------------------------------

# cli's semantic elements signal messages, but a print method should write to
# the standard output. The `cli_*()` helpers below are used inside `cat_cli()`
cat_cli <- function(expr) {
  cli::cat_line(cli::cli_format_method(expr))
}

# the status of a bend result or its summary
cli_status <- function(x) {
  status <- bend_status(x$converged, x$positive_definite, x$iterations)
  if (x$converged) {
    cli::cli_alert_success("{status}")
  } else {
    cli::cli_alert_danger("{.strong {status}}")
  }
}

# one line per element of the list `fields`, with its name as the label;
# elements that are NULL are left out. Unlike `cli_dl()`, it aligns the values
cli_fields <- function(fields) {
  fields <- fields[!vapply(fields, is.null, logical(1))]
  if (length(fields) > 0L) {
    labels <- cli::ansi_align(names(fields), max(nchar(names(fields))))
    cli::cli_verbatim(paste0("  ", labels, "  ", unlist(fields)))
  }
}

# the title of a section, after an empty line
cli_title <- function(title) {
  cli::cli_verbatim("")
  cli::cli_text(title)
}

# a hint, the only thing in grey: some terminal themes hardly show it
cli_note <- function(text, .envir = parent.frame()) {
  text <- cli::format_inline(text, .envir = .envir)
  cli::cli_verbatim(cli::col_grey("# ", text))
}

# a character matrix with row and column names, as a table
print_table <- function(table) {
  rownames(table) <- paste0("  ", rownames(table))
  print(noquote(table), right = TRUE)
}

# a matrix, or its first traits when it is wider than the console
print_matrix <- function(x, digits, ...) {
  shown <- seq_len(traits_that_fit(x, digits))
  print(x[shown, shown, drop = FALSE], digits = digits, ...)

  n_hidden <- nrow(x) - length(shown)
  if (n_hidden > 0L) {
    names <- if (!is.null(rownames(x))) {
      room <- getOption("width") - nchar("# 100 more traits: ")
      paste0(": ", collapse_names(rownames(x)[-shown], room))
    }
    cat_cli({
      cli_note("{n_hidden} more trait{?s}{names}")
      cli_note("{fn_link('as.matrix', 'bend')} gives the whole matrix")
    })
  }
}

# "CTFS, FSTC, ...", with as many names as fit
collapse_names <- function(names, width) {
  cli::ansi_collapse(
    names,
    sep2 = ", ",
    last = ", ",
    style = "head",
    width = max(width, 10L)
  )
}

# the number of columns that `print()` fits on one line, at least 1
traits_that_fit <- function(x, digits) {
  columns <- seq_len(ncol(x))
  row_labels <- rownames(x) %||% sprintf("[%d,]", columns)
  col_labels <- colnames(x) %||% sprintf("[,%d]", columns)

  values <- vapply(
    columns,
    \(j) max(nchar(format(x[, j], digits = digits))),
    integer(1)
  )
  widths <- pmax(values, nchar(col_labels, type = "width")) + 1L
  used <- max(nchar(row_labels, type = "width")) + cumsum(widths)
  max(1L, sum(used <= getOption("width")))
}

# numbers ---------------------------------------------------------------------

# each number in the notation that is easiest to read by itself: decimal from
# 0.0001 up to 100,000, and scientific outside that range
format_number <- function(x, digits) {
  format_one <- function(value) {
    if (is.na(value)) {
      return("NA")
    }
    size <- abs(value)
    # just below 0.0001 by rounding error counts as 0.0001
    if (size != 0 && (size < 1e-4 * (1 - 1e-8) || size >= 1e5)) {
      formatC(value, digits = digits - 1, format = "e")
    } else {
      format(value, digits = digits, scientific = FALSE)
    }
  }
  # round first, so that the notation follows the number that is shown
  vapply(signif(x, digits), format_one, character(1))
}

# a condition number is compared with a limit such as 1000, so it is written in
# full: as a whole number below 100,000, and with 3 significant digits above
format_condition <- function(x) {
  format_one <- function(value) {
    if (is.na(value)) {
      return("NA")
    }
    rounded <- if (value < 10) {
      round(value, 1)
    } else if (value < 1e5) {
      round(value)
    } else {
      signif(value, 3)
    }
    format_whole(rounded)
  }
  vapply(x, format_one, character(1))
}

# 10,000, whatever the decimal mark in `options(OutDec = )`
format_whole <- function(x) {
  format(x, big.mark = ",", decimal.mark = ".", scientific = FALSE, trim = TRUE)
}

format_correlation <- function(x, digits) {
  formatC(x, digits = digits, format = "f")
}

# a fraction as a percentage; `flag = "+"` shows the sign of an increase
format_percent <- function(x, digits, flag = "") {
  decimals <- max(1, digits - 2)
  format_one <- function(value) {
    if (value != 0 && round(abs(value), decimals) == 0) {
      # too small for the decimals, but not zero
      formatC(value, digits = 1, format = "g", flag = flag)
    } else {
      formatC(value, digits = decimals, format = "f", flag = flag)
    }
  }
  paste0(vapply(100 * x, format_one, character(1)), "%")
}

# "0.66 -> 0.124", with more digits when the two would look the same, and one
# number when nothing changed
format_change <- function(
  from,
  to,
  digits,
  format = format_number,
  arrow = change_arrow()
) {
  for (extra in 0:5) {
    values <- format(c(from, to), digits + extra)
    if (from == to || values[1] != values[2]) {
      break
    }
  }
  paste(unique(values), collapse = arrow)
}

# without UTF-8 cli's own arrow is ">", which reads as "greater than"
change_arrow <- function() {
  if (cli::is_utf8_output()) " \u2192 " else " -> "
}

# labels ----------------------------------------------------------------------

type_label <- function(type) {
  if (identical(type, "R")) "correlation" else "(co)variance"
}

matrix_label <- function(dim, type) {
  sprintf("%dx%d %s matrix", dim[1], dim[2], type_label(type))
}

# the names of rows or columns `i`, or their numbers without names
element_label <- function(names, i) {
  if (is.null(names)) i else names[i]
}

# a method's call as one line of code, `fn(...)` when it is long
call_label <- function(call, width = 50) {
  text <- paste(trimws(deparse(call, width.cutoff = 500L)), collapse = " ")
  if (nchar(text) <= width) {
    return(text)
  }
  fn <- if (is.call(call)) rlang::call_name(call)
  paste0(if (is.null(fn)) "<function>" else fn, "(...)")
}

# `call_label()` that opens the help page of the function when clicked. A
# method of the user has no help page in bendR, so it stays plain text
call_link <- function(call) {
  text <- call_label(call)
  fn <- if (rlang::is_call(call)) rlang::call_name(call)
  if (is.null(fn) || !fn %in% getNamespaceExports("bendR")) {
    return(text)
  }
  ns <- rlang::call_ns(call)
  if (!is.null(ns) && !identical(ns, "bendR")) {
    return(text)
  }
  help_link(text, fn)
}

# a function or a piece of code in a footer, with a link to its help page
fn_link <- function(fn, topic = fn) {
  help_link(cli::format_inline("{.fn {fn}}"), topic)
}

code_link <- function(code, topic) {
  help_link(cli::format_inline("{.code {code}}"), topic)
}

# `text` as a link to a help page of bendR, or as it is without support for
# such links: cli would then add the topic to the text
help_link <- function(text, topic) {
  if (!isTRUE(as.logical(cli::ansi_hyperlink_types()[["help"]]))) {
    return(text)
  }
  cli::format_inline("{.help [{text}](bendR::{topic})}")
}
