# Reference results from the mbend package for the tests.
#
# Prints the matrices bent by mbend::bend() for the Jorjani et al. (2003)
# example, as R code to paste into tests/testthat/helper-matrix-fixtures.R.
# Re-run only to deliberately refresh the fixtures, and record the mbend
# version below.
#
# Generated with mbend 1.3.1.

load(file.path("data", "V.rda"))
load(file.path("data", "W.rda"))

print_fixture <- function(name, mat) {
  values <- formatC(t(mat), digits = 12, format = "g", flag = " ")
  rows <- apply(values, 2, paste, collapse = ", ")

  cat(
    sprintf("%s <- function() {\n", name),
    sprintf(
      "  matrix(\n    nrow = %d,\n    ncol = %d,\n",
      nrow(mat),
      ncol(mat)
    ),
    "    # fmt: skip\n    data = c(\n",
    paste0("      ", rows, collapse = ",\n"),
    "\n    ),\n    byrow = TRUE\n  )\n}\n\n",
    sep = ""
  )
}

# Weighted bending with the number of records as weights (1 / n, scaled)
weighted <- suppressMessages(mbend::bend(V, W, reciprocal = TRUE))
print_fixture("mbend_weighted_result", weighted$bent)

# Unweighted bending
unweighted <- suppressMessages(mbend::bend(V))
print_fixture("mbend_unweighted_result", unweighted$bent)
