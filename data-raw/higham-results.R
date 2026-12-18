# Reference result from the Matrix package for the tests of method_higham().
#
# Prints the nearest correlation matrix to RG, by Matrix::nearPD(), as R code
# to paste into tests/testthat/helper-matrix-fixtures.R. nearPD() runs the
# same algorithm as method_higham() with a floor of 0 for the eigenvalues.
# Re-run only to deliberately refresh the fixture, and record the Matrix
# version below.
#
# Generated with Matrix 1.7.8.

load(file.path("data", "RG.rda"))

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

# The nearest correlation matrix, run until the iterates change by less than
# 1e-13, and without the final step that makes the result positive-definite
nearest <- Matrix::nearPD(
  RG,
  corr = TRUE,
  do2eigen = FALSE,
  conv.tol = 1e-13,
  maxit = 1000
)
print_fixture("nearpd_rg_result", unname(as.matrix(nearest$mat)))
