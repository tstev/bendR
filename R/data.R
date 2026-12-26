#' Illustrative covariance and weight matrices
#'
#' The small example that \insertCite{jorjani2003;textual}{bendR} use to
#' illustrate weighted bending, with a covariance matrix that is not
#' positive-definite (`V`, their Matrix \[1\]) and the number of animals used
#' to estimate each element (`W`, their Matrix \[2\]). They weight by the
#' reciprocal of the number of animals, which is what
#' `weights_hadamard(n = W)` does, and the result reproduces their Matrix
#' \[4\]. For a published matrix estimated from data, see [matrices_ren].
#'
#' @format NULL
#'
#' @source
#' \insertRef{jorjani2003}{bendR}
#'
#' @examples
#' V
#' is_pd(V)
#' W
#'
#' @family example data
#'
#' @name matrices_jorjani
NULL

#' @rdname matrices_jorjani
#' @format `V` is a 5x5 covariance matrix for five traits. It is not
#'   positive-definite.
"V"

#' @rdname matrices_jorjani
#' @format `W` is a 5x5 matrix with the number of animals used to estimate
#'   each element of `V`. Pass it as `weights_hadamard(n = W)`.
"W"

#' Genetic and phenotypic correlations of Chinese Holstein cows
#'
#' Genetic and phenotypic correlation matrices that are not positive-definite,
#' with the standard error of each correlation, for 14 disease, milk
#' production, milk quality and reproduction traits of 37,836 Chinese Holstein
#' cows on 13 farms, from \insertCite{ren2024;textual}{bendR}. Each
#' correlation was estimated in a separate two-trait animal model, which is
#' why the matrices aren't positive-definite.
#'
#' The values are as published in Table 2 of the paper. Its standard errors
#' are rounded to two decimals, so some are 0.00. With `weights_hadamard(se =
#' RG_SE)`, an element with a standard error of 0 keeps its value, and one of
#' 0.01 can have a true standard error between 0.005 and 0.015. See the section
#' "Standard errors of 0" in [weights_hadamard()].
#'
#' Most of the problems of `RG` involve the calving interval (`CI`). It is the
#' sum of the intervals from calving to first service (`CTFS`) and from first
#' service to conception (`FSTC`) and the gestation length, which varies
#' little, so its correlations are tied to those of `CTFS` and `FSTC`.
#'
#' @format NULL
#'
#' @source
#' \insertRef{ren2024}{bendR}
#'
#' The article is published under the
#' [Creative Commons Attribution 4.0 licence](https://creativecommons.org/licenses/by/4.0/).
#' The estimates and standard errors in its Table 2 were split into separate
#' matrices, and the values were not changed.
#'
#' @examples
#' is_pd(RG)
#' ren_traits[, c("trait", "name", "heritability")]
#'
#' # Weighted bending moves the less precise correlations of `CI` the most
#' fit <- bend(
#'   RG,
#'   method = method_jorjani(),
#'   weights = weights_hadamard(se = RG_SE),
#'   type = "R"
#' )
#' fit$iterations
#' round(as.matrix(fit)["CI", ] - RG["CI", ], 2)
#'
#' @family example data
#'
#' @name matrices_ren
NULL

#' @rdname matrices_ren
#' @format `RG` is a 14x14 genetic correlation matrix. It is not
#'   positive-definite.
"RG"

#' @rdname matrices_ren
#' @format `RG_SE` is a 14x14 matrix with the standard error of each element of
#'   `RG`, and zeros on the diagonal.
"RG_SE"

#' @rdname matrices_ren
#' @format `RP` is a 14x14 phenotypic correlation matrix. It is not
#'   positive-definite.
"RP"

#' @rdname matrices_ren
#' @format `RP_SE` is a 14x14 matrix with the standard error of each element of
#'   `RP`, and zeros on the diagonal. 30 of its 91 off-diagonal standard errors
#'   are 0.00.
"RP_SE"

#' @rdname matrices_ren
#' @format `ren_traits` is a data frame with one row per trait and the columns
#'   `trait` (the row and column names of the matrices), `name`, `group`
#'   (disease, milk production, milk quality or reproduction), `unit` (`NA`
#'   for binary traits, scores and counts), `heritability` and
#'   `heritability_SE`.
"ren_traits"
