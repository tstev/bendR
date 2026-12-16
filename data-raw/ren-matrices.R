# Create example matrices from Ren et al. (2024), Chinese Holstein cattle
#
# Table 2 (data-raw/ren-table2.csv, as published): 14 traits in four groups,
#   37,836 cows on 13 farms in Central China. Each cell is "estimate (SE)".
#   - diagonal: heritability from single-trait animal models (DMUAI),
#   - upper triangle: phenotypic correlations,
#   - lower triangle: genetic (additive) correlations,
#   both from two-trait animal models, one for each pair of traits.
# The values are kept as published. The SEs are rounded to two decimals, so
# some are 0.00; `weights_hadamard(se = )` keeps those elements fixed.
# Table 1 gives the names and units of the traits.

raw <- read.csv(
  "data-raw/ren-table2.csv",
  check.names = FALSE,
  row.names = 1,
  colClasses = "character"
)
raw <- as.matrix(raw)

estimate <- \(x) as.numeric(sub(" \\(.*", "", x))
std_error <- \(x) as.numeric(sub(".*\\((.*)\\)", "\\1", x))

est <- apply(raw, 2, estimate)
se <- apply(raw, 2, std_error)

stopifnot(identical(
  rownames(raw),
  c(
    "MAS",
    "MET",
    "KET",
    "305-d MY",
    "305-d PY",
    "305-d FY",
    "ASCS",
    "ADSCC",
    "APROPER",
    "AFATPER",
    "CTFS",
    "FSTC",
    "NUMS",
    "CI"
  )
))

# syntactic names: "305-d MY" becomes "MY305"
traits <- c(
  "MAS",
  "MET",
  "KET",
  "MY305",
  "PY305",
  "FY305",
  "ASCS",
  "ADSCC",
  "APROPER",
  "AFATPER",
  "CTFS",
  "FSTC",
  "NUMS",
  "CI"
)
dimnames(est) <- dimnames(se) <- list(traits, traits)

# a symmetric matrix from one triangle of `x`, with `diagonal` on the diagonal
symmetric_from <- function(x, triangle, diagonal) {
  keep <- triangle(x)
  out <- matrix(0, nrow(x), ncol(x), dimnames = dimnames(x))
  out[keep] <- x[keep]
  out <- out + t(out)
  diag(out) <- diagonal
  out
}

RG <- symmetric_from(est, lower.tri, 1)
RG_SE <- symmetric_from(se, lower.tri, 0)
RP <- symmetric_from(est, upper.tri, 1)
RP_SE <- symmetric_from(se, upper.tri, 0)

# Table 1
ren_traits <- data.frame(
  trait = traits,
  name = c(
    "Mastitis",
    "Endometritis",
    "Ketosis",
    "305-d milk yield",
    "305-d protein yield",
    "305-d fat yield",
    "Average somatic cell score in lactation",
    "Average differential somatic cell count in lactation",
    "Average protein percentage in lactation",
    "Average fat percentage in lactation",
    "Interval from calving to first service",
    "Interval from first service to conception",
    "Number of services",
    "Calving interval"
  ),
  group = c(
    rep("disease", 3),
    rep("milk production", 3),
    rep("milk quality", 4),
    rep("reproduction", 4)
  ),
  unit = c(
    NA,
    NA,
    NA,
    "kg",
    "kg",
    "kg",
    NA,
    "%",
    "%",
    "%",
    "d",
    "d",
    NA,
    "d"
  ),
  heritability = unname(diag(est)),
  heritability_SE = unname(diag(se))
)

stopifnot(
  isSymmetric(RG),
  isSymmetric(RG_SE),
  isSymmetric(RP),
  isSymmetric(RP_SE),
  !anyNA(RG),
  !anyNA(RG_SE),
  !anyNA(RP),
  !anyNA(RP_SE),
  all(RG_SE >= 0),
  all(RP_SE >= 0)
)

usethis::use_data(RG, RG_SE, RP, RP_SE, ren_traits, overwrite = TRUE)
