# standard errors for `RG` without zeros, which would fix elements
rg_se <- function() {
  se <- pmax(RG_SE, 0.005)
  diag(se) <- 0
  se
}
