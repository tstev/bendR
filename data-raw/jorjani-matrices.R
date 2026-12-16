# Create example matrices from Jorjani et al. (2003)

# 5x5 covariance matrix (Matrix [1], upper triangle and diagonal)
V <- matrix(
  nrow = 5,
  ncol = 5,
  # fmt: skip
  data = c(
    100,  95,  80,  40,  40,
     95, 100,  95,  80,  40,
     80,  95, 100,  95,  80,
     40,  80,  95, 100,  95,
     40,  40,  80,  95, 100
  ),
  byrow = TRUE
)

# Number of animals used to estimate each element of V (Matrix [2]). The paper
# weights by its reciprocal, "as an approximation to the reliability of
# estimates": `weights_hadamard(n = W)`.
W <- matrix(
  nrow = 5,
  ncol = 5,
  # fmt: skip
  data = c(
    1000,  500,   20,   50,  200,
     500, 1000,  500,    5,   50,
      20,  500, 1000,   20,   20,
      50,    5,   20, 1000,  200,
     200,   50,   20,  200, 1000
  ),
  byrow = TRUE
)

usethis::use_data(V, W, overwrite = TRUE)
