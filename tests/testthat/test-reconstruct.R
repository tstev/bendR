test_that("reconstruct() checks its input", {
  eig <- eigen(V, symmetric = TRUE)
  expect_equal(reconstruct(eig, eig$values), V, ignore_attr = TRUE)

  expect_snapshot(error = TRUE, cnd_class = TRUE, {
    reconstruct(list(values = 1, vectors = diag(1)), 1)
    reconstruct(eig, 1:3)
    reconstruct(eig, c(1, 2, NA, 4, 5))
    reconstruct(eig, letters[1:5])
  })
})
