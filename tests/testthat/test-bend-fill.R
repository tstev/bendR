test_that("the fill function is checked when a fill method is created", {
  expect_snapshot(error = TRUE, {
    new_fill_method(fill = 1)
    new_fill_method(fill = \(x) x)
    new_fill_method(fill = \(mat, type) mat)
  })
})

test_that("fill methods store the call that created them", {
  expect_equal(fill_zero()$call, quote(fill_zero()))
  expect_equal(fill_none()$call, quote(fill_none()))
  expect_equal(fill_mean(groups = 1:5)$call, quote(fill_mean(groups = 1:5)))

  top <- new_fill_method(fill = \(mat) mat, call = NULL)
  expect_equal(rlang::call_name(top$call), "new_fill_method")
})

test_that("fill() gets a correlation matrix and the missing elements", {
  seen <- NULL
  spy <- new_fill_method(
    fill = function(mat, missing) {
      seen <<- list(mat = mat, missing = missing)
      mat[missing] <- 0
      mat
    }
  )
  gaps <- with_gaps(V)
  dimnames(gaps) <- list(letters[1:5], letters[1:5])
  fill_missing(gaps, fill = spy)

  expect_equal(seen$mat[!seen$missing], unname(cov2cor(V))[!seen$missing])
  expect_equal(seen$missing, is.na(gaps))
  expect_equal(which(is.na(seen$mat)), which(is.na(gaps)))
  expect_equal(dimnames(seen$mat), dimnames(gaps))
})

test_that("a (co)variance matrix is filled on the correlation scale", {
  gaps <- with_gaps(V)
  filled <- fill_missing(gaps, fill = fill_value(0.5))

  expect_equal(filled[1, 3], 0.5 * sqrt(V[1, 1] * V[3, 3]))
  expect_equal(filled[3, 1], filled[1, 3])
  expect_equal(filled[!is.na(gaps)], V[!is.na(gaps)])
})

test_that("the default, fill_none(), doesn't accept missing elements", {
  expect_snapshot(error = TRUE, {
    bend(with_gaps(V), method_jorjani())
    fill_missing(with_gaps(V), fill = fill_none())
  })
})

test_that("the pattern of missing elements is checked", {
  one_sided <- V
  one_sided[3, 1] <- NA
  diagonal <- V
  diagonal[2, 2] <- NA
  not_positive <- with_gaps(V)
  not_positive[2, 2] <- 0

  expect_snapshot(error = TRUE, {
    bend(one_sided, method_jorjani(), fill = fill_zero())
    bend(diagonal, method_jorjani(), fill = fill_zero())
    bend(not_positive, method_jorjani(), fill = fill_zero())
  })
})

test_that("the result of fill() is checked", {
  gaps <- with_gaps(V)
  expect_snapshot(error = TRUE, {
    bend(gaps, method_jorjani(), fill = fill_returning(\(mat) mat))
    bend(gaps, method_jorjani(), fill = fill_returning(\(mat) "a"))
    bend(gaps, method_jorjani(), fill = fill_returning(\(mat) mat[-1, -1]))
    bend(
      gaps,
      method_jorjani(),
      fill = fill_returning(\(mat) replace(mat, TRUE, 0.5))
    )
    bend(
      gaps,
      method_jorjani(),
      fill = fill_returning(\(mat) replace(mat, c(2, 3, 11), 0))
    )
    bend(
      gaps,
      method_jorjani(),
      fill = fill_returning(\(mat) replace(mat, is.na(mat), 2))
    )
    bend(
      gaps,
      method_jorjani(),
      fill = fill_returning(\(mat) replace(mat, is.na(mat), Inf))
    )
    bend(
      gaps,
      method_jorjani(),
      fill = fill_returning(\(mat) replace(mat, is.na(mat), 0:1))
    )
    bend(
      gaps,
      method_jorjani(),
      fill = fill_returning(\(mat) stop("Not today."))
    )
  })
})

test_that("a matrix without missing elements isn't filled", {
  never <- fill_returning(\(mat) stop("Not called."))
  fit <- bend(V, method_jorjani(), fill = never, control = no_trace)

  expect_null(fit$missing)
  expect_null(fit$filled)
  expect_equal(fit$fill, quote(fill_returning(\(mat) stop("Not called."))))
  expect_equal(fit$result, bend(V, method_jorjani(), control = no_trace)$result)
})

test_that("bend() says that it filled, with a classed message", {
  withr::local_options(rlib_message_verbosity = "default")

  expect_snapshot({
    fit <- bend(with_gaps(V), method_jorjani(), fill = fill_zero())
    fit <- bend(
      with_gaps(V, rbind(c(1, 3), c(2, 5))),
      method_jorjani(),
      fill = fill_zero()
    )
  })
  expect_message(
    bend(with_gaps(V), method_jorjani(), fill = fill_zero()),
    class = "bendR_message_filled"
  )
})
