test_that("evalongrid() evaluates scalar and vector valued functions", {
  dims <- c(8, 7, 6)
  f <- function(x) exp(-sum(x^2))
  g <- function(x) c(sum(x), prod(x), exp(-sum(x^2)))
  expect_equal(dim(evalongrid(f, dims)), dims)
  expect_equal(dim(evalongrid(g, dims)), c(3, dims))
})

test_that("evalongrid() evaluates on a supplied grid", {
  grid <- list(c(0, 1), c(0, 2, 4))
  expect_equal(evalongrid(sum, grid = grid), outer(grid[[1]], grid[[2]], `+`), ignore_attr = TRUE)
})

test_that("evalongrid() stores vector results in grid order across singleton axes", {
  grid <- list(c(2, 1), 7, c(-1, 3, 5), c(10, 20))
  expected <- array(grid_points(grid), dim = c(length(grid), lengths(grid)))
  expect_equal(evalongrid(identity, grid = grid), expected)
})

test_that("evalongrid() accepts functions returning integer or logical values", {
  expect_equal(evalongrid(\(x) 1L, 4), array(1, 4))
  expect_equal(evalongrid(\(x) x > 0, 3), array(c(1, 0, 0), 3))
  expect_identical(evalongrid(\(x) rep(1L, ncol(x)), 4, vectorized = TRUE), array(1, 4))
  expect_identical(evalongrid(\(x) x[1, ] > 0, 3, vectorized = TRUE), array(c(1, 0, 0), 3))
})

test_that("evalongrid() with vectorized = TRUE gives the same array as one call per point", {
  grid <- list(x = c(0, 1, 3), y = c(2, 5))
  expect_identical(evalongrid(\(x) x[1, ] * x[2, ], grid = grid, vectorized = TRUE), evalongrid(prod, grid = grid))
  expect_identical(
    evalongrid(\(x) rbind(colSums(x), x[1, ]), grid = grid, vectorized = TRUE),
    evalongrid(\(x) c(sum(x), x[1]), grid = grid)
  )
  expect_identical(evalongrid(\(x) x^2, 4, vectorized = TRUE), evalongrid(\(x) x^2, 4))
  expect_identical(
    evalongrid(\(x, a) a * colSums(x), c(3, 2), a = 2, vectorized = TRUE),
    evalongrid(\(x) 2 * sum(x), c(3, 2))
  )
})

test_that("evalongrid() with vectorized = TRUE errors when the function value is not usable", {
  expect_snapshot(error = TRUE, {
    evalongrid(sum, c(3, 4), vectorized = TRUE)
    evalongrid(\(x) t(x), c(3, 4), vectorized = TRUE)
    evalongrid(\(x) "a", 3, vectorized = TRUE)
    evalongrid(colSums, dims = c(2, 0), vectorized = TRUE)
    evalongrid(sum, 3, vectorized = NA)
  })
})

test_that("evalongrid() errors when the function value is not usable", {
  calls <- 0
  growing <- function(x) {
    calls <<- calls + 1
    if (calls > 2) c(1, 2) else 1
  }
  expect_snapshot(error = TRUE, {
    evalongrid(\(x) "a", 3)
    evalongrid(growing, 4)
  })
})

test_that("evalongrid() errors on an empty grid dimension", {
  expect_snapshot(error = TRUE, {
    evalongrid(sum, grid = list(numeric(0), 1:3))
    evalongrid(sum, dims = c(2, 0))
    evalongrid(sum, grid = list())
    evalongrid(sum, dims = integer(0))
  })
})

test_that("evalongrid() errors on a grid that is not numeric", {
  expect_snapshot(error = TRUE, {
    evalongrid(sum, grid = list(0:1, c("a", "b")))
    evalongrid(colSums, grid = "a", vectorized = TRUE)
  })
})

test_that("evalongrid() errors on a grid with too many points", {
  axis <- seq_len(65536)
  expect_snapshot(error = TRUE, {
    evalongrid(sum, grid = list(axis, axis, axis, axis))
    evalongrid(\(x) numeric(8), grid = rep(list(axis[1:1024]), 5))
  })
})

test_that("evalongrid() accepts an integer grid", {
  f <- function(x) sum(x^2)
  expect_equal(evalongrid(f, grid = list(0:4, 0:3)), evalongrid(f, grid = list(seq(0, 4), seq(0, 3))))
})

test_that("evalongrid() calls the function once at each grid point", {
  calls <- 0
  f <- function(x) {
    calls <<- calls + 1
    calls
  }
  expect_equal(evalongrid(f, grid = list(1:3, 1:2)), matrix(1:6, 3L))
  expect_equal(calls, 6)
})

test_that("evalongrid() visits every point when the callback returns no values", {
  calls <- 0L
  f <- function(x) {
    calls <<- calls + 1L
    numeric()
  }
  expect_equal(evalongrid(f, grid = list(1:3, 1:2)), array(numeric(), c(0L, 3L, 2L)))
  expect_identical(calls, 6L)
})

test_that("evalongrid() does not overwrite an argument that the function kept", {
  seen <- list()
  f <- function(x) {
    seen[[length(seen) + 1L]] <<- x
    sum(x)
  }
  evalongrid(f, grid = list(1:3, 1:2))
  expect_equal(seen, list(c(1, 1), c(2, 1), c(3, 1), c(1, 2), c(2, 2), c(3, 2)))
})
