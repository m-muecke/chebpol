test_that("interpolants accept a point, a matrix, or a vector of several points", {
  grid <- list(c(0, 1, 2), c(0, 1))
  ml <- ipol(evalongrid(sum, grid = grid), grid = grid, method = "multilinear")
  m <- rbind(c(0.5, 1.5, 2), c(0.2, 0.4, 1))
  expect_equal(ml(c(0.5, 0.2)), 0.7)
  expect_equal(ml(m), colSums(m))
  expect_equal(ml(c(1L, 1L)), 2)
  expect_snapshot(out <- ml(c(m)))
  expect_equal(out, colSums(m))
  ml1 <- ipol(c(0, 2, 4), grid = list(c(0, 1, 2)), method = "multilinear")
  expect_equal(ml1(c(0.5, 1.5)), c(1, 3))
})

test_that("interpolants error when the input length does not fit the number of variables", {
  grid <- list(c(0, 1), c(0, 1), c(0, 1))
  ml <- ipol(evalongrid(sum, grid = grid), grid = grid, method = "multilinear")
  gen <- ipol(evalongrid(sum, grid = grid), grid = grid, method = "general")
  uni <- ipol(sum, dims = c(2, 2, 2), method = "uniform")
  expect_snapshot(error = TRUE, {
    ml(c(0.1, 0.2))
    gen(c(0.1, 0.2))
    gen(matrix(0, 2, 4))
    uni(matrix(0, 2, 4))
  })
})

test_that("interpolants error when the input is not numeric", {
  grid <- list(c(0, 1), c(0, 1))
  ml <- ipol(evalongrid(sum, grid = grid), grid = grid, method = "multilinear")
  expect_snapshot(error = TRUE, {
    ml(c("0.1", "0.2"))
    ml(data.frame(x = 0.1, y = 0.2))
    ml(list(0.1, 0.2))
    ml(factor(c(0, 1)))
  })
})

test_that("stopf() and warningf() format the message and report the calling function", {
  f <- function(x) stopf("`x` must be %d, not %s.", 1L, x)
  g <- function(x) warningf("`x` is %s.", x)
  h <- function(x) stopf("`x` is %s.", x, call = quote(other()))
  expect_snapshot(error = TRUE, {
    f("a")
    h("a")
  })
  expect_snapshot(g("a"))
})

test_that("as_double() converts integers and logicals and keeps their attributes", {
  expect_identical(as_double(matrix(1:4, 2)), matrix(c(1, 2, 3, 4), 2))
  expect_identical(as_double(c(TRUE, FALSE)), c(1, 0))
  expect_identical(as_double("a"), "a")
  expect_null(as_double(NULL))
})

test_that("as_knots() returns a double matrix with one knot per column", {
  expect_identical(as_knots(1:3), matrix(c(1, 2, 3), 1L))
  expect_identical(as_knots(array(c(0, 1))), matrix(c(0, 1), 1L))
  knots <- rbind(a = c(0L, 1L), b = c(2L, 3L))
  expect_identical(as_knots(knots), knots + 0)
  expect_null(as_knots(NULL))
})

test_that("crate() keeps only the named objects in the environment of a function", {
  a <- 1
  unused <- 2
  f <- crate(function(x) x + a, a)
  expect_equal(f(1), 2)
  expect_equal(ls(environment(f)), "a")
})
