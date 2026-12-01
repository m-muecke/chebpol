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

test_that("crate() keeps only the named objects in the environment of a function", {
  a <- 1
  unused <- 2
  f <- crate(function(x) x + a, a)
  expect_equal(f(1), 2)
  expect_equal(ls(environment(f)), "a")
})
