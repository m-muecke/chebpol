test_that("is_number() accepts a single finite number", {
  expect_all_true(vapply(list(1, 2L, -0.5), is_number, logical(1L)))
  expect_all_false(vapply(list(NA_real_, Inf, c(1, 2), "1", NULL, TRUE), is_number, logical(1L)))
})

test_that("is_whole() accepts whole numbers", {
  expect_all_true(vapply(list(0, c(1, 2), 3L, -1, integer(0)), is_whole, logical(1L)))
  expect_all_false(vapply(list(2.5, 2 + 1e-9, NA, Inf, "1", NULL), is_whole, logical(1L)))
})

test_that("obj_type() describes atomic vectors by type and shape and other objects by class", {
  expect_identical(obj_type("a"), "a character vector")
  expect_identical(obj_type(matrix("a")), "a character matrix")
  expect_identical(obj_type(array("a", c(1, 1, 1))), "a character array")
  expect_identical(obj_type(list(1)), "a list")
  expect_identical(obj_type(factor("a")), "a factor")
  expect_identical(obj_type(1L), "an integer vector")
  expect_identical(obj_type(NULL), "`NULL`")
})

test_that("assert_flag() and assert_numeric() return their input invisibly and name the argument in the error", {
  expect_identical(expect_invisible(assert_flag(TRUE)), TRUE)
  expect_identical(expect_invisible(assert_numeric(1:3)), 1:3)
  expect_identical(assert_numeric(c(TRUE, FALSE)), c(TRUE, FALSE))
  f <- function(dct) assert_flag(dct)
  g <- function(coef) assert_numeric(coef, what = "vector or array")
  expect_snapshot(error = TRUE, {
    f(NA)
    f(c(TRUE, FALSE))
    f(1)
    g("a")
    g(list(1))
    assert_numeric(NULL, var_name = "x")
  })
})

test_that("assert_length() returns its input invisibly and names the argument in the error", {
  expect_identical(expect_invisible(assert_length(1:6, 6, what = "grid point")), 1:6)
  f <- function(val) assert_length(val, 4, what = "knot")
  g <- function(val) assert_length(val, 4, what = "knot", var_name = "values")
  h <- function(val) assert_length(val, 8e9, what = "grid point")
  expect_snapshot(error = TRUE, {
    f(1:6)
    g(1:6)
    h(1:6)
  })
})

test_that("as_grid() returns a list of double vectors, one per dimension", {
  expect_identical(as_grid(1:3), list(c(1, 2, 3)))
  expect_identical(as_grid(list(x = 0:1, y = c(TRUE, FALSE))), list(x = c(0, 1), y = c(1, 0)))
  expect_null(as_grid(NULL))
})

test_that("ipol() checks the grid of the grid methods", {
  expect_snapshot(error = TRUE, {
    ipol(sum, method = "fh")
    ipol(sum, grid = list(1), method = "multilinear")
    ipol(sum, grid = list(numeric()), method = "fh")
    ipol(sum, grid = c(0, 2, 1), method = "general")
  })
})

test_that("assert_grid() returns the grid invisibly", {
  grid <- list(c(0, 1), c(2, 1))
  expect_identical(expect_invisible(assert_grid(grid, "fh")), grid)
})

test_that("sort_grid() sorts a grid that may be sorted and errors otherwise", {
  grid <- list(c(0, 1, 2), c(3, 2, 1))
  expect_identical(sort_grid(grid[1L], "multilinear", sortable = FALSE), grid[1L])
  expect_identical(sort_grid(grid, "multilinear", sortable = TRUE), list(c(0, 1, 2), c(1, 2, 3)))
  f <- function(grid) sort_grid(grid, "multilinear", sortable = FALSE)
  expect_snapshot(f(grid), error = TRUE)
})

test_that("as_knots() returns a double matrix with one knot per column", {
  expect_identical(as_knots(1:3), matrix(c(1, 2, 3), 1L))
  expect_identical(as_knots(array(c(0, 1))), matrix(c(0, 1), 1L))
  knots <- rbind(a = c(0L, 1L), b = c(2L, 3L))
  expect_identical(as_knots(knots), knots + 0)
  expect_null(as_knots(NULL))
})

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
