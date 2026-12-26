test_that("Floater-Hormann interpolation approximates a smooth function", {
  withr::local_seed(42)
  f <- function(x) sum(log(1 + x^2))
  grid <- list(seq(-1, 1, length.out = 50), seq(-1, 1, length.out = 30)^3L, chebknots(20)[[1]])
  fh <- ipol(f, grid = grid, method = "fh", k = c(3, 4, 4))
  x <- matrix(runif(300), 3)
  expect_equal(fh(x), apply(x, 2, f), tolerance = 1e-3)
  expect_equal(fh(x, threads = 2), fh(x))
})

test_that("Floater-Hormann interpolation is continuous at the grid points", {
  f <- function(x) sum(log(1 + x^2))
  grid <- list(seq(-1, 1, length.out = 50), seq(-1, 1, length.out = 30)^3L, chebknots(20)[[1]])
  fh <- ipol(f, grid = grid, method = "fh", k = c(3, 4, 4))
  p <- vapply(grid, \(x) x[4], numeric(1L))
  expect_equal(fh(p), f(p))
  expect_equal(fh(p + 1e-9), f(p), tolerance = 1e-7)
})

test_that("Floater-Hormann interpolation in several dimensions composes the one-dimensional interpolations", {
  withr::local_seed(42)
  grid <- list(
    seq(0, 1, length.out = 6),
    seq(0, 2, length.out = 3)^2,
    seq(-1, 1, length.out = 5),
    seq(0, 1, length.out = 4)
  )
  val <- array(rnorm(6 * 3 * 5 * 4), c(6, 3, 5, 4))
  fh <- ipol(val, grid = grid, method = "fh", k = 2)
  fh1 <- function(v, axis, x) ipol(v, grid = list(axis), method = "fh", k = 2)(x)
  composed <- function(x) {
    v <- apply(val, 2:4, fh1, grid[[1]], x[1])
    v <- apply(v, 2:3, fh1, grid[[2]], x[2])
    v <- apply(v, 2, fh1, grid[[3]], x[3])
    fh1(v, grid[[4]], x[4])
  }
  x <- matrix(runif(48), 4)
  # on a knot in some of the dimensions
  x[1, 1] <- grid[[1]][2]
  x[2, 2] <- grid[[2]][3]
  x[3, 3] <- grid[[3]][4]
  x[3, 4] <- grid[[3]][1]
  x[4, 5] <- grid[[4]][4]
  x[3:4, 6] <- c(grid[[3]][2], grid[[4]][1])
  x[, 7] <- c(grid[[1]][6], grid[[2]][2], grid[[3]][5], grid[[4]][3])
  # on a knot in the first dimension and one other
  x[c(1, 2), 8] <- c(grid[[1]][1], grid[[2]][1])
  x[c(1, 3), 9] <- c(grid[[1]][4], grid[[3]][3])
  x[c(1, 4), 10] <- c(grid[[1]][6], grid[[4]][2])
  expect_equal(fh(x), apply(x, 2, composed))
  expect_equal(fh(x, threads = 2), fh(x))
  expect_equal(fh(c(0.5, NA, 0, 0.5)), NA_real_)
})

test_that("Floater-Hormann interpolation in several dimensions handles a decreasing grid", {
  withr::local_seed(42)
  grid <- list(seq(0, 1, length.out = 6), seq(-1, 1, length.out = 5))
  val <- array(rnorm(30), c(6, 5))
  val[2, 3] <- -0
  fh <- ipol(val, grid = grid, method = "fh")
  reversed <- ipol(val[6:1, ], grid = list(rev(grid[[1]]), grid[[2]]), method = "fh")
  x <- rbind(c(runif(5), grid[[1]][2], 0.3), c(runif(5), grid[[2]][3], grid[[2]][3]))
  expect_equal(reversed(x), fh(x))
  expect_identical(1 / reversed(x[, 6]), -Inf)
})

test_that("Floater-Hormann interpolation is constant along a dimension with a single grid point", {
  withr::local_seed(42)
  grid <- list(seq(0, 1, length.out = 6), 0.5, seq(0, 1, length.out = 4))
  val <- array(rnorm(24), c(6, 1, 4))
  fh <- ipol(val, grid = grid, method = "fh", k = c(2, 0, 2))
  fh2 <- ipol(val[, 1, ], grid = grid[-2], method = "fh", k = 2)
  x <- matrix(runif(30), 3)
  expect_equal(fh(x), fh2(x[-2, ]))
})

test_that("Floater-Hormann interpolation does not depend on the scale of the grid", {
  f <- function(x) sin(3 * x)
  grid <- seq(0, 1, length.out = 9)
  x <- seq(0, 1, length.out = 101)
  expected <- ipol(f, grid = list(grid), method = "fh")(x)
  for (scale in c(1e-100, 1e-14, 1e-7, 1e5, 1e14, 1e100)) {
    stretched <- ipol(\(x) f(x / scale), grid = list(grid * scale), method = "fh")
    expect_equal(stretched(x * scale), expected)
  }
})

test_that("Floater-Hormann interpolation distinguishes nearby knots on uneven grids", {
  grid <- c(0, 1, 1e15)
  for (axis in list(grid, rev(grid))) {
    fh <- ipol(axis, grid = axis, method = "fh")
    expect_identical(fh(axis), axis)
    expect_equal(fh(c(0.25, 0.75)), c(0.25, 0.75))
  }
})

test_that("Floater-Hormann interpolation only returns the value at a grid point for a point exactly on it", {
  step <- .Machine$double.eps
  fh <- ipol(c(-1, 0, 1) / step, grid = c(0, 1, 2), method = "fh")
  expect_equal(fh(c(1, 1 + step)), c(0, 1))
})

test_that("Floater-Hormann interpolation is finite at the smallest distances from a grid point", {
  fh <- ipol(c(7, 1, 4, 9, 16), grid = list(0:4), method = "fh", k = 2)
  expect_equal(fh(c(4.9e-324, 1e-310, -1e-310)), c(7, 7, 7))
  fh2 <- ipol(\(x) 7 + sum(x), grid = list(0:4, 0:4), method = "fh", k = 2)
  expect_equal(fh2(cbind(c(1e-310, 2), c(3, -1e-310), c(1e-310, 1e-310))), c(9, 10, 7))
  fh3 <- ipol(5, grid = 0, method = "fh", k = 0)
  expect_equal(fh3(c(4.9e-324, -1e-310, 0.3)), c(5, 5, 5))
  fh4 <- ipol(c(3, 4, 5), grid = c(0, 1e-300, 1), method = "fh", k = 0)
  expect_equal(fh4(c(1e-310, -5e-321)), c(3, 3))
})

test_that("Floater-Hormann interpolation does not overflow next to a grid point with large values", {
  fh <- ipol(c(1e10, 2e10, 3e10), grid = c(0, 1, 2), method = "fh")
  expect_equal(fh(1e-300), 1e10)
  fh <- ipol(c(1e300, -1e300, 1e300), grid = c(0, 1, 2), method = "fh")
  expect_equal(fh(1 + 3e-15), -1e300)
})

test_that("Floater-Hormann interpolation handles a grid whose extent exceeds the largest double", {
  fh <- ipol(c(1, 2, 3, 4), grid = c(-1.5e308, -1, 1, 1.5e308), method = "fh", k = 1)
  expect_equal(fh(c(0, 2, 5, -7)), c(2.5, 3.5, 5, -1))
})

test_that("Floater-Hormann interpolation forwards extra arguments to the function", {
  f <- function(x, a) a * sum(x^2)
  grid <- list(seq(0, 1, length.out = 6), seq(0, 1, length.out = 6))
  fh <- ipol(f, grid = grid, k = 2, method = "fh", a = 3)
  expect_equal(fh(c(0.2, 0.4)), f(c(0.2, 0.4), a = 3))
})

test_that("Floater-Hormann interpolation works at the smallest and largest degree", {
  f <- function(x) exp(sum(x))
  grid <- list(seq(0, 1, length.out = 6), seq(0, 1, length.out = 4))
  pts <- grid_points(grid)
  for (k in list(0, c(5, 3))) {
    fh <- ipol(f, grid = grid, method = "fh", k = k)
    expect_equal(fh(pts), apply(pts, 2L, f))
    expect_all_false(is.na(fh(c(0.3, 0.6))))
  }
})

test_that("ipol() rejects a Floater-Hormann degree outside the valid range", {
  f <- function(x) exp(sum(x))
  grid <- list(seq(0, 1, length.out = 6), seq(0, 1, length.out = 4))
  expect_snapshot(error = TRUE, {
    ipol(f, grid = grid, method = "fh", k = -1)
    ipol(f, grid = grid, method = "fh", k = 4)
    ipol(f, grid = grid, method = "fh", k = c(6, 3))
    ipol(f, grid = grid, method = "fh", k = 1.5)
  })
})

test_that("ipol() errors when the Floater-Hormann degree does not match the grid dimensions", {
  grid <- rep(list(seq(0, 1, length.out = 6)), 3L)
  expect_snapshot(error = TRUE, {
    ipol(sum, grid = grid, method = "fh", k = c(1, 2))
    ipol(sum, grid = grid[1L], method = "fh", k = c(1, 2))
  })
})

test_that("ipol() errors when the values do not match the Floater-Hormann grid", {
  grid <- list(seq(0, 1, length.out = 4), seq(0, 1, length.out = 3))
  expect_snapshot(error = TRUE, {
    ipol(array(0, c(3, 4)), grid = grid, method = "fh")
    ipol(1:5, grid = grid, method = "fh")
  })
})
