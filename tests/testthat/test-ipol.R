test_that("interpolants accept integer points", {
  f <- function(x) sum(x^2)
  grid <- list(seq(0, 4), seq(0, 3))
  knots <- rbind(c(0, 4, 0, 4, 2, 1), c(0, 0, 3, 3, 1, 2))
  interpolants <- list(
    ipol(f, dims = c(5, 4), method = "chebyshev"),
    ipol(f, dims = c(5, 4), method = "uniform"),
    ipol(f, grid = grid, method = "general"),
    ipol(f, grid = grid, method = "multilinear"),
    ipol(f, grid = grid, method = "fh"),
    ipol(f, grid = grid, method = "stalker"),
    ipol(f, grid = grid, method = "hstalker"),
    ipol(f, grid = grid, method = "oldstalker"),
    ipol(f, knots = knots, method = "polyharmonic")
  )
  if (requireNamespace("geometry", quietly = TRUE)) {
    interpolants <- c(interpolants, ipol(f, knots = knots, method = "simplexlinear"))
  }
  for (ip in interpolants) {
    expect_equal(ip(c(1L, 1L)), ip(c(1, 1)))
    expect_equal(ip(matrix(1L, 2L, 3L)), ip(matrix(1, 2L, 3L)))
  }
})

test_that("ipol() accepts integer values", {
  values <- array(seq_len(20), c(5L, 4L))
  grid <- list(seq(0, 4), seq(0, 3))
  x <- c(1.5, 1.5)
  for (method in c("chebyshev", "uniform")) {
    expect_equal(ipol(values, method = method)(x / 4), ipol(values + 0, method = method)(x / 4))
  }
  for (method in c("general", "multilinear", "fh", "stalker", "hstalker", "oldstalker")) {
    expect_equal(ipol(values, grid = grid, method = method)(x), ipol(values + 0, grid = grid, method = method)(x))
  }
  knots <- rbind(c(0, 4, 0, 4, 2, 1), c(0, 0, 3, 3, 1, 2))
  values <- c(1L, 5L, 2L, 7L, 3L, 4L)
  for (method in c("polyharmonic", if (requireNamespace("geometry", quietly = TRUE)) "simplexlinear")) {
    expect_equal(ipol(values, knots = knots, method = method)(x), ipol(values + 0, knots = knots, method = method)(x))
  }
})

test_that("ipol() accepts logical values", {
  values <- c(TRUE, FALSE, TRUE, TRUE, FALSE)
  grid <- list(seq(0, 4))
  for (method in c("general", "multilinear", "fh", "stalker", "hstalker", "oldstalker")) {
    expect_equal(ipol(values, grid = grid, method = method)(1.5), ipol(values + 0, grid = grid, method = method)(1.5))
  }
})

test_that("ipol() accepts integer grids and knots", {
  f <- function(x) sum(x^2)
  grid <- list(0:4, 0:3)
  x <- c(1.5, 1.5)
  for (method in c(
    "general",
    "multilinear",
    "fh",
    "stalker",
    "hstalker",
    "oldstalker",
    if (requireNamespace("geometry", quietly = TRUE)) "simplexlinear"
  )) {
    expect_equal(
      ipol(f, grid = grid, method = method)(x),
      ipol(f, grid = lapply(grid, as.numeric), method = method)(x)
    )
  }
  knots <- rbind(c(0L, 4L, 0L, 4L, 2L, 1L), c(0L, 0L, 3L, 3L, 1L, 2L))
  for (method in c("polyharmonic", if (requireNamespace("geometry", quietly = TRUE)) "simplexlinear")) {
    expect_equal(ipol(f, knots = knots, method = method)(x), ipol(f, knots = knots + 0, method = method)(x))
  }
})

test_that("ipol() accepts a one-dimensional grid as a bare vector", {
  grid <- seq(0, 1, length.out = 10)
  x <- c(0.13, 0.5, 0.87)
  for (method in c("general", "multilinear", "fh", "stalker", "hstalker", "oldstalker", "polyharmonic")) {
    expect_equal(ipol(exp, grid = grid, method = method)(x), ipol(exp, grid = list(grid), method = method)(x))
  }
  suppressWarnings({
    uc <- ipol(exp(grid), grid = grid, method = "uniform")
    uc_list <- ipol(exp(grid), grid = list(grid), method = "uniform")
  })
  expect_equal(uc(x), uc_list(x))
})

test_that("ipol() errors on a grid without dimensions", {
  expect_snapshot(error = TRUE, {
    ipol(1, grid = list(), method = "multilinear")
    ipol(sum, grid = list(), method = "fh")
  })
})

test_that("ipol() errors on a grid with missing or infinite values", {
  expect_snapshot(error = TRUE, {
    ipol(1:3, grid = c(0, NA, 1), method = "multilinear")
    ipol(sum, grid = list(0:2, c(0, NaN, 1)), method = "fh")
    ipol(1:3, grid = c(0, 1, Inf), method = "multilinear")
  })
})

test_that("ipol() errors on a grid that is not numeric", {
  expect_snapshot(error = TRUE, {
    ipol(1:2, grid = c("a", "b"), method = "fh")
    ipol(1:3, grid = list(c("1", "2", "3")), method = "fh")
    ipol(sum, grid = list(0:2, factor(c("a", "b", "c"))), method = "fh")
    ipol(1:2, grid = c(TRUE, FALSE), method = "fh")
  })
})

test_that("ipol() errors when dims is not non-negative whole numbers", {
  expect_snapshot(error = TRUE, {
    ipol(1:4, dims = c(2.5, 2))
    ipol(1:4, dims = c(2.5, 2), method = "uniform")
    ipol(1:6, dims = c(-2, -3))
    ipol(1:6, dims = "a")
  })
})

test_that("ipol() errors on knots that are not a numeric vector or matrix of finite values", {
  expect_snapshot(error = TRUE, {
    ipol(sum, knots = c(0, NA, 1), method = "polyharmonic")
    ipol(sum, knots = rbind(c(0, 1, 0), c(0, 0, Inf)), method = "simplexlinear")
    ipol(sum, knots = matrix(c("0", "1", "2", "3"), 2L), method = "polyharmonic")
    ipol(sum, knots = data.frame(a = c(0, 0), b = c(1, 0), c = c(0, 1)), method = "polyharmonic")
    ipol(sum, knots = list(c(0, 1), c(0, 1)), method = "simplexlinear")
    ipol(sum, knots = array(0, c(2L, 3L, 4L)), method = "polyharmonic")
    ipol(sum, knots = matrix(0, 2L, 0L), method = "polyharmonic")
  })
})

test_that("ipol() forwards unnamed extra arguments to the function", {
  f <- function(x, multiplier = 1) multiplier * sum(x)
  intervals <- list(c(0, 2), c(0, 2))
  grid <- list(0:2, 0:2)
  methods <- c("chebyshev", "uniform", "multilinear", "fh", "general", "stalker", "hstalker", "oldstalker")
  methods <- c(methods, "polyharmonic", if (requireNamespace("geometry", quietly = TRUE)) "simplexlinear")
  values <- vapply(
    methods,
    function(method) {
      dims <- if (method %in% c("chebyshev", "uniform")) c(3, 3)
      ints <- if (!is.null(dims)) intervals
      grd <- if (is.null(dims)) grid
      ip <- ipol(f, dims = dims, intervals = ints, grid = grd, knots = NULL, k = NULL, method = method, 3)
      ip(c(1, 1))
    },
    numeric(1L)
  )
  expect_equal(values, setNames(rep(6, length(methods)), methods))
})

test_that("ipol() forwards extra arguments named like those of internal helpers", {
  f <- function(x, simplify, X, fu, degree) simplify * X * fu * degree * sum(x)
  grid <- list(0:2, 0:2)
  methods <- c("multilinear", "fh", "oldstalker", "polyharmonic")
  methods <- c(methods, if (requireNamespace("geometry", quietly = TRUE)) "simplexlinear")
  values <- vapply(
    methods,
    \(method) ipol(f, grid = grid, method = method, simplify = 2, X = 3, fu = 4, degree = 5)(c(1, 1)),
    numeric(1L)
  )
  expect_equal(values, setNames(rep(240, length(methods)), methods))
})

test_that("ipol() errors when the function does not return a single number", {
  expect_snapshot(error = TRUE, {
    ipol(\(x) c(x, 1), dims = 3, method = "chebyshev")
    ipol(\(x) c(x, 1), dims = c(3, 4), method = "uniform")
    ipol(\(x) numeric(0), dims = 3, method = "chebyshev")
  })
})

test_that("ipol() errors when val is neither values nor a function", {
  grid <- list(1:3, 1:2)
  expect_snapshot(error = TRUE, {
    ipol("sum", grid = grid, method = "fh")
    ipol(as.list(1:6), grid = grid, method = "multilinear")
    ipol(data.frame(a = 1:6), dims = 6, method = "chebyshev")
  })
})

test_that("ipol() sets the default blend of the interpolant", {
  grid <- list(c(0, 1, 2))
  for (method in c("multilinear", "stalker", "hstalker", "oldstalker")) {
    ip <- ipol(c(0, 1, 0), grid = grid, method = method)
    sigmoid <- ipol(c(0, 1, 0), grid = grid, method = method, blend = "sigmoid")
    expect_equal(sigmoid(0.25), ip(0.25, blend = "sigmoid"))
    expect_equal(sigmoid(0.25, blend = "linear"), ip(0.25, blend = "linear"))
  }
})

test_that("ipol() sets the default blend of a simplex linear interpolant", {
  skip_if_not_installed("geometry")
  knots <- grid_points(list(c(0, 1, 2), c(0, 1)))
  sl <- ipol(c(0, 1, 0, 1, 2, 1), knots = knots, method = "simplexlinear")
  sigmoid <- ipol(c(0, 1, 0, 1, 2, 1), knots = knots, method = "simplexlinear", blend = "sigmoid")
  expect_equal(sigmoid(c(0.3, 0.6)), sl(c(0.3, 0.6), blend = "sigmoid"))
})
