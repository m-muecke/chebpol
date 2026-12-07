test_that("polyharmonic splines reproduce values at the knots", {
  withr::local_seed(42)
  f <- function(x) 10 / (10 + sum(sqrt(x)))
  knots <- matrix(runif(6000, 0, 20), 6)
  phs <- ipol(f, knots = knots, k = 3, method = "polyharmonic")
  expect_equal(phs(knots), apply(knots, 2, f))
})

test_that("polyharmonic fitting and evaluation use the same kernel at known distances", {
  knots <- rbind(c(0, 3, 0, 0), c(0, 4, 4, 0)) / 4
  distances <- rbind(c(0, 5, 4, 0), c(5, 0, 3, 5), c(4, 3, 0, 4), c(0, 5, 4, 0)) / 4
  weights <- c(1, -2, 3, 4)
  ks <- c(-0.75, -1e20, 2, 3)
  kernels <- list(
    exp(ks[1L] * distances^2),
    exp(ks[2L] * distances^2),
    distances^2 * log(replace(distances, distances == 0, 1)),
    distances^3
  )
  for (i in seq_along(ks)) {
    k <- ks[[i]]
    expect_equal(.Call(c_polyharmonic_kernel_matrix, knots, k, 2L), kernels[[i]])
    predicted <- .Call(c_eval_polyharmonic, knots, knots, weights, numeric(3), numeric(2), k, 2L)
    expect_equal(predicted, drop(kernels[[i]] %*% weights))
  }
})

test_that("polyharmonic splines approximate a smooth function", {
  withr::local_seed(42)
  f <- function(x) 10 / (10 + sum(sqrt(x)))
  knots <- matrix(runif(6000, 0, 20), 6)
  a <- matrix(runif(600, 0, 20), 6)
  for (k in c(3, 5, -1)) {
    phs <- ipol(f, knots = knots, k = k, method = "polyharmonic", normalize = TRUE)
    expect_equal(phs(a), apply(a, 2, f), tolerance = 0.1)
  }
})

test_that("polyharmonic splines fit a single knot", {
  for (k in c(3, 2, -1)) {
    phs <- ipol(5, knots = matrix(0.5), k = k, method = "polyharmonic", nowarn = TRUE)
    expect_equal(phs(c(0.5, 0.2)), c(5, 5))
  }
})

test_that("polyharmonic splines forward extra arguments to the function", {
  withr::local_seed(42)
  f <- function(x, a) a * sum(x^2)
  knots <- matrix(runif(200, -1, 1), 2L)
  phs <- ipol(f, knots = knots, method = "polyharmonic", a = 3)
  expect_equal(phs(knots), apply(knots, 2L, f, a = 3))
})

test_that("polyharmonic splines accept a vector or matrix for normalize", {
  withr::local_seed(42)
  f <- function(x) 10 / (10 + sum(sqrt(x)))
  knots <- matrix(runif(400, 0, 20), 2L)
  for (normalize in list(c(1 / 20, 0), cbind(c(1 / 20, 1 / 10), c(0, 5)))) {
    phs <- ipol(f, knots = knots, method = "polyharmonic", normalize = normalize)
    expect_equal(phs(knots), apply(knots, 2L, f))
  }
})

test_that("polyharmonic splines normalize automatically only outside the unit cube", {
  for (shift in c(0, -0.5, 0.5)) {
    knots <- rbind(c(0, 1, 0, 1), c(0.25, 0.25, 0.75, 0.75) + shift)
    val <- c(1, 0, 0, 0)
    x <- c(0.2, 0.4 + shift)
    auto <- ipol(val, knots = knots, method = "polyharmonic")
    explicit <- ipol(val, knots = knots, method = "polyharmonic", normalize = shift != 0)
    expect_equal(auto(x), explicit(x))
  }
})

test_that("normalize = TRUE equals the matrix it stands for", {
  withr::local_seed(42)
  f <- function(x) 10 / (10 + sum(sqrt(x)))
  knots <- matrix(runif(400, 0, 20), 2L)
  x <- matrix(runif(100, 1, 19), 2L)
  scale <- 1 / apply(knots, 1L, \(k) diff(range(k)))
  shift <- apply(knots, 1L, min)
  by_flag <- ipol(f, knots = knots, method = "polyharmonic", normalize = TRUE)
  by_matrix <- ipol(f, knots = knots, method = "polyharmonic", normalize = cbind(scale, shift))
  expect_equal(by_matrix(x), by_flag(x))
})

test_that("ipol() errors on a malformed normalize", {
  f <- function(x) sum(x)
  knots <- matrix(seq(0, 1, length.out = 20), 2L)
  expect_snapshot(error = TRUE, {
    ipol(f, knots = knots, method = "polyharmonic", normalize = c(1, 2, 3))
    ipol(f, knots = knots, method = "polyharmonic", normalize = matrix(1, 3L, 2L))
    ipol(f, knots = knots, method = "polyharmonic", normalize = "yes")
    ipol(f, knots = knots, method = "polyharmonic", normalize = 5)
  })
})

test_that("ipol() errors when nowarn is not TRUE or FALSE", {
  knots <- matrix(seq(0, 1, length.out = 20), 2L)
  expect_snapshot(ipol(sum, knots = knots, method = "polyharmonic", nowarn = NA), error = TRUE)
})

test_that("ipol() errors on an invalid polyharmonic k", {
  knots <- matrix(seq(0.05, 0.95, length.out = 20), 2)
  f <- function(x) sum(x)
  expect_snapshot(error = TRUE, {
    ipol(f, knots = knots, k = 0, method = "polyharmonic")
    ipol(f, knots = knots, k = NA, method = "polyharmonic")
    ipol(f, knots = knots, k = -Inf, method = "polyharmonic")
    ipol(f, knots = knots, k = c(2, 3), method = "polyharmonic")
    ipol(f, knots = knots, k = 1e10, method = "polyharmonic")
    ipol(f, knots = knots, k = 2.5, method = "polyharmonic")
    ipol(f, knots = knots, k = 2 + 1e-9, method = "polyharmonic")
  })
})

test_that("ipol() errors when values and knots differ in number", {
  knots <- matrix(seq(0, 1, length.out = 20), 2L)
  expect_snapshot(error = TRUE, {
    ipol(1:3, knots = knots, method = "polyharmonic")
  })
})

test_that("the domain of a polyharmonic spline is the range of the knots", {
  withr::local_seed(42)
  knots <- matrix(runif(60, 5, 9), 2L)
  for (normalize in c(TRUE, FALSE)) {
    phs <- ipol(sum, knots = knots, method = "polyharmonic", normalize = normalize)
    domain <- attr(phs, "domain")
    expect_equal(rbind(domain$lower, domain$upper), apply(knots, 1L, range))
  }
})

test_that("polyharmonic interpolation warns for the ipol() call when it falls back to least squares", {
  knots <- cbind(c(0, 0), c(1, 0), c(0, 1), c(0, 0))
  expect_snapshot(ph <- ipol(c(1, 2, 3, 4), knots = knots, method = "polyharmonic"))
  expect_no_warning(ipol(c(1, 2, 3, 4), knots = knots, method = "polyharmonic", nowarn = TRUE))
})

test_that("polyharmonic interpolation handles knots on a line or in a plane", {
  withr::local_seed(1)
  f <- function(x) x[1]^2
  knots <- rbind(runif(20, 0, 5), rep(2, 20))
  for (normalize in list(NA, FALSE)) {
    expect_no_warning(ph <- ipol(f, knots = knots, normalize = normalize, method = "polyharmonic"))
    expect_equal(ph(knots), apply(knots, 2L, f))
  }
  t <- runif(20)
  line <- rbind(t, 2 * t + 1)
  expect_no_warning(ph <- ipol(f, knots = line, method = "polyharmonic"))
  expect_equal(ph(line), apply(line, 2L, f))
  g <- function(x) 3 * x[1] - x[2] + 2
  ph <- ipol(g, knots = line, method = "polyharmonic")
  t <- runif(10)
  between <- rbind(t, 2 * t + 1)
  expect_equal(ph(between), apply(between, 2L, g))
  plane <- rbind(runif(30), runif(30))
  plane <- rbind(plane, plane[1L, ] - plane[2L, ])
  expect_no_warning(ph <- ipol(f, knots = plane, method = "polyharmonic"))
  expect_equal(ph(plane), apply(plane, 2L, f))
  single <- ipol(25, knots = matrix(c(5, 2), 2), method = "polyharmonic")
  expect_equal(single(c(1, 1)), 25)
})

test_that("polyharmonic interpolation keeps a dimension with a small spread around a large offset", {
  withr::local_seed(1)
  knots <- rbind(runif(40), 0.5 + 1e-8 * runif(40))
  f <- function(x) x[1] + (x[2] - 0.5) / 1e-8
  ph <- ipol(f, knots = knots, method = "polyharmonic")
  between <- rbind(runif(20), 0.5 + 1e-8 * runif(20))
  expect_equal(ph(between), apply(between, 2L, f), tolerance = 1e-4)
})

test_that("polyharmonic interpolation keeps a dimension on a much smaller scale than the others", {
  withr::local_seed(1)
  knots <- rbind(runif(40), 1e-12 * runif(40))
  f <- function(x) x[1] + x[2] / 1e-12
  expect_no_warning(ph <- ipol(f, knots = knots, method = "polyharmonic"))
  between <- rbind(runif(20), 1e-12 * runif(20))
  expect_equal(ph(between), apply(between, 2L, f))
})

test_that("polyharmonic interpolation handles coordinates on different scales without normalization", {
  withr::local_seed(1)
  knots <- rbind(100 + runif(40), 1e5 + 1e3 * runif(40))
  f <- function(x) 1 + x[1] + 2 * x[2]
  expect_no_warning(ph <- ipol(f, knots = knots, normalize = FALSE, method = "polyharmonic"))
  between <- rbind(100 + runif(20), 1e5 + 1e3 * runif(20))
  expect_equal(ph(between), apply(between, 2L, f))
})

test_that("polyharmonic interpolation handles a large offset without normalization", {
  withr::local_seed(1)
  knots <- rbind(runif(40), 1e7 + runif(40))
  f <- function(x) x[1] + x[2] - 1e7
  expect_no_warning(ph <- ipol(f, knots = knots, normalize = FALSE, method = "polyharmonic"))
  between <- rbind(runif(20), 1e7 + runif(20))
  expect_equal(ph(between), apply(between, 2L, f), tolerance = 1e-6)
})

test_that("shifting polyharmonic knots preserves fitted and interpolated values", {
  knots <- 0:3
  val <- knots^2
  offset <- 1e12
  points <- seq(0, 3, by = 0.25)
  reference <- ipol(val, knots = knots, normalize = FALSE, method = "polyharmonic")
  shifted <- ipol(val, knots = knots + offset, normalize = FALSE, method = "polyharmonic")
  expect_equal(shifted(knots + offset), val, tolerance = 1e-12)
  expect_equal(shifted(points + offset), reference(points), tolerance = 1e-12)
})

test_that("polyharmonic interpolation reproduces an affine function at large offsets", {
  knots <- rbind(c(0, 1, 0, 1, 0.5), c(0, 0, 1, 1, 0.5))
  points <- rbind(c(0.125, 0.75, 0.25), c(0.25, 0.125, 0.875))
  offsets <- c(1e12, -1e12)
  f <- function(x) 1 + 0.3 * x[1L, ] - 0.7 * x[2L, ]
  for (normalize in list(FALSE, TRUE, cbind(c(0.5, 2), c(0, 0)))) {
    ph <- ipol(f(knots), knots = knots + offsets, normalize = normalize, method = "polyharmonic")
    expect_equal(ph(points + offsets), f(points), tolerance = 1e-12)
  }
})

test_that("polyharmonic interpolation off a line of knots does not depend on the order of the coordinates", {
  withr::local_seed(1)
  t <- runif(20)
  knots <- rbind(t, 2 * t + 1)
  points <- cbind(c(0.3, 0), c(0.5, 3), c(0.1, 2))
  ph <- ipol(function(x) x[1]^2, knots = knots, normalize = FALSE, method = "polyharmonic")
  swapped <- ipol(function(x) x[2]^2, knots = knots[2:1, ], normalize = FALSE, method = "polyharmonic")
  expect_equal(swapped(points[2:1, ]), ph(points))
})
