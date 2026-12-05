# Shared setup for the benchmarks: test functions, node sets, the interpolation methods of chebpol
# and of other packages behind one interface, and saving results.
#
# chebpol is called as chebpol::, and so is only loaded once a method is fitted. That lets setup.R
# source this file before any chebpol is installed.

suppressPackageStartupMessages(library(data.table))

options(chebpol.threads = 1L)

# Test functions on [-1, 1]^d, evaluated at the rows of a matrix
test_functions <- list(
  smooth = function(x) exp(-rowSums(x^2)) * cos(2 * rowSums(x)),
  runge = function(x) 1 / (1 + 25 * rowSums(x^2)),
  # the kink is at 1/3, which no uniform grid of 2^k + 1 points per axis hits
  kink = function(x) sqrt(rowSums((x - 1 / 3)^2))
)

grid_nodes <- function(axes) {
  list(grid = axes, x = as.matrix(expand.grid(axes, KEEP.OUT.ATTRS = FALSE)))
}

chebyshev_nodes <- function(n, d) grid_nodes(chebpol::chebknots(rep(n, d)))

uniform_nodes <- function(n, d) grid_nodes(rep(list(seq(-1, 1, length.out = n)), d))

# n^d random knots, including the corners of the cube so that their convex hull is the whole cube
scattered_nodes <- function(n, d) {
  corners <- as.matrix(expand.grid(rep(list(c(-1, 1)), d)))
  list(x = rbind(corners, matrix(stats::runif((n^d - 2^d) * d, -1, 1), ncol = d)))
}

# A tensor grid of m random points per axis, which pracma::barylag2d needs; the points are also kept
# as rows of a matrix, and transposed for chebpol. They lie in [-0.95, 0.95], inside the outermost of
# 5 Chebyshev nodes (0.951), as pracma's barycentric interpolation refuses points outside the nodes.
test_points <- function(m, d) {
  axes <- replicate(d, sort(stats::runif(m, -0.95, 0.95)), simplify = FALSE)
  x <- as.matrix(expand.grid(axes, KEEP.OUT.ATTRS = FALSE))
  list(axes = axes, x = x, xt = t(x))
}

# The nodes a method uses, by its `node_set`
node_sets <- list(chebyshev = chebyshev_nodes, uniform = uniform_nodes, scattered = scattered_nodes)

# Scattered knots are capped at 1100, as a thin-plate fit is O(N^3)
has_nodes <- function(node_set, n, d) node_set != "scattered" | n^d <= 1100

# A method has one row per dimension d it supports, and uses the nodes of `node_set` in node_sets.
# `fit(nodes, y)` takes the nodes and the function values at them, and returns a function of the test
# points that returns the interpolated values. `builds` is FALSE for a method without a separate
# build step, whose `fit` only creates a closure that does all the work when it is evaluated.
method <- function(name, package, node_set, fit, d = 1:2, builds = TRUE) {
  data.table(name = name, package = package, node_set = node_set, d = d, builds = builds, fit = list(fit))
}

chebpol_fit <- function(y, ...) {
  ip <- chebpol::ipol(y, ...)
  function(test) ip(test$xt)
}

spline_fit <- function(spline) {
  # without this, the spline is only fitted when it is first evaluated
  force(spline)
  function(test) spline(test$axes[[1L]])
}

methods <- rbindlist(list(
  method("chebyshev", "chebpol", "chebyshev", function(nodes, y) {
    chebpol_fit(y, dims = lengths(nodes$grid), method = "chebyshev")
  }),
  method("barylag", "pracma", "chebyshev", d = 1L, builds = FALSE, function(nodes, y) {
    function(test) pracma::barylag(nodes$grid[[1L]], y, test$axes[[1L]])
  }),
  method("barylag2d", "pracma", "chebyshev", d = 2L, builds = FALSE, function(nodes, y) {
    values <- matrix(y, length(nodes$grid[[1L]]))
    function(test) {
      c(pracma::barylag2d(values, nodes$grid[[1L]], nodes$grid[[2L]], test$axes[[1L]], test$axes[[2L]]))
    }
  }),
  method("multilinear", "chebpol", "uniform", function(nodes, y) {
    chebpol_fit(y, grid = nodes$grid, method = "multilinear")
  }),
  method("approx", "stats", "uniform", d = 1L, builds = FALSE, function(nodes, y) {
    function(test) stats::approx(nodes$grid[[1L]], y, test$axes[[1L]])$y
  }),
  method("interp2", "pracma", "uniform", d = 2L, builds = FALSE, function(nodes, y) {
    # interp2() wants the rows of the value matrix along the second axis
    values <- t(matrix(y, length(nodes$grid[[1L]])))
    function(test) pracma::interp2(nodes$grid[[1L]], nodes$grid[[2L]], values, test$x[, 1L], test$x[, 2L])
  }),
  method("fh", "chebpol", "uniform", function(nodes, y) {
    chebpol_fit(y, grid = nodes$grid, method = "fh")
  }),
  method("stalker", "chebpol", "uniform", function(nodes, y) {
    chebpol_fit(y, grid = nodes$grid, method = "stalker")
  }),
  method("splinefun (fmm)", "stats", "uniform", d = 1L, function(nodes, y) {
    stats::splinefun(nodes$grid[[1L]], y, method = "fmm") |> spline_fit()
  }),
  # in one dimension, a polyharmonic spline with k = 3 is the natural cubic spline
  method("polyharmonic (k = 3)", "chebpol", "uniform", d = 1L, function(nodes, y) {
    chebpol_fit(y, knots = t(nodes$x), k = 3, method = "polyharmonic")
  }),
  method("splinefun (natural)", "stats", "uniform", d = 1L, function(nodes, y) {
    stats::splinefun(nodes$grid[[1L]], y, method = "natural") |> spline_fit()
  }),
  # in two dimensions, a polyharmonic spline with k = 2 is the thin-plate spline
  method("polyharmonic (k = 2)", "chebpol", "scattered", d = 2L, function(nodes, y) {
    chebpol_fit(y, knots = t(nodes$x), k = 2, method = "polyharmonic")
  }),
  # With lambda = 0, Tps() interpolates. It still searches lambda by GCV (and prints that the minimum
  # is at an endpoint), as its fit without the search uses a Cholesky factorization, which fails for
  # lambda = 0. Its build time includes that search.
  method("Tps", "fields", "scattered", d = 2L, function(nodes, y) {
    utils::capture.output(fit <- fields::Tps(nodes$x, y, lambda = 0))
    function(test) c(stats::predict(fit, test$x))
  }),
  method("simplexlinear", "chebpol", "scattered", d = 2L, function(nodes, y) {
    chebpol_fit(y, knots = t(nodes$x), method = "simplexlinear")
  }),
  method("interpp", "interp", "scattered", d = 2L, builds = FALSE, function(nodes, y) {
    function(test) {
      interp::interpp(nodes$x[, 1L], nodes$x[, 2L], y, test$x[, 1L], test$x[, 2L], linear = TRUE)$z
    }
  })
))
methods[, label := sprintf("%s::%s [%s]", package, name, node_set)]

# Methods that compute the same interpolant from the same nodes
# fmt: skip
same_interpolant <- rowwiseDT(
  chebpol=,               other=,
  "chebyshev",            "barylag",
  "chebyshev",            "barylag2d",
  "multilinear",          "approx",
  "multilinear",          "interp2",
  "polyharmonic (k = 3)", "splinefun (natural)",
  "polyharmonic (k = 2)", "Tps",
  "simplexlinear",        "interpp"
)

methods_for <- function(n_dim) methods[.(n_dim), on = "d"]

# The commit that last changed what the package is built from, so that a commit to anything else,
# such as the benchmarks, does not make an installed development version look stale
source_sha <- function() {
  paths <- c("R", "src", "configure", "cleanup", "DESCRIPTION", "NAMESPACE")
  sha <- system2("git", c("log", "-1", "--format=%h", "--", paths), stdout = TRUE)
  dirty <- length(system2("git", c("status", "--porcelain", "--", paths), stdout = TRUE)) > 0L
  if (dirty) paste0(sha, "-dirty") else sha
}

cpu_name <- function() {
  name <- switch(
    Sys.info()[["sysname"]],
    Darwin = system2("sysctl", c("-n", "machdep.cpu.brand_string"), stdout = TRUE),
    Linux = sub(".*: ", "", grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[1L]),
    NA_character_
  )
  name[1L]
}

# Adds the machine and R version to results and writes them to
# inst/bench/results/<name>_<time>.csv
save_results <- function(results, name) {
  results <- copy(results)[, `:=`(
    r_version = format(getRversion()),
    platform = R.version$platform,
    cpu = cpu_name(),
    cores = parallel::detectCores(),
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  )]
  dir.create("inst/bench/results", showWarnings = FALSE)
  path <- file.path("inst/bench/results", sprintf("%s_%s.csv", name, format(Sys.time(), "%Y%m%d_%H%M%S")))
  fwrite(results, path, na = "NA")
  message("Wrote ", path)
  invisible(path)
}
