# no library(chebpol): setup.R sources this before chebpol is installed
suppressPackageStartupMessages(library(data.table))

options(chebpol.threads = 1L)

# on [-1, 1]^d, at the rows of a matrix
test_functions <- list(
  smooth = function(x) exp(-rowSums(x^2)) * cos(2 * rowSums(x)),
  runge = function(x) 1 / (1 + 25 * rowSums(x^2)),
  # the kink is at 1/3, which no uniform grid of 2^k + 1 points hits
  kink = function(x) sqrt(rowSums((x - 1 / 3)^2))
)

grid_nodes <- function(axes) {
  list(grid = axes, x = as.matrix(expand.grid(axes, KEEP.OUT.ATTRS = FALSE)))
}

chebyshev_nodes <- function(n, d) grid_nodes(chebpol::chebknots(rep(n, d)))

uniform_nodes <- function(n, d) grid_nodes(rep(list(seq(-1, 1, length.out = n)), d))

# includes the corners, so that the convex hull is the whole cube
scattered_nodes <- function(n, d) {
  corners <- as.matrix(expand.grid(rep(list(c(-1, 1)), d)))
  list(x = rbind(corners, matrix(stats::runif((n^d - 2^d) * d, -1, 1), ncol = d)))
}

# within the outermost of 5 Chebyshev nodes (0.951), as pracma refuses points outside the nodes
test_limit <- 0.95

# a tensor grid, as pracma::barylag2d needs; unsorted, as some methods are faster on sorted points
test_points <- function(m, d) {
  axes <- replicate(d, stats::runif(m, -test_limit, test_limit), simplify = FALSE)
  x <- as.matrix(expand.grid(axes, KEEP.OUT.ATTRS = FALSE))
  list(axes = axes, x = x, xt = t(x))
}

node_sets <- list(chebyshev = chebyshev_nodes, uniform = uniform_nodes, scattered = scattered_nodes)

# a thin-plate fit is O(N^3)
has_nodes <- function(node_set, n, d) node_set != "scattered" | n^d <= 1100

# fit(nodes, y) returns a function of the test points; builds = FALSE if it only creates a closure
method <- function(name, package, node_set, fit, d = 1:2, builds = TRUE) {
  label <- sprintf("%s::%s [%s]", package, name, node_set)
  data.table(name, package, label, node_set, d, builds, fit = list(fit))
}

chebpol_fit <- function(y, ...) {
  ip <- chebpol::ipol(y, ...)
  function(test) ip(test$xt)
}

spline_fit <- function(spline) {
  # otherwise the spline is only fitted on its first evaluation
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
  # barylag2d() evaluates on the grid of the test axes, the other methods at its points one by one
  method("barylag2d (as a grid)", "pracma", "chebyshev", d = 2L, builds = FALSE, function(nodes, y) {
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
  # in 1D, a polyharmonic spline with k = 3 is the natural cubic spline
  method("polyharmonic (k = 3)", "chebpol", "uniform", d = 1L, function(nodes, y) {
    chebpol_fit(y, knots = t(nodes$x), k = 3, method = "polyharmonic")
  }),
  method("splinefun (natural)", "stats", "uniform", d = 1L, function(nodes, y) {
    stats::splinefun(nodes$grid[[1L]], y, method = "natural") |> spline_fit()
  }),
  # in 2D, a polyharmonic spline with k = 2 is the thin-plate spline
  method("polyharmonic (k = 2)", "chebpol", "scattered", d = 2L, function(nodes, y) {
    chebpol_fit(y, knots = t(nodes$x), k = 2, method = "polyharmonic")
  }),
  # lambda = 0 interpolates; Tps() still searches lambda by GCV (and prints about it), as its fit without the search
  # fails for lambda = 0; the build time includes the search
  method("Tps", "fields", "scattered", d = 2L, function(nodes, y) {
    utils::capture.output(fit <- fields::Tps(nodes$x, y, lambda = 0))
    function(test) c(stats::predict(fit, test$x))
  }),
  method("simplexlinear", "chebpol", "scattered", d = 2L, function(nodes, y) {
    ip <- chebpol::ipol(y, knots = t(nodes$x), method = "simplexlinear")
    # 2.1-2 blends cubically by default
    function(test) ip(test$xt, blend = "linear")
  }),
  method("interpp", "interp", "scattered", d = 2L, builds = FALSE, function(nodes, y) {
    function(test) {
      interp::interpp(nodes$x[, 1L], nodes$x[, 2L], y, test$x[, 1L], test$x[, 2L], linear = TRUE)$z
    }
  })
))

# methods that compute the same interpolant from the same nodes
# fmt: skip
same_interpolant <- rowwiseDT(
  chebpol=,               other=,
  "chebyshev",            "barylag",
  "chebyshev",            "barylag2d (as a grid)",
  "multilinear",          "approx",
  "multilinear",          "interp2",
  "polyharmonic (k = 3)", "splinefun (natural)",
  "polyharmonic (k = 2)", "Tps",
  "simplexlinear",        "interpp"
)

# last commit to the package source, so that other commits do not make the dev library stale; with uncommitted changes
# also a hash of them, so that a further change does
source_sha <- function() {
  paths <- c("R", "src", "configure", "cleanup", "DESCRIPTION", "NAMESPACE")
  sha <- system2("git", c("log", "-1", "--format=%h", "--", paths), stdout = TRUE)
  changes <- c(
    system2("git", c("status", "--porcelain", "--", paths), stdout = TRUE),
    system2("git", c("diff", "HEAD", "--", paths), stdout = TRUE)
  )
  if (length(changes) == 0L) {
    return(sha)
  }
  hash <- system2("git", c("hash-object", "--stdin"), input = changes, stdout = TRUE)
  sprintf("%s-dirty-%s", sha, substr(hash, 1L, 7L))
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

# the label of a method is printed as "method"
print_table <- function(x, caption, left = "label") {
  cat("\n", caption, sep = "")
  print(knitr::kable(
    x,
    col.names = sub("^label$", "method", names(x)),
    align = fifelse(names(x) %chin% left, "l", "r")
  ))
}

save_results <- function(results, name) {
  now <- Sys.time()
  results <- copy(results)[, `:=`(
    r_version = format(getRversion()),
    platform = R.version$platform,
    cpu = cpu_name(),
    cores = parallel::detectCores(),
    timestamp = format(now, "%Y-%m-%dT%H:%M:%S%z")
  )]
  dir.create("inst/bench/results", showWarnings = FALSE)
  path <- file.path("inst/bench/results", sprintf("%s_%s.csv", name, format(now, "%Y%m%d_%H%M%S")))
  fwrite(results, path, na = "NA")
  message("Wrote ", path)
  invisible(path)
}
