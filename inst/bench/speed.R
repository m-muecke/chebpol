# How fast chebpol's interpolants and those of other packages are built and evaluated, with
# bench::mark().
#
# Run from the package root, after devtools::load_all() for the development version:
#   source("inst/bench/speed.R")

source("inst/bench/methods.R")
set.seed(1)

# Times building the interpolant and evaluating it at the test points, and evaluating a built
# interpolant again. Methods without a separate build step, such as stats::approx(), do all their
# work in the evaluation. chebpol is also timed on 4 threads if it was built with OpenMP.
speed <- function(d, n, m, fun = "runge") {
  test <- test_points(m, d)
  nodes <- make_nodes(n, d)
  f <- test_functions[[fun]]
  rows <- lapply(methods_for(d), function(meth) {
    nd <- nodes[[meth$nodes]]
    y <- f(nd$x)
    predict <- meth$fit(nd, y)
    timing <- bench::mark(
      build_and_eval = meth$fit(nd, y)(test),
      eval = predict(test),
      check = FALSE,
      min_iterations = 3L,
      filter_gc = FALSE
    )
    row <- data.frame(
      method = method_label(meth),
      nodes = nrow(nd$x),
      build_and_eval = timing$median[[1L]],
      eval = timing$median[[2L]],
      mem_eval = timing$mem_alloc[[2L]]
    )
    if (has_openmp()) {
      row$eval_4_threads <- bench::as_bench_time(NA_real_)
      if (meth$package == "chebpol") {
        old <- options(chebpol.threads = 4L)
        row$eval_4_threads <- bench::mark(predict(test), min_iterations = 3L, filter_gc = FALSE)$median
        options(old)
      }
    }
    row
  })
  do.call(rbind, rows)
}

# print.data.frame() can't format bench's time and memory columns, so format them first
print_timings <- function(timings) {
  timings[] <- lapply(timings, \(x) if (inherits(x, c("bench_time", "bench_bytes"))) format(x) else x)
  print(timings, row.names = FALSE)
}

cat(sprintf("chebpol %s, OpenMP: %s\n", packageVersion("chebpol"), has_openmp()))

cat("\nd = 1, 33 nodes, 100000 evaluation points, Runge function\n")
print_timings(speed(d = 1L, n = 33, m = 100000))

cat("\nd = 2, 33 x 33 nodes, 200 x 200 evaluation points, Runge function\n")
print_timings(speed(d = 2L, n = 33, m = 200))
