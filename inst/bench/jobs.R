# What to benchmark: the chebpol versions under test, and the grid of jobs that runtime.R times.
#
# To track a new version, add a row to `versions` and rerun setup.R. To benchmark a new case, add a
# method to methods.R or a row to `sizes`.

source("inst/bench/methods.R")

# `source` is a CRAN source tarball or the package directory. chebpol 2.1-2 needs `flags` to build
# with current R: it predates R's hidden Fortran string-length arguments and the removal of
# DOUBLE_EPS, and its Makevars leaves out FFTW's include path, which setup.R adds.
# fmt: skip
versions <- rowwiseDT(
  version=, source=,                                                                     flags=,
  "2.1-2",  "https://cran.r-project.org/src/contrib/Archive/chebpol/chebpol_2.1-2.tar.gz", "-DDONT_USE_FC_LEN_T -DDOUBLE_EPS=DBL_EPSILON",
  "dev",    ".",                                                                         ""
)

# Nodes per axis n and evaluation points per axis m, by dimension d
# fmt: skip
sizes <- rowwiseDT(
  d=, n=,  m=,
  1L, 17L, 100000L,
  1L, 65L, 100000L,
  2L, 17L, 200L,
  2L, 33L, 200L
)

# Every method at every size of the dimensions it supports, building and evaluating. chebpol also
# evaluates on 4 threads. The chebpol methods run in every version from `minimum_version` on, the
# other packages once.
method_dims <- rbindlist(lapply(methods, \(m) data.table(method = m$name, package = m$package, d = m$d)))
jobs <- method_dims[sizes, on = "d", allow.cartesian = TRUE, nomatch = NULL]
jobs <- jobs[, CJ(op = c("build", "eval"), threads = c(1L, 4L)), by = .(method, package, d, n, m)]
jobs <- jobs[threads == 1L | (package == "chebpol" & op == "eval")]
jobs[, `:=`(fun = "runge", minimum_version = fifelse(package == "chebpol", "2.1-2", NA_character_))]
