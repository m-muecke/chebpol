# What to benchmark: the chebpol versions under test, and the grid of jobs that runtime.R times.
#
# To track a new version, add a row to `versions` and rerun setup.R. To benchmark a new case, add a
# method to methods.R or a row to `sizes`. Sizes with more scattered knots than has_nodes() allows
# are left out for the methods on scattered knots.

source("inst/bench/methods.R")

# `source` is a CRAN source tarball or the package directory, and `flags` are appended to the
# version's PKG_CPPFLAGS. chebpol 2.1-2 needs them to build with current R: it predates R's hidden
# Fortran string-length arguments and the removal of DOUBLE_EPS, and its Makevars leaves out FFTW's
# include path, which setup.R adds to the flags of a version that has any.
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

# Every method at every size of the dimensions it supports
cases <- methods[
  sizes,
  .(method = name, package, label, node_set, builds, d, n, m),
  on = "d",
  allow.cartesian = TRUE,
  nomatch = NULL
]
cases <- cases[has_nodes(node_set, n, d)]

# Every case is evaluated, and built if its method has a build step. chebpol also evaluates on 4
# threads, which runtime.R skips if chebpol was built without OpenMP. The chebpol methods run in
# every version from `minimum_version` on, the other packages once. `job_id` identifies a job in the
# results.
jobs <- rbind(
  cbind(op = "build", threads = 1L, cases[(builds)]),
  cbind(op = "eval", threads = 1L, cases),
  cbind(op = "eval", threads = 4L, cases[package == "chebpol"])
)
jobs[, c("node_set", "builds") := NULL]
jobs[, `:=`(fun = "runge", minimum_version = fifelse(package == "chebpol", "2.1-2", NA_character_))]
jobs[, job_id := .I]
setcolorder(jobs, "job_id")
