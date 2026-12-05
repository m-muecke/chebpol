# What to benchmark: the chebpol versions under test, and the grid of jobs that runtime.R times.
#
# To track a new version, add a row to `versions` and rerun setup.R. To benchmark a new case, add a
# method to methods.R or change the grid below.

source("inst/bench/methods.R")

# `source` is a CRAN source tarball or the package directory. chebpol 2.1-2 needs `flags` to build
# with current R: it predates R's hidden Fortran string-length arguments and the removal of
# DOUBLE_EPS, and its Makevars leaves out FFTW's include path, which setup.R adds.
versions <- data.frame(
  version = c("2.1-2", "dev"),
  source = c("https://cran.r-project.org/src/contrib/Archive/chebpol/chebpol_2.1-2.tar.gz", "."),
  flags = c("-DDONT_USE_FC_LEN_T -DDOUBLE_EPS=DBL_EPSILON", "")
)

# Nodes per axis and evaluation points per axis, by dimension
nodes_per_axis <- list(c(17L, 65L), c(17L, 33L))
eval_points <- c(100000L, 200L)

# Every method at every size, building and evaluating. chebpol also evaluates on 4 threads. The
# chebpol methods run in every version from `minimum_version` on, the other packages once.
jobs <- expand.grid(
  method_id = seq_along(methods),
  op = c("build", "eval"),
  d = 1:2,
  n = unique(unlist(nodes_per_axis)),
  threads = c(1L, 4L),
  stringsAsFactors = FALSE
)
jobs$method <- vapply(methods, \(m) m$name, "")[jobs$method_id]
jobs$package <- vapply(methods, \(m) m$package, "")[jobs$method_id]
supported <- mapply(\(id, d) d %in% methods[[id]]$d, jobs$method_id, jobs$d)
sized <- mapply(\(n, d) n %in% nodes_per_axis[[d]], jobs$n, jobs$d)
threaded <- jobs$threads == 1L | (jobs$package == "chebpol" & jobs$op == "eval")
jobs <- jobs[supported & sized & threaded, setdiff(names(jobs), "method_id")]
jobs$m <- eval_points[jobs$d]
jobs$fun <- "runge"
jobs$minimum_version <- ifelse(jobs$package == "chebpol", "2.1-2", NA_character_)
rownames(jobs) <- NULL
rm(supported, sized, threaded)
