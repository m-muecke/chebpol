source("inst/bench/methods.R")

# flags: 2.1-2 predates R's Fortran string-length arguments and the removal of DOUBLE_EPS
# fmt: skip
versions <- rowwiseDT(
  version=, source=,                                                                     flags=,
  "2.1-2",  "https://cran.r-project.org/src/contrib/Archive/chebpol/chebpol_2.1-2.tar.gz", "-DDONT_USE_FC_LEN_T -DDOUBLE_EPS=DBL_EPSILON",
  "dev",    ".",                                                                         ""
)

# reference grid, tabulated by results.R: nodes per axis n, evaluation points per axis m
# fmt: skip
reference <- rowwiseDT(
  d=, n=,  m=,
  1L, 17L, 100000L,
  1L, 65L, 100000L,
  2L, 17L, 200L,
  2L, 33L, 200L
)

# scaling grid, plotted by results.R; one n per dimension for eval
eval_scaling <- CJ(d = 2L, n = 33L, m = c(3L, 10L, 32L, 100L, 316L, 1000L))
build_scaling <- CJ(d = 2L, n = as.integer(2^(2:10) + 1), m = NA_integer_)

cases <- function(sizes) {
  cases <- methods[
    sizes,
    .(method = name, package, label, node_set, builds, d, n, m),
    on = "d",
    allow.cartesian = TRUE,
    nomatch = NULL
  ]
  cases[has_nodes(node_set, n, d)]
}

# fmt: skip
grids <- rowwiseDT(
  grid=,       op=,     threads=, sizes=,
  "reference", "build", 1L,       list(reference),
  "reference", "eval",  1L,       list(reference),
  "reference", "eval",  4L,       list(reference),
  "scaling",   "build", 1L,       list(build_scaling),
  "scaling",   "eval",  1L,       list(eval_scaling)
)
jobs <- grids[, cases(sizes[[1L]]), by = .(grid, op, threads)]
# only a method with a build step is built, and only chebpol runs on more than one thread
jobs <- jobs[(builds | op == "eval") & (threads == 1L | package == "chebpol")]
jobs[, c("node_set", "builds") := NULL]
jobs[, `:=`(fun = "runge", minimum_version = fifelse(package == "chebpol", "2.1-2", NA_character_))]
jobs[, job_id := .I]
setcolorder(jobs, "job_id")

# runtime.R stops a series after the first job over its time limit
jobs[grid == "scaling", series := .GRP, by = .(op, label, d)]
