# The benchmarked operations. setup_<op>(job) builds the fixtures and is not timed, run_<op>() is
# the timed call. runtime.R looks both up by the job's `op` in setup_functions and run_functions. A
# job is a row of jobs.R's `jobs`.
#
# The seed is reset for every job, so every version and repetition gets the same test points and
# nodes. The test points are drawn first, so that they do not depend on the node set.

job_fixtures <- function(job) {
  set.seed(1L)
  meth <- methods[.(job$method, job$package, job$d), on = .(name, package, d)]
  test <- test_points(job$m, job$d)
  nodes <- node_sets[[meth$node_set]](job$n, job$d)
  list(fit = meth$fit[[1L]], nodes = nodes, y = test_functions[[job$fun]](nodes$x), test = test)
}

setup_build <- function(job) {
  fixtures <- job_fixtures(job)
  fixtures[c("fit", "nodes", "y")]
}

run_build <- function(fit, nodes, y) fit(nodes, y)

setup_eval <- function(job) {
  fixtures <- job_fixtures(job)
  list(predict = fixtures$fit(fixtures$nodes, fixtures$y), test = fixtures$test)
}

run_eval <- function(predict, test) predict(test)

setup_functions <- list(build = setup_build, eval = setup_eval)
run_functions <- list(build = run_build, eval = run_eval)
