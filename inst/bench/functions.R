# The benchmarked operations. setup_<op>(job) builds the fixtures and is not timed, run_<op>() is
# the timed call. runtime.R looks both up by the job's `op` in setup_functions and run_functions.
#
# The seed is reset for every job, so every version and repetition gets the same nodes and test
# points.

job_fixtures <- function(job) {
  set.seed(1L)
  meth <- find_method(job$method, job$package)
  nodes <- make_nodes(job$n, job$d)[[meth$nodes]]
  test <- test_points(job$m, job$d)
  list(meth = meth, nodes = nodes, y = test_functions[[job$fun]](nodes$x), test = test)
}

# Methods without a separate build step, such as stats::approx(), only create a closure here and do
# all their work in eval
setup_build <- function(job) {
  fixtures <- job_fixtures(job)
  list(fit = fixtures$meth$fit, nodes = fixtures$nodes, y = fixtures$y)
}

run_build <- function(fit, nodes, y) fit(nodes, y)

setup_eval <- function(job) {
  fixtures <- job_fixtures(job)
  list(predict = fixtures$meth$fit(fixtures$nodes, fixtures$y), test = fixtures$test)
}

run_eval <- function(predict, test) predict(test)

setup_functions <- list(build = setup_build, eval = setup_eval)
run_functions <- list(build = run_build, eval = run_eval)
