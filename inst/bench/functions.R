# same seed for every version and repetition; test points first, so that they do not depend on the node set
job_fixtures <- function(job) {
  set.seed(1L)
  meth <- methods[.(job$method, job$package, job$d), on = .(name, package, d)]
  test <- if (job$op == "eval") test_points(job$m, job$d)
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
