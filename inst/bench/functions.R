# the timed call of a job: fitting the runge function for build, evaluating the fitted method for eval. Same seed for
# every version and repetition; test points first, so that they do not depend on the node set
timed_call <- function(job) {
  set.seed(1L)
  meth <- methods[job, on = .(name, package, d)]
  fit <- meth$fit[[1L]]
  test <- if (job$op == "eval") test_points(job$m, job$d)
  nodes <- node_sets[[meth$node_set]](job$n, job$d)
  y <- test_functions$runge(nodes$x)
  if (job$op == "build") {
    return(function() fit(nodes, y))
  }
  predict <- fit(nodes, y)
  function() predict(test)
}
