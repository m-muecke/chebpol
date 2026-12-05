source("inst/bench/methods.R")
set.seed(1L)

# the methods of a node set share its nodes
fitted_values <- function(meths, n, f, test) {
  meths[
    has_nodes(node_set, n, d),
    {
      nodes <- node_sets[[node_set]](n, d)
      y <- f(nodes$x)
      .(name, label, value = lapply(fit, \(fit) fit(nodes, y)(test)))
    },
    by = .(node_set, d)
  ]
}

accuracy <- function(n_dim, ns, m) {
  test <- test_points(m, n_dim)
  CJ(fun = names(test_functions), n = ns, sorted = FALSE)[,
    {
      f <- test_functions[[fun]]
      truth <- f(test$x)
      values <- fitted_values(methods[d == n_dim], n, f, test)
      values[, .(
        label,
        max = vapply(value, \(value) max(abs(value - truth)), 0),
        rms = vapply(value, \(value) sqrt(mean((value - truth)^2)), 0)
      )]
    },
    by = .(fun, n)
  ]
}

# largest difference within each pair of same_interpolant
agreement <- function(n_dim, n, m, fun = "smooth") {
  test <- test_points(m, n_dim)
  values <- fitted_values(methods[d == n_dim], n, test_functions[[fun]], test)
  value <- setNames(values$value, values$name)
  label <- setNames(values$label, values$name)
  pairs <- same_interpolant[chebpol %chin% values$name & other %chin% values$name]
  pairs[, .(
    chebpol,
    other = label[other],
    max_diff = mapply(\(a, b) max(abs(a - b)), value[chebpol], value[other], USE.NAMES = FALSE)
  )]
}

# test points per axis m
# fmt: skip
sizes <- rowwiseDT(
  d=, m=,
  1L, 10000,
  2L, 100
)

results <- sizes[, accuracy(d, ns = c(5, 9, 17, 33, 65), m), by = d]

errors <- melt(results, measure.vars = c("max", "rms"), variable.name = "error")
errors[, cell := formatC(value, format = "e", digits = 1)]
for (group in split(errors, by = c("error", "d", "fun"))) {
  caption <- sprintf(
    "%s error within [-%s, %s] on each axis, %s function, d = %d, columns: nodes per axis",
    group$error[[1L]],
    test_limit,
    test_limit,
    group$fun[[1L]],
    group$d[[1L]]
  )
  print_table(dcast(group, label ~ n, value.var = "cell", fill = ""), caption)
}

agreements <- sizes[, agreement(d, n = 17, m), by = d]
print_table(
  copy(agreements)[, max_diff := formatC(max_diff, format = "e", digits = 1)],
  "Largest difference between methods that compute the same interpolant (smooth function, 17 nodes per axis)",
  left = c("chebpol", "other")
)

stamp <- list(chebpol_version = format(packageVersion("chebpol")), git_sha = source_sha())
save_results(results[, names(stamp) := stamp], "accuracy")
save_results(agreements[, names(stamp) := stamp], "agreement")
