# How closely chebpol's interpolants and those of other packages approximate known functions as the
# number of nodes grows, and whether methods that should compute the same interpolant agree.
#
# Run from the package root, after devtools::load_all() for the development version:
#   source("inst/bench/accuracy.R")
# Writes inst/bench/results/accuracy_<time>.csv and agreement_<time>.csv.

source("inst/bench/methods.R")
set.seed(1L)

# The values at the test points of each method in meths, fitted to f at n nodes per axis, in a list
# column. The methods of a node set share its nodes, and those whose node set has_nodes() leaves out
# at this size are dropped.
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

# The maximum and RMS error of each method at m random test points per axis
accuracy <- function(n_dim, ns, m) {
  test <- test_points(m, n_dim)
  CJ(d = n_dim, fun = names(test_functions), n = ns, sorted = FALSE)[,
    {
      f <- test_functions[[fun]]
      truth <- f(test$x)
      values <- fitted_values(methods_for(d), n, f, test)
      values[, .(
        method = label,
        max = vapply(value, \(value) max(abs(value - truth)), 0),
        rms = vapply(value, \(value) sqrt(mean((value - truth)^2)), 0)
      )]
    },
    by = .(d, fun, n)
  ]
}

# The largest difference between the two methods of each pair in same_interpolant
agreement <- function(n_dim, n, m, fun = "smooth") {
  test <- test_points(m, n_dim)
  values <- fitted_values(methods_for(n_dim), n, test_functions[[fun]], test)
  value <- setNames(values$value, values$name)
  label <- setNames(values$label, values$name)
  pairs <- same_interpolant[chebpol %chin% values$name & other %chin% values$name]
  pairs[, .(
    d = n_dim,
    chebpol,
    other = label[other],
    max_diff = mapply(\(a, b) max(abs(a - b)), value[chebpol], value[other], USE.NAMES = FALSE)
  )]
}

print_table <- function(x, caption) {
  cat("\n", caption, sep = "")
  print(knitr::kable(x, align = fifelse(names(x) %chin% c("method", "chebpol", "other"), "l", "r")))
}

results <- rbind(
  accuracy(n_dim = 1L, ns = c(5, 9, 17, 33, 65), m = 10000),
  accuracy(n_dim = 2L, ns = c(5, 9, 17, 33, 65), m = 100)
)

# One table per kind of error, dimension and test function, with a column per number of nodes
errors <- melt(results, measure.vars = c("max", "rms"), variable.name = "error")
errors[, cell := formatC(value, format = "e", digits = 1)]
for (group in split(errors, by = c("error", "d", "fun"))) {
  caption <- sprintf(
    "%s error, %s function, d = %d, columns: nodes per axis",
    group$error[[1L]],
    group$fun[[1L]],
    group$d[[1L]]
  )
  print_table(dcast(group, method ~ n, value.var = "cell", fill = ""), caption)
}

agreements <- rbind(agreement(1L, 17, 10000), agreement(2L, 17, 100))
print_table(
  copy(agreements)[, max_diff := formatC(max_diff, format = "e", digits = 1)],
  "Largest difference between methods that compute the same interpolant (smooth function, 17 nodes per axis)"
)

results[, `:=`(chebpol_version = format(packageVersion("chebpol")), git_sha = source_sha())]
save_results(results, "accuracy")
agreements[, `:=`(chebpol_version = format(packageVersion("chebpol")), git_sha = source_sha())]
save_results(agreements, "agreement")
