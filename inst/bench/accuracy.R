# How closely chebpol's interpolants and those of other packages approximate known functions as the
# number of nodes grows, and whether methods that should compute the same interpolant agree.
#
# Run from the package root, after devtools::load_all() for the development version:
#   source("inst/bench/accuracy.R")
# Writes inst/bench/results/accuracy_<time>.csv and agreement_<time>.csv.

source("inst/bench/methods.R")
set.seed(1L)
options(
  width = max(getOption("width"), 120L),
  datatable.print.class = FALSE,
  datatable.print.keys = FALSE,
  datatable.print.rownames = FALSE
)

# The values at the test points of each method, fitted to f at its nodes, in a list column. Methods
# whose node set make_nodes() leaves out at this size are dropped.
fitted_values <- function(meths, node_sets, f, test) {
  meths[
    !vapply(node_sets[node_set], is.null, TRUE),
    {
      nodes <- node_sets[[node_set]]
      .(value = list(fit[[1L]](nodes, f(nodes$x))(test)))
    },
    by = .(name, label, node_set)
  ]
}

# The maximum and RMS error of each method at m random test points per axis
accuracy <- function(n_dim, ns, m) {
  test <- test_points(m, n_dim)
  errors <- CJ(fun = names(test_functions), n = ns, sorted = FALSE)[,
    {
      f <- test_functions[[fun]]
      truth <- f(test$x)
      values <- fitted_values(methods_for(n_dim), make_nodes(n, n_dim), f, test)
      values[,
        {
          err <- abs(value[[1L]] - truth)
          .(max = max(err), rms = sqrt(mean(err^2)))
        },
        by = .(method = label)
      ]
    },
    by = .(fun, n)
  ]
  errors[, d := n_dim]
  setcolorder(errors, c("d", "fun", "n"))
}

# The largest difference between the two methods of each pair in same_interpolant
agreement <- function(n_dim, n, m, fun = "smooth") {
  test <- test_points(m, n_dim)
  values <- fitted_values(methods_for(n_dim), make_nodes(n, n_dim), test_functions[[fun]], test)
  pairs <- same_interpolant[values, on = .(chebpol = name), nomatch = NULL]
  pairs <- values[pairs, on = .(name = other), nomatch = NULL]
  pairs[, .(d = n_dim, chebpol, other = label, max_diff = mapply(\(a, b) max(abs(a - b)), i.value, value))]
}

print_errors <- function(results, what = "max") {
  invisible(results[,
    {
      cat(sprintf("\n%s error, %s function, d = %d, columns: nodes per axis\n", what, fun, d))
      cells <- .SD[, .(method, n, cell = formatC(get(what), format = "e", digits = 1))]
      print(dcast(cells, method ~ n, value.var = "cell", fill = ""))
      NULL
    },
    by = .(d, fun)
  ])
}

results <- rbind(
  accuracy(n_dim = 1L, ns = c(5, 9, 17, 33, 65), m = 10000),
  accuracy(n_dim = 2L, ns = c(5, 9, 17, 33, 65), m = 100)
)
print_errors(results, "max")
print_errors(results, "rms")

cat("\nLargest difference between methods that compute the same interpolant (smooth function, 17 nodes per axis)\n")
agreements <- rbind(agreement(1L, 17, 10000), agreement(2L, 17, 100))
print(agreements)

results[, `:=`(chebpol_version = format(packageVersion("chebpol")), git_sha = git_sha())]
save_results(results, "accuracy")
agreements[, `:=`(chebpol_version = format(packageVersion("chebpol")), git_sha = git_sha())]
save_results(agreements, "agreement")
