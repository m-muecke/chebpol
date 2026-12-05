# How closely chebpol's interpolants and those of other packages approximate known functions as the
# number of nodes grows, and whether methods that should compute the same interpolant agree.
#
# Run from the package root, after devtools::load_all() for the development version:
#   source("inst/bench/accuracy.R")
# Writes inst/bench/results/accuracy_<time>.csv and agreement_<time>.csv.

source("inst/bench/methods.R")
set.seed(1L)
options(width = max(getOption("width"), 120L))

# The maximum and RMS error of each method at m random test points per axis
accuracy <- function(d, ns, m) {
  test <- test_points(m, d)
  rows <- list()
  for (fun in names(test_functions)) {
    f <- test_functions[[fun]]
    truth <- f(test$x)
    for (n in ns) {
      nodes <- make_nodes(n, d)
      for (meth in methods_for(d)) {
        nd <- nodes[[meth$nodes]]
        if (is.null(nd)) {
          next
        }
        err <- abs(meth$fit(nd, f(nd$x))(test) - truth)
        rows[[length(rows) + 1L]] <- data.table(
          d = d,
          fun = fun,
          n = n,
          method = method_label(meth),
          max = max(err),
          rms = sqrt(mean(err^2))
        )
      }
    }
  }
  rbindlist(rows)
}

# The largest difference between the two methods of each pair in same_interpolant
agreement <- function(d, n, m, fun = "smooth") {
  test <- test_points(m, d)
  nodes <- make_nodes(n, d)
  f <- test_functions[[fun]]
  by_name <- stats::setNames(methods_for(d), vapply(methods_for(d), \(m) m$name, ""))
  pairs <- Filter(\(p) all(p %in% names(by_name)), same_interpolant)
  rbindlist(lapply(pairs, function(p) {
    values <- lapply(by_name[p], function(meth) {
      nd <- nodes[[meth$nodes]]
      meth$fit(nd, f(nd$x))(test)
    })
    data.table(
      d = d,
      chebpol = p[[1L]],
      other = method_label(by_name[[p[[2L]]]]),
      max_diff = max(abs(values[[1L]] - values[[2L]]))
    )
  }))
}

print_errors <- function(results, what = "max") {
  keys <- unique(results[, .(d, fun)])
  for (i in seq_len(nrow(keys))) {
    tab <- dcast(results[keys[i], on = c("d", "fun")], method ~ n, value.var = what)
    setkey(tab, NULL)
    cols <- setdiff(names(tab), "method")
    tab[, (cols) := lapply(.SD, \(x) fifelse(is.na(x), "", formatC(x, format = "e", digits = 1))), .SDcols = cols]
    cat(sprintf("\n%s error, %s function, d = %d, columns: nodes per axis\n", what, keys$fun[[i]], keys$d[[i]]))
    print(tab, class = FALSE, row.names = FALSE)
  }
}

results <- rbind(
  accuracy(d = 1L, ns = c(5, 9, 17, 33, 65), m = 10000),
  accuracy(d = 2L, ns = c(5, 9, 17, 33, 65), m = 100)
)
print_errors(results, "max")
print_errors(results, "rms")

cat("\nLargest difference between methods that compute the same interpolant (smooth function, 17 nodes per axis)\n")
agreements <- rbind(agreement(1L, 17, 10000), agreement(2L, 17, 100))
print(agreements, class = FALSE, row.names = FALSE)

results[, `:=`(chebpol_version = format(packageVersion("chebpol")), git_sha = git_sha())]
save_results(results, "accuracy")
agreements[, `:=`(chebpol_version = format(packageVersion("chebpol")), git_sha = git_sha())]
save_results(agreements, "agreement")
