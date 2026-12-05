# Summarizes the latest runtime results from runtime.R: chebpol's versions against each other, and
# the development version against the other packages. Times are the median over the repetitions of
# the median time of each repetition.
#
# Run from the package root: Rscript inst/bench/results.R

options(width = max(getOption("width"), 120L))

files <- sort(list.files("inst/bench/results", "^runtime_.*\\.csv$", full.names = TRUE))
if (length(files) == 0L) {
  stop("Run runtime.R first.")
}
results <- utils::read.csv(files[[length(files)]])
results$version[is.na(results$version)] <- "other"
results$label <- sprintf("%s::%s", results$package, results$method)

keys <- c("version", "label", "op", "d", "n", "m", "threads")
summary <- stats::aggregate(results["median"], results[keys], stats::median)
summary$mad <- stats::aggregate(results["median"], results[keys], stats::mad)$median

format_time <- function(x) ifelse(is.na(x), "", format(bench::as_bench_time(x)))

cat(sprintf(
  "%s\n%s, %d cores, R %s\n",
  files[[length(files)]],
  results$cpu[[1L]],
  results$cores[[1L]],
  results$r_version[[1L]]
))

# chebpol versions side by side, with the speedup of the development version over each older one
versions <- setdiff(unique(summary$version), "other")
chebpol <- summary[summary$version != "other", ]
wide <- stats::reshape(
  chebpol[c(setdiff(keys, "version"), "version", "median")],
  idvar = setdiff(keys, "version"),
  timevar = "version",
  direction = "wide"
)
names(wide) <- sub("^median\\.", "", names(wide))
for (old in setdiff(versions, "dev")) {
  wide[[sprintf("speedup vs %s", old)]] <- sprintf("%.1fx", wide[[old]] / wide[["dev"]])
}
wide[versions] <- lapply(wide[versions], format_time)
wide <- wide[order(wide$d, wide$op, wide$label, wide$n, wide$threads), setdiff(names(wide), "m")]
cat("\nchebpol versions\n")
print(wide, row.names = FALSE)

# The development version against the other packages, on one thread
for (d in sort(unique(summary$d))) {
  sub <- summary[summary$d == d & summary$version %in% c("dev", "other") & summary$threads == 1L, ]
  tab <- tapply(sub$median, list(sub$label, sprintf("%s, n = %d", sub$op, sub$n)), identity)
  tab[] <- format_time(tab)
  cat(sprintf("\nchebpol (dev) and other packages, d = %d, %d evaluation points\n", d, sub$m[[1L]]^d))
  print(noquote(tab))
}
