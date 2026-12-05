# Summarizes the latest runtime results from runtime.R: chebpol's versions against each other, and
# the development version against the other packages. Times are the median over the repetitions of
# the median time of each repetition.
#
# Run from the package root: Rscript inst/bench/results.R

suppressPackageStartupMessages(library(data.table))

options(width = max(getOption("width"), 120L))

files <- sort(list.files("inst/bench/results", "^runtime_.*\\.csv$", full.names = TRUE))
if (length(files) == 0L) {
  stop("Run runtime.R first.")
}
results <- fread(files[[length(files)]], colClasses = list(character = "version"))
results[is.na(version), version := "other"]
results[, label := sprintf("%s::%s", package, method)]

keys <- c("version", "label", "op", "d", "n", "m", "threads")
aggregated <- results[, .(median = stats::median(median), mad = stats::mad(median)), by = keys]

format_time <- function(x) fifelse(is.na(x), "", format(bench::as_bench_time(x)))

cat(sprintf(
  "%s\n%s, %d cores, R %s\n",
  files[[length(files)]],
  results$cpu[[1L]],
  results$cores[[1L]],
  results$r_version[[1L]]
))

# chebpol versions side by side, with the speedup of the development version over each older one
versions <- setdiff(unique(aggregated$version), "other")
wide <- dcast(aggregated[version != "other"], label + op + d + n + threads ~ version, value.var = "median")
for (old in setdiff(versions, "dev")) {
  wide[, (sprintf("speedup vs %s", old)) := sprintf("%.1fx", get(old) / dev)]
}
wide[, (versions) := lapply(.SD, format_time), .SDcols = versions]
setorder(wide, d, op, label, n, threads)
cat("\nchebpol versions\n")
print(wide, class = FALSE, row.names = FALSE)

# The development version against the other packages, on one thread
for (n_dim in sort(unique(aggregated$d))) {
  sub <- aggregated[d == n_dim & version %in% c("dev", "other") & threads == 1L]
  sub[, column := sprintf("%s, n = %d", op, n)]
  tab <- dcast(sub, label ~ column, value.var = "median")
  setkey(tab, NULL)
  columns <- setdiff(names(tab), "label")
  tab[, (columns) := lapply(.SD, format_time), .SDcols = columns]
  cat(sprintf("\nchebpol (dev) and other packages, d = %d, %d evaluation points\n", n_dim, sub$m[[1L]]^n_dim))
  print(tab, class = FALSE, row.names = FALSE)
}
