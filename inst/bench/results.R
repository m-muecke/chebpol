# Summarizes the latest runtime results from runtime.R: chebpol's versions against each other, and
# the development version against the other packages. Times are the median over the repetitions of
# the median time of each repetition.
#
# Run from the package root: Rscript inst/bench/results.R

suppressPackageStartupMessages(library(data.table))

files <- sort(list.files("inst/bench/results", "^runtime_.*\\.csv$", full.names = TRUE))
if (length(files) == 0L) {
  stop("Run runtime.R first.")
}
file <- files[[length(files)]]
results <- fread(file, colClasses = list(character = "version"))

aggregated <- results[,
  .(median = stats::median(median), mad = stats::mad(median)),
  by = .(version, job_id, method = label, op, fun, d, n, m, threads)
]

format_time <- function(x) fifelse(is.na(x), "", format(bench::as_bench_time(x)))
format_speedup <- function(x) fifelse(is.na(x), "", sprintf("%.1fx", x))
print_table <- function(x, caption) {
  cat("\n", caption, sep = "")
  print(knitr::kable(x, align = fifelse(names(x) == "method", "l", "r")))
}

machine <- results[1L]
cat(sprintf("%s\n%s, %d cores, R %s\n", file, machine$cpu, machine$cores, machine$r_version))
if (!machine$dev_openmp) {
  cat("chebpol was built without OpenMP, so there are no timings on more than one thread.\n")
}

# chebpol versions side by side, with the speedup of the development version over each version
chebpol <- aggregated[version != "other"]
chebpol[chebpol[version == "dev"], speedup := median / i.median, on = "job_id"]
wide <- dcast(chebpol, d + fun + op + method + n + threads ~ version, value.var = c("median", "speedup"))
wide[, speedup_dev := NULL]
wide[, names(.SD) := lapply(.SD, format_time), .SDcols = patterns("^median_")]
wide[, names(.SD) := lapply(.SD, format_speedup), .SDcols = patterns("^speedup_")]
setnames(wide, \(x) sub("^speedup_", "speedup vs ", sub("^median_", "", x)))
print_table(wide, "chebpol versions")

# The development version against the other packages, on one thread. A method without a build step
# has no build time.
others <- aggregated[version %chin% c("dev", "other") & threads == 1L]
others[, `:=`(time = format_time(median), column = sprintf("%s, n = %d", op, n))]
for (group in split(others, by = c("d", "fun"))) {
  caption <- sprintf(
    "chebpol (dev) and other packages, %s function, d = %d, %d evaluation points",
    group$fun[[1L]],
    group$d[[1L]],
    group$m[[1L]]^group$d[[1L]]
  )
  print_table(dcast(group, method ~ column, value.var = "time", fill = ""), caption)
}
