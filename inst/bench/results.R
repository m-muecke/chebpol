# Summarizes the latest runtime results from runtime.R: chebpol's versions against each other, and
# the development version against the other packages. Times are the median over the repetitions of
# the median time of each repetition.
#
# Run from the package root: Rscript inst/bench/results.R

suppressPackageStartupMessages(library(data.table))

options(
  width = max(getOption("width"), 120L),
  datatable.print.class = FALSE,
  datatable.print.keys = FALSE,
  datatable.print.rownames = FALSE
)

files <- sort(list.files("inst/bench/results", "^runtime_.*\\.csv$", full.names = TRUE))
if (length(files) == 0L) {
  stop("Run runtime.R first.")
}
file <- files[[length(files)]]
results <- fread(file, colClasses = list(character = "version"))
results[is.na(version), version := "other"]
results[, label := sprintf("%s::%s", package, method)]

aggregated <- results[,
  .(median = stats::median(median), mad = stats::mad(median)),
  by = .(version, label, op, d, n, m, threads)
]

format_time <- function(x) fifelse(is.na(x), "", format(bench::as_bench_time(x)))

invisible(results[1L, cat(sprintf("%s\n%s, %d cores, R %s\n", file, cpu, cores, r_version))])

# chebpol versions side by side, with the speedup of the development version over each version
chebpol <- aggregated[version != "other"]
chebpol[chebpol[version == "dev"], speedup := median / i.median, on = .(label, op, d, n, threads)]
wide <- dcast(chebpol, d + op + label + n + threads ~ version, value.var = c("median", "speedup"))
wide[, speedup_dev := NULL]
wide[, names(.SD) := lapply(.SD, format_time), .SDcols = patterns("^median_")]
wide[, names(.SD) := lapply(.SD, \(x) sprintf("%.1fx", x)), .SDcols = patterns("^speedup_")]
setnames(wide, \(x) sub("^speedup_", "speedup vs ", sub("^median_", "", x)))
cat("\nchebpol versions\n")
print(wide)

# The development version against the other packages, on one thread
aggregated[, `:=`(time = format_time(median), column = sprintf("%s, n = %d", op, n))]
invisible(aggregated[
  version %chin% c("dev", "other") & threads == 1L,
  {
    cat(sprintf("\nchebpol (dev) and other packages, d = %d, %d evaluation points\n", d, m[[1L]]^d))
    print(dcast(.SD, label ~ column, value.var = "time", fill = ""))
    NULL
  },
  by = d
])
