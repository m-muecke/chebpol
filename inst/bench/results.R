source("inst/bench/methods.R")

files <- sort(list.files("inst/bench/results", "^runtime_.*\\.csv$", full.names = TRUE))
if (length(files) == 0L) {
  stop("Run runtime.R first.")
}
file <- files[[length(files)]]
results <- fread(file, colClasses = list(character = "version"))

aggregated <- results[,
  .(median = stats::median(median), mad = stats::mad(median)),
  by = .(grid, version, job_id, package, method, label, op, fun, d, n, m, threads)
]

format_time <- function(x) fifelse(is.na(x), "", format(bench::as_bench_time(x)))
format_speedup <- function(x) fifelse(is.na(x), "", sprintf("%.1fx", x))
print_table <- function(x, caption) {
  cat("\n", caption, sep = "")
  setnames(x, "label", "method")
  print(knitr::kable(x, align = fifelse(names(x) == "method", "l", "r")))
}

machine <- results[1L]
cat(sprintf("%s\n%s, %d cores, R %s\n", file, machine$cpu, machine$cores, machine$r_version))
if (!machine$dev_openmp) {
  cat("chebpol was built without OpenMP, so there are no timings on more than one thread.\n")
}

reference <- aggregated[grid == "reference"]

# speedup of the development version over each version
chebpol <- reference[version != "other"]
chebpol[chebpol[version == "dev"], speedup := median / i.median, on = "job_id"]
wide <- dcast(chebpol, d + fun + op + label + n + threads ~ version, value.var = c("median", "speedup"))
wide[, speedup_dev := NULL]
wide[, names(.SD) := lapply(.SD, format_time), .SDcols = patterns("^median_")]
wide[, names(.SD) := lapply(.SD, format_speedup), .SDcols = patterns("^speedup_")]
setnames(wide, \(x) sub("^speedup_", "speedup vs ", sub("^median_", "", x)))
print_table(wide, "chebpol versions")

# the development version against the other packages
others <- reference[version %chin% c("dev", "other") & threads == 1L]
others[, `:=`(time = format_time(median), column = sprintf("%s, n = %d", op, n))]
for (group in split(others, by = c("d", "fun"))) {
  caption <- sprintf(
    "chebpol (dev) and other packages, %s function, d = %d, %d evaluation points",
    group$fun[[1L]],
    group$d[[1L]],
    group$m[[1L]]^group$d[[1L]]
  )
  print_table(dcast(group, label ~ column, value.var = "time", fill = ""), caption)
}

# another package's method goes in the panel of the chebpol method with the same interpolant
scaling <- aggregated[grid == "scaling"]
scaling[, `:=`(
  size = fifelse(op == "build", n^d, m^d),
  panel = method,
  line = fifelse(package == "chebpol", paste("chebpol", version), paste0(package, "::", method))
)]
scaling[same_interpolant, panel := i.chebpol, on = .(method = other)]

plot <- ggplot2::ggplot(scaling, ggplot2::aes(size, median, color = line)) +
  ggplot2::geom_line() +
  ggplot2::geom_point(size = 1) +
  ggplot2::scale_x_log10() +
  ggplot2::scale_y_log10() +
  ggplot2::facet_wrap(ggplot2::vars(op, panel), scales = "free", nrow = 2L) +
  ggplot2::labs(x = "nodes to build on, or points to evaluate at", y = "median seconds", color = NULL) +
  ggplot2::theme_minimal() +
  ggplot2::theme(legend.position = "bottom")
plot_file <- sub("\\.csv$", ".png", file)
ggplot2::ggsave(plot_file, plot, width = 15, height = 6, dpi = 100, bg = "white")
cat("\nWrote ", plot_file, "\n", sep = "")
