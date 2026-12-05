source("inst/bench/methods.R")

files <- sort(list.files("inst/bench/results", "^runtime_.*\\.csv$", full.names = TRUE))
if (length(files) == 0L) {
  stop("Run runtime.R first.")
}
file <- files[[length(files)]]
results <- fread(file, colClasses = list(character = "version"))

aggregated <- results[,
  .(median = stats::median(median), mad = stats::mad(median)),
  by = .(grid, version, job_id, package, name, label, op, fun, d, n, m, threads)
]
# in the order of methods.R, where a chebpol method is followed by the other package with the same interpolant
aggregated[, label := factor(label, levels = unique(methods$label))]

format_time <- function(x) format(bench::as_bench_time(x))
print_table <- function(x, caption) {
  cat("\n", caption, sep = "")
  print(knitr::kable(x, col.names = sub("^label$", "method", names(x)), align = fifelse(names(x) == "label", "l", "r")))
}

machine <- results[1L]
cat(sprintf("%s\n%s, %d cores, R %s\n", file, machine$cpu, machine$cores, machine$r_version))
if (!machine$dev_openmp) {
  cat("chebpol was built without OpenMP, so there are no timings on more than one thread.\n")
}

reference <- aggregated[grid == "reference"]
reference[, time := format_time(median)]

# speedup of the development version over each version
chebpol <- reference[version != "other"]
chebpol[, speedup := sprintf("%.1fx", median / median[version == "dev"]), by = job_id]
wide <- dcast(chebpol, d + fun + op + label + n + threads ~ version, value.var = c("time", "speedup"), fill = "")
wide[, speedup_dev := NULL]
setnames(wide, \(x) sub("^speedup_", "speedup vs ", sub("^time_", "", x)))
print_table(wide, "chebpol versions")

# the development version against the other packages
others <- reference[version %chin% c("dev", "other") & threads == 1L]
others[, column := sprintf("%s, n = %d", op, n)]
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
  panel = name,
  line = fifelse(package == "chebpol", paste("chebpol", version), paste0(package, "::", name))
)]
scaling[same_interpolant, panel := i.chebpol, on = .(name = other)]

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
