# Times the jobs in jobs.R with bench::mark(): the chebpol methods in every installed version, and
# the other packages once. Each version runs in a fresh R process per repetition, with its library
# from setup.R first on the library path, and the versions take turns within each repetition.
# Writes inst/bench/results/runtime_<time>.csv, one row per job, version and repetition.
#
# Run from the package root after setup.R: Rscript inst/bench/runtime.R
# Set CHEBPOL_BENCH_REPLS to change the number of repetitions, 5 by default.

source("inst/bench/jobs.R")

repls <- as.integer(Sys.getenv("CHEBPOL_BENCH_REPLS", "5"))

lib_path <- function(version) file.path("inst/bench/libs", version)

# Times the jobs in a fresh R process that loads chebpol from lib
run_jobs <- function(jobs, lib) {
  callr::r(
    function(jobs) {
      source("inst/bench/methods.R")
      source("inst/bench/functions.R")
      timings <- rbindlist(lapply(seq_len(nrow(jobs)), function(i) {
        job <- jobs[i]
        options(chebpol.threads = job$threads)
        setup <- setup_functions[[job$op]](job)
        timing <- bench::mark(
          do.call(run_functions[[job$op]], setup),
          min_time = 0.2,
          min_iterations = 3L,
          check = FALSE,
          filter_gc = FALSE
        )
        data.table(median = as.numeric(timing$median), mem_alloc = as.numeric(timing$mem_alloc))
      }))
      openmp <- if (exists("has_openmp", asNamespace("chebpol"))) chebpol::has_openmp() else NA
      data.table(jobs, timings, openmp = openmp)
    },
    args = list(jobs = jobs),
    libpath = c(lib, .libPaths())
  )
}

installed <- file.exists(file.path(lib_path(versions$version), "built-from.txt"))
if (!all(installed)) {
  stop(sprintf("Run setup.R first, to install chebpol %s.", paste(versions$version[!installed], collapse = ", ")))
}
dev_built_from <- readLines(file.path(lib_path("dev"), "built-from.txt"))
if (dev_built_from != git_sha()) {
  warning(sprintf("The installed dev version was built from %s, not %s. Rerun setup.R.", dev_built_from, git_sha()))
}

# The chebpol jobs each version runs
version_jobs <- function(version) {
  chebpol_jobs <- jobs[package == "chebpol"]
  if (version == "dev") {
    return(chebpol_jobs)
  }
  chebpol_jobs[vapply(minimum_version, \(v) utils::compareVersion(version, v) >= 0L, TRUE)]
}

results <- list()
for (repl in seq_len(repls)) {
  message(sprintf("Repetition %d of %d", repl, repls))
  for (version in versions$version) {
    timings <- run_jobs(version_jobs(version), lib_path(version))
    results[[length(results) + 1L]] <- data.table(version = version, repl = repl, timings)
  }
  timings <- run_jobs(jobs[package != "chebpol"], lib_path("dev"))
  results[[length(results) + 1L]] <- data.table(version = NA_character_, repl = repl, timings)
}
results <- rbindlist(results)
results[, dev_built_from := dev_built_from]
save_results(results, "runtime")
