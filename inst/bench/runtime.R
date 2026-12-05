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
      rows <- lapply(seq_len(nrow(jobs)), function(i) {
        job <- jobs[i, ]
        options(chebpol.threads = job$threads)
        setup <- setup_functions[[job$op]](job)
        timing <- bench::mark(
          do.call(run_functions[[job$op]], setup),
          min_time = 0.2,
          min_iterations = 3L,
          check = FALSE,
          filter_gc = FALSE
        )
        cbind(job, median = as.numeric(timing$median), mem_alloc = as.numeric(timing$mem_alloc))
      })
      results <- do.call(rbind, rows)
      results$openmp <- if (exists("has_openmp", asNamespace("chebpol"))) chebpol::has_openmp() else NA
      results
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

results <- list()
for (repl in seq_len(repls)) {
  message(sprintf("Repetition %d of %d", repl, repls))
  for (version in versions$version) {
    eligible <- jobs$package == "chebpol"
    if (version != "dev") {
      eligible <- eligible & vapply(jobs$minimum_version, \(v) utils::compareVersion(version, v) >= 0L, TRUE)
    }
    timings <- run_jobs(jobs[eligible, ], lib_path(version))
    timings$version <- version
    results[[length(results) + 1L]] <- cbind(timings, repl = repl)
  }
  timings <- run_jobs(jobs[jobs$package != "chebpol", ], lib_path("dev"))
  timings$version <- NA_character_
  results[[length(results) + 1L]] <- cbind(timings, repl = repl)
}
results <- do.call(rbind, results)
results$dev_built_from <- dev_built_from
save_results(results, "runtime")
