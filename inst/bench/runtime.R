source("inst/bench/jobs.R")

repls <- as.integer(Sys.getenv("CHEBPOL_BENCH_REPLS", "5"))
seconds_limit <- 0.1

lib_path <- function(version) file.path("inst/bench/libs", version)

run_jobs <- function(jobs, lib) {
  callr::r(
    function(jobs, seconds_limit) {
      source("inst/bench/methods.R")
      source("inst/bench/functions.R")
      time_job <- function(job) {
        options(chebpol.threads = job$threads)
        run <- timed_call(job)
        # otherwise how many of the timed calls collect garbage depends on the jobs before
        gc()
        timing <- bench::mark(
          run(),
          min_time = 0.2,
          min_iterations = 3L,
          check = FALSE,
          memory = FALSE,
          filter_gc = FALSE
        )
        as.numeric(timing$median)
      }
      # NA for the jobs of a series after the first one over the time limit
      time_series <- function(series) {
        medians <- rep(NA_real_, nrow(series))
        for (i in seq_len(nrow(series))) {
          medians[i] <- time_job(series[i])
          if (medians[i] > seconds_limit) {
            break
          }
        }
        medians
      }
      jobs[, median := time_series(.SD), by = series][!is.na(median)]
    },
    args = list(jobs = jobs, seconds_limit = seconds_limit),
    libpath = c(lib, .libPaths())
  )
}

version_jobs <- function(version) {
  if (version == "other") jobs[package != "chebpol"] else jobs[package == "chebpol"]
}

missing <- versions[!file.exists(file.path(lib_path(version), "built-from.txt")), version]
if (length(missing) > 0L) {
  stop(sprintf("Run setup.R first, to install chebpol %s.", toString(missing)))
}
dev_built_from <- readLines(file.path(lib_path("dev"), "built-from.txt"))
if (dev_built_from != source_sha()) {
  warning(sprintf(
    "The installed dev version was built from %s, not %s. Rerun setup.R.",
    dev_built_from,
    source_sha()
  ))
}

# without OpenMP every job runs on one thread; dev answers for every version, as they share the compiler flags and older
# versions have no has_openmp()
dev_openmp <- callr::r(\() chebpol::has_openmp(), libpath = c(lib_path("dev"), .libPaths()))
if (!dev_openmp) {
  message("chebpol is built without OpenMP: skipping the jobs on more than one thread.")
  jobs <- jobs[threads == 1L]
}

# the other packages run on the library of the development version
runs <- CJ(repl = seq_len(repls), version = c(versions$version, "other"), sorted = FALSE)
runs[, lib := fifelse(version == "other", "dev", version)]
results <- runs[,
  {
    message(sprintf("Repetition %d of %d: %s", repl, repls, version))
    run_jobs(version_jobs(version), lib_path(lib))
  },
  by = .(repl, version)
]
results[, `:=`(dev_built_from = dev_built_from, dev_openmp = dev_openmp, seconds_limit = seconds_limit)]
save_results(results, "runtime")
