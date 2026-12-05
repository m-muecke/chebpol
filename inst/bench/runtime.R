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
      time_job <- function(job) {
        options(chebpol.threads = job$threads)
        setup <- setup_functions[[job$op]](job)
        run <- run_functions[[job$op]]
        timing <- bench::mark(
          do.call(run, setup),
          min_time = 0.2,
          min_iterations = 3L,
          check = FALSE,
          filter_gc = FALSE
        )
        list(median = as.numeric(timing$median), mem_alloc = as.numeric(timing$mem_alloc))
      }
      jobs[, c(.SD, time_job(.SD)), by = job_id]
    },
    args = list(jobs = jobs),
    libpath = c(lib, .libPaths())
  )
}

# The jobs of the other packages, or of a chebpol version from their `minimum_version` on
version_jobs <- function(version) {
  if (version == "other") {
    return(jobs[package != "chebpol"])
  }
  chebpol_jobs <- jobs[package == "chebpol"]
  if (version == "dev") {
    return(chebpol_jobs)
  }
  chebpol_jobs[numeric_version(minimum_version) <= numeric_version(version)]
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

# Without OpenMP chebpol runs on one thread whatever `threads` says, so those jobs would only repeat
# the ones on one thread. Every version is built with the same compiler flags, so the development
# version answers for all of them; older versions have no has_openmp().
dev_openmp <- callr::r(\() chebpol::has_openmp(), libpath = c(lib_path("dev"), .libPaths()))
if (!dev_openmp) {
  message("chebpol is built without OpenMP: skipping the jobs on more than one thread.")
  jobs <- jobs[threads == 1L]
}

# Every repetition runs every chebpol version on its own library, then the other packages on the
# library of the development version
runs <- CJ(repl = seq_len(repls), version = c(versions$version, "other"), sorted = FALSE)
runs[, lib := fifelse(version == "other", "dev", version)]
results <- runs[,
  {
    message(sprintf("Repetition %d of %d: %s", repl, repls, version))
    run_jobs(version_jobs(version), lib_path(lib))
  },
  by = .(repl, version)
]
results[, `:=`(dev_built_from = dev_built_from, dev_openmp = dev_openmp)]
save_results(results, "runtime")
