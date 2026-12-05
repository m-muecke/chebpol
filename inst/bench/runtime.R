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

# Times the jobs in a fresh R process that loads chebpol from lib. Grouping by every column makes
# each job a group, and .BY the job as a list.
run_jobs <- function(jobs, lib) {
  callr::r(
    function(jobs) {
      source("inst/bench/methods.R")
      source("inst/bench/functions.R")
      time_job <- function(job) {
        options(chebpol.threads = job$threads)
        setup <- setup_functions[[job$op]](job)
        timing <- bench::mark(
          do.call(run_functions[[job$op]], setup),
          min_time = 0.2,
          min_iterations = 3L,
          check = FALSE,
          filter_gc = FALSE
        )
        list(median = as.numeric(timing$median), mem_alloc = as.numeric(timing$mem_alloc))
      }
      timings <- jobs[, time_job(.BY), by = names(jobs)]
      timings[, openmp := if (exists("has_openmp", asNamespace("chebpol"))) chebpol::has_openmp() else NA]
    },
    args = list(jobs = jobs),
    libpath = c(lib, .libPaths())
  )
}

# The jobs of a chebpol version from its `minimum_version` on, or for NA those of the other packages
version_jobs <- function(version) {
  if (is.na(version)) {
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
if (dev_built_from != git_sha()) {
  warning(sprintf("The installed dev version was built from %s, not %s. Rerun setup.R.", dev_built_from, git_sha()))
}

# Every repetition runs every version, then the other packages (version NA) on the dev library
runs <- CJ(repl = seq_len(repls), version = c(versions$version, NA_character_), sorted = FALSE)
results <- runs[,
  {
    message(sprintf("Repetition %d of %d: %s", repl, repls, fcoalesce(version, "other packages")))
    run_jobs(version_jobs(version), lib_path(fcoalesce(version, "dev")))
  },
  by = .(repl, version)
]
results[, dev_built_from := dev_built_from]
save_results(results, "runtime")
