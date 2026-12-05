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
      time_series <- function(series) {
        timings <- list()
        for (i in seq_len(nrow(series))) {
          timings[[i]] <- time_job(series[i])
          if (timings[[i]]$median > seconds_limit) {
            break
          }
        }
        cbind(series[seq_along(timings)], rbindlist(timings))
      }
      rbind(
        jobs[grid == "reference", c(.SD, time_job(.SD)), by = job_id],
        jobs[grid == "scaling", time_series(.SD), by = series],
        use.names = TRUE
      )
    },
    args = list(jobs = jobs, seconds_limit = seconds_limit),
    libpath = c(lib, .libPaths())
  )
}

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
