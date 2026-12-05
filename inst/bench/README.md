# Benchmarks

Scripts that compare chebpol with other R interpolation packages, and chebpol's versions with each other. They are not part of the built package. Run them from the package root.

## Files

- `methods.R`: test functions, node sets, test points, and each interpolation method of chebpol, stats, pracma, fields and interp behind one interface. Shared by the other scripts. The test points are an unsorted tensor grid within [-0.95, 0.95] on each axis, as pracma does not evaluate outside its nodes. `pracma::barylag2d()` evaluates them as a grid, the other methods one by one.
- `jobs.R`: what to benchmark. `versions` lists the chebpol versions under test and `jobs` the grid of methods, dimensions, sizes and threads: a reference grid of a few sizes, and a scaling grid of growing numbers of nodes and evaluation points.
- `functions.R`: `timed_call()`, which builds the fixtures of a job, untimed, and returns the call that is timed: fitting the Runge function for `build`, and evaluating the fitted method for `eval`. A method without a separate build step, such as `stats::approx()`, is only evaluated.
- `setup.R`: installs every version in `versions` into its own library in `libs/`. The versions are installed, not loaded, as `pkgload::load_all()` compiles with `-O0`. Rerun it after changing chebpol; `runtime.R` warns if the installed development version was built from another state of the package source.
- `runtime.R`: times every job with `bench::mark()`, each version in a fresh R process per repetition, and writes `results/runtime_<time>.csv`, one row per job, version and repetition. `CHEBPOL_BENCH_REPLS` sets the number of repetitions, 5 by default. A scaling series stops at the first size that takes longer than 0.1 seconds, so a version or a repetition can stop at a different size than another. If chebpol is built without OpenMP, as by default on macOS, it skips the jobs on more than one thread, which would run on one.
- `results.R`: summarizes the latest runtime results: tables for the reference grid, and `results/runtime_<time>.png`, a plot of the time against the size, for the scaling grid. Times are the median over the repetitions of the median time of each repetition.
- `accuracy.R`: the maximum and RMS error of every method on smooth, Runge and kinked test functions, and how closely methods that compute the same interpolant agree. The errors are those at the test points, so they leave out the boundary of the domain, where some methods are less accurate. Writes `results/accuracy_<time>.csv` and `results/agreement_<time>.csv`.

## Running

```sh
Rscript inst/bench/setup.R
Rscript inst/bench/runtime.R
Rscript inst/bench/results.R
Rscript -e 'devtools::load_all(); source("inst/bench/accuracy.R")'
```

## Extending

- A new chebpol version: add a row to `versions` in `jobs.R` and rerun `setup.R`.
- A new method: add a `method()` to `methods.R`, and a row to `same_interpolant` if another package computes the same interpolant.
- A new size: add a row to `reference`, `eval_scaling` or `build_scaling` in `jobs.R`. Methods on scattered knots are left out of sizes with more than 1100 knots.

## Requirements

The scripts need bench, callr, data.table (>= 1.17.0, for `rowwiseDT()`), devtools, fields, geometry, ggplot2, interp, knitr, pkgbuild, pracma and withr. chebpol itself does not have to be installed: `setup.R` installs it. Timings depend on the machine, so every results file records the CPU, the number of cores, the R version and the git commit that last changed the source of the development version, with a hash of any uncommitted changes.
