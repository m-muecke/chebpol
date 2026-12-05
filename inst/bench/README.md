# Benchmarks

Scripts that compare chebpol with other R interpolation packages, and chebpol's versions with each other. They are not part of the built package. Run them from the package root.

## Files

- `methods.R`: test functions, node sets, and each interpolation method of chebpol, stats, pracma, fields and interp behind one interface. Shared by the other scripts.
- `jobs.R`: what to benchmark. `versions` lists the chebpol versions under test and `jobs` the grid of methods, dimensions, sizes and threads.
- `functions.R`: the benchmarked operations, `build` and `eval`, as `setup_<op>()` (untimed fixtures) and `run_<op>()` (the timed call). A method without a separate build step, such as `stats::approx()`, is only evaluated.
- `setup.R`: installs every version in `versions` into its own library in `libs/`. Rerun it after changing chebpol; `runtime.R` warns if the installed development version is older than the package source.
- `runtime.R`: times every job with `bench::mark()`, each version in a fresh R process per repetition, and writes `results/runtime_<time>.csv`. If chebpol is built without OpenMP, as with Apple's compiler, it skips the jobs on more than one thread, which would run on one.
- `results.R`: summarizes the latest runtime results.
- `accuracy.R`: the maximum and RMS error of every method on smooth, Runge and kinked test functions, and how closely methods that compute the same interpolant agree. Writes `results/accuracy_<time>.csv` and `results/agreement_<time>.csv`.

## Running

```sh
Rscript inst/bench/setup.R
Rscript inst/bench/runtime.R
Rscript inst/bench/results.R
Rscript -e 'devtools::load_all(); source("inst/bench/accuracy.R")'
```

The scripts need bench, callr, data.table (>= 1.16.0, for `rowwiseDT()`), fields, geometry, interp, knitr, pkgbuild, pracma and withr. chebpol itself does not have to be installed: `setup.R` installs it. Timings depend on the machine, so every results file records the CPU, the number of cores, the R version and the git commit that last changed the source of the development version.
