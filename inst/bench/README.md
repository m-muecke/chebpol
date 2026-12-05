# Benchmarks

Scripts that compare chebpol with other R interpolation packages, and chebpol's versions with each other. They are not part of the built package. Run them from the package root.

## Files

- `methods.R`: test functions, node sets, and each interpolation method of chebpol, stats, pracma, fields and interp behind one interface. Shared by the other scripts.
- `jobs.R`: what to benchmark. `versions` lists the chebpol versions under test and `jobs` the grid of methods, dimensions, sizes and threads.
- `functions.R`: the benchmarked operations, `build` and `eval`, as `setup_<op>()` (untimed fixtures) and `run_<op>()` (the timed call).
- `setup.R`: installs every version in `versions` into its own library in `libs/`. Rerun it after changing chebpol.
- `runtime.R`: times every job with `bench::mark()`, each version in a fresh R process per repetition, and writes `results/runtime_<time>.csv`.
- `results.R`: summarizes the latest runtime results.
- `accuracy.R`: the maximum and RMS error of every method on smooth, Runge and kinked test functions, and how closely methods that compute the same interpolant agree. Writes `results/accuracy_<time>.csv` and `results/agreement_<time>.csv`.

## Running

```sh
Rscript inst/bench/setup.R
Rscript inst/bench/runtime.R
Rscript inst/bench/results.R
Rscript -e 'devtools::load_all(); source("inst/bench/accuracy.R")'
```

The scripts need bench, callr, data.table (>= 1.16.0, for `rowwiseDT()`), fields, geometry, interp, pkgbuild and pracma. Timings depend on the machine, so every results file records the CPU, the number of cores, the R version and the git commit the development version was built from.
