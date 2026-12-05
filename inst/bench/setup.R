# Installs every chebpol version in jobs.R's `versions` into its own library,
# inst/bench/libs/<version>, so that runtime.R can run them side by side. Rerun it after changing
# chebpol, to reinstall "dev".
#
# Run from the package root: Rscript inst/bench/setup.R
#
# The packages are installed with R CMD INSTALL and R's usual compiler flags. pkgload::load_all()
# compiles with -O0, so timings of a loaded development version are not comparable.

source("inst/bench/jobs.R")

fftw_cflags <- tryCatch(
  system2("pkg-config", c("--cflags", "fftw3"), stdout = TRUE, stderr = FALSE),
  error = \(e) "",
  warning = \(w) ""
)

install_version <- function(version, source, flags) {
  lib <- file.path("inst/bench/libs", version)
  unlink(lib, recursive = TRUE)
  dir.create(lib, recursive = TRUE)
  if (dir.exists(source)) {
    # building a tarball leaves out the object files of load_all()
    tarball <- pkgbuild::build(source, dest_path = tempdir(), vignettes = FALSE, manual = FALSE, quiet = TRUE)
    built_from <- git_sha()
  } else {
    tarball <- file.path(tempdir(), basename(source))
    utils::download.file(source, tarball, quiet = TRUE)
    built_from <- source
  }
  env <- if (nzchar(flags)) sprintf("PKG_CPPFLAGS='%s %s'", fftw_cflags, flags) else character()
  status <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "-l", shQuote(lib), shQuote(tarball)), env = env)
  if (status != 0L) {
    stop(sprintf("Can't install chebpol %s.", version))
  }
  writeLines(built_from, file.path(lib, "built-from.txt"))
}

for (i in seq_len(nrow(versions))) {
  install_version(versions$version[[i]], versions$source[[i]], versions$flags[[i]])
}
