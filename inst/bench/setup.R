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
    built_from <- source_sha()
  } else {
    tarball <- file.path(tempdir(), basename(source))
    utils::download.file(source, tarball, quiet = TRUE)
    built_from <- source
  }
  # 2.1-2's Makevars leaves out FFTW's include path
  cppflags <- if (nzchar(flags)) paste(fftw_cflags, flags) else ""
  # a user Makevars is read after the package's own, so the flags are appended even if that sets PKG_CPPFLAGS
  withr::with_makevars(
    c(PKG_CPPFLAGS = cppflags),
    assignment = "+=",
    callr::rcmd("INSTALL", c("-l", lib, tarball), show = TRUE, fail_on_status = TRUE)
  )
  writeLines(built_from, file.path(lib, "built-from.txt"))
}

for (i in seq_len(nrow(versions))) {
  do.call(install_version, versions[i])
}
