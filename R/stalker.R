# The powers of the grid spacings and the inverse determinants that the old stalker evaluation uses
oldstalker_precomp <- function(dmin, dplus, degree) {
  powmin <- Map(`^`, dmin, degree)
  powplus <- Map(`^`, dplus, degree)
  inv_det <- Map(\(dm, dp, pm, pp) 1 / (dm * pp + dp * pm), dmin, dplus, powmin, powplus)
  list(inv_det = inv_det, pmin = powmin, pplus = powplus)
}

ipol_oldstalker <- function(val, grid, degree, ..., blend = NULL) {
  if (any(vapply(grid, is.unsorted, logical(1L)))) {
    if (!is.function(val)) {
      stop("`grid` must be increasing for method = \"oldstalker\".")
    }
    grid <- lapply(grid, sort)
  }
  if (is.function(val)) {
    val <- evalongrid(val, grid = grid, ...)
  }
  n <- prod(lengths(grid))
  if (length(val) != n) {
    stopf("`val` must have one value per grid point (%d), not %d.", n, length(val))
  }

  default_degree <- rep_len(as.numeric(degree), length(grid))
  # relative to the extent of the grid, so that it does not depend on its scale
  uniform <- vapply(grid, \(x) all(abs(diff(x, differences = 2L)) < 1e-8 * diff(range(x))), logical(1L))
  # precompute distance between grid points
  dmin <- lapply(grid, \(x) c(NaN, diff(x)))
  dplus <- lapply(dmin, \(x) c(x[-1L], NaN))
  val <- as.numeric(val)
  stalker <- c(list(val = val, grid = grid), oldstalker_precomp(dmin, dplus, default_degree), uniform = list(uniform))

  if (!has_gsl() && any(is.na(default_degree) & !uniform)) {
    stop("`k = NA` on a non-uniform grid requires chebpol built with GSL.")
  }

  n_dim <- length(grid)
  blends <- c("linear", "cubic", "sigmoid", "parodic", "square")
  default_blend <- match.arg(blend, blends)
  fun <- function(x, threads = getOption("chebpol.threads"), degree = default_degree, blend = default_blend) {
    x <- as_points(x, n_dim)
    blend <- blend_types[[match.arg(blend, blends)]]
    if (!identical(degree, default_degree)) {
      degree <- rep_len(as.numeric(degree), length(grid))
      if (!has_gsl() && any(is.na(degree) & !uniform)) {
        stop("`degree = NA` on a non-uniform grid requires chebpol built with GSL.")
      }
      stalker <- c(list(val = val, grid = grid), oldstalker_precomp(dmin, dplus, degree), uniform = list(uniform))
    }
    .Call(c_eval_oldstalker, x, stalker, degree, blend, as.integer(threads))
  }
  fun <- crate(fun, default_degree, grid, val, uniform, dmin, dplus, stalker, n_dim, blends, default_blend)
  new_interpolant(fun, method = "oldstalker", arity = n_dim, domain = lapply(grid, range))
}

ipol_stalker <- function(val, grid, ..., blend = NULL, method = "stalker") {
  if (any(vapply(grid, is.unsorted, logical(1L)))) {
    if (!is.function(val)) {
      stopf("`grid` must be increasing for method = \"%s\".", method)
    }
    grid <- lapply(grid, sort)
  }
  if (is.function(val)) {
    val <- evalongrid(val, grid = grid, ...)
  }
  stalker <- switch(
    method,
    stalker = .Call(c_make_stalker, val, grid),
    hstalker = .Call(c_make_hstalker, val, grid)
  )
  n_dim <- length(grid)
  blends <- c("cubic", "linear", "sigmoid", "parodic", "square", "mean")
  default_blend <- match.arg(blend, blends)
  fun <- function(x, threads = getOption("chebpol.threads"), blend = default_blend) {
    x <- as_points(x, n_dim)
    blend <- blend_types[[match.arg(blend, blends)]]
    threads <- as.integer(threads)
    switch(
      method,
      stalker = .Call(c_eval_stalker, x, stalker, blend, threads),
      hstalker = .Call(c_eval_hstalker, x, stalker, blend, threads)
    )
  }
  fun <- crate(fun, stalker, method, n_dim, blends, default_blend)
  new_interpolant(fun, method = method, arity = n_dim, domain = lapply(grid, range))
}
