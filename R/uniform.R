# Maps a uniform grid on [-1, 1] onto the Chebyshev knots. The n uniform grid points are
# -1 + 2 * j / (n - 1) and the Chebyshev knots are cos(pi * (j + 0.5) / n), for j = 0, ..., n - 1.
# Eliminating j gives:
uniform_to_chebyshev <- function(x, n) sinpi(0.5 * x * (1 - n) / n)

ipol_uniform <- function(val, dims, intervals, ...) {
  if (is.function(val)) {
    intervals <- as_intervals(intervals, length(dims))
    grid <- if (is.null(intervals)) {
      lapply(dims, \(d) seq(-1, 1, length.out = d))
    } else {
      Map(\(d, i) seq(i[1L], i[2L], length.out = d), dims, intervals)
    }
    val <- evalongrid(val, ..., grid = grid)
    if (length(dim(val)) != length(dims)) {
      stopf("The function `val` must return a single number, not %d values.", dim(val)[1L])
    }
    names(dim(val)) <- names(dims)
  }
  val <- as.array(val)
  dims <- dim(val)
  n_dim <- length(dims)
  intervals <- as_intervals(intervals, n_dim)
  coef <- chebcoef(val)
  to_unit <- interval_map(intervals)
  # `dims` recycles down the columns of x
  map <- crate(function(x) uniform_to_chebyshev(to_unit(x), dims), to_unit, dims)
  fun <- function(x, threads = getOption("chebpol.threads")) {
    x <- as_points(x, n_dim)
    .Call(c_eval_chebyshev, map(x), coef, threads)
  }
  domain <- stats::setNames(intervals %||% rep(list(c(-1, 1)), n_dim), names(intervals) %||% names(dims))
  new_interpolant(crate(fun, coef, map, n_dim), method = "uniform", arity = n_dim, domain = domain)
}
