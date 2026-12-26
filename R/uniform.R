# Maps a uniform grid on [-1, 1] onto the Chebyshev knots. The n uniform grid points are
# -1 + 2 * j / (n - 1) and the Chebyshev knots are cos(pi * (j + 0.5) / n), for j = 0, ..., n - 1.
# Eliminating j gives:
uniform_to_chebyshev <- function(x, n) sinpi(0.5 * x * (1 - n) / n)

ipol_uniform <- function(val, dims, intervals, ...) {
  call <- sys.call(sys.parent())
  if (is.function(val)) {
    intervals <- as_intervals(intervals, length(dims), call = call)
    grid <- if (is.null(intervals)) {
      lapply(dims, \(d) seq(-1, 1, length.out = d))
    } else {
      Map(\(d, i) seq(i[1L], i[2L], length.out = d), dims, intervals)
    }
    val <- evalongrid(\(x) val(x, ...), grid = grid)
    if (length(dim(val)) != length(dims)) {
      stopf("The function `val` must return a single number, not %d values.", dim(val)[1L], call = call)
    }
    names(dim(val)) <- names(dims)
  }
  val <- as.array(val)
  dims <- dim(val)
  n_dim <- length(dims)
  intervals <- as_intervals(intervals, n_dim, call = call)
  coef <- chebcoef(val)
  to_unit <- interval_map(intervals)
  # `dims` recycles down the columns of x
  map <- crate(\(x) uniform_to_chebyshev(to_unit(x), dims), to_unit, dims)
  fun <- chebyshev_evaluator(coef, map, n_dim)
  domain <- stats::setNames(intervals %||% rep(list(c(-1, 1)), n_dim), names(intervals) %||% names(dims))
  new_interpolant(fun, method = "uniform", arity = n_dim, domain = domain)
}
