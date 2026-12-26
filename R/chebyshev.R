# Maps points from `intervals` into [-1, 1]. The per-dimension vectors recycle down the columns of a matrix of points.
interval_map <- function(intervals) {
  if (is.null(intervals)) {
    return(identity)
  }
  mid <- vapply(intervals, mean, numeric(1L))
  scale <- vapply(intervals, \(x) 2 / diff(x), numeric(1L))
  crate(\(x) (x - mid) * scale, mid, scale)
}

# The Chebyshev knots of order n on an interval
chebyshev_knots_1d <- function(n, interval = NULL) {
  kn <- cospi((seq_len(n) - 0.5) / n)
  if (is.null(interval)) {
    return(kn)
  }
  kn * diff(interval) / 2 + mean(interval)
}

#' Create a Chebyshev grid
#'
#' Create a Chebyshev grid on a hypercube.
#'
#' If `intervals` is not provided, it is assumed that the domain of the function in each dimension
#' is `[-1, 1]`. Thus, standard Chebyshev knots are produced. If `dims` is of length 1, `intervals`
#' may be a vector of length 2 rather than a list with a vector of length 2.
#'
#' @param dims (`integer()`)\cr
#'   The number of grid points in each dimension. A dimension with `n` points gives a Chebyshev
#'   polynomial of degree `n - 1`.
#' @param intervals (`list()` | `numeric(2)` | `NULL`)\cr
#'   The lower and upper bounds of the hypercube, one `c(lower, upper)` pair per dimension. In one
#'   dimension the pair can be given without a list. Default `NULL`, which means `[-1, 1]` in each
#'   dimension.
#' @return A list with one numeric vector per dimension, named like `dims`. Each vector holds the
#'   Chebyshev knots of that dimension. Their Cartesian product, as in `expand.grid()`, is the
#'   Chebyshev grid.
#' @family Chebyshev tools
#' @export
#' @examples
#' # Standard knots for degree 3
#' chebknots(4)
#' # Knots in the interval [2, 3] for degree 3
#' chebknots(4, intervals = c(2, 3))
#' # Multivariate knots
#' chebknots(c(x = 3, y = 4, z = 3))
#' # Multivariate grid
#' head(expand.grid(chebknots(c(x = 3, y = 4, z = 5), list(c(1, 3), c(4, 6), c(800, 900)))))
chebknots <- function(dims, intervals = NULL) {
  if (!is_whole(dims) || any(dims < 0)) {
    stop("`dims` must be non-negative whole numbers.")
  }
  if (is.null(intervals)) {
    return(lapply(dims, chebyshev_knots_1d))
  }
  intervals <- as_intervals(intervals, length(dims), what = "dims")
  Map(chebyshev_knots_1d, dims, intervals)
}

#' Compute Chebyshev coefficients given values on a Chebyshev grid
#'
#' Compute the multivariate Chebyshev coefficients, given values on a Chebyshev grid.
#'
#' If `val` has no `dim` attribute, it is assumed to be one-dimensional with length `length(val)`.
#'
#' If chebpol was compiled without FFTW, running `chebcoef()` on large grids may be slow and
#' memory-demanding.
#'
#' @param val (`array()` | `numeric()`)\cr
#'   Function values on a Chebyshev grid. The `dim` attribute must be appropriately set. If not set,
#'   it is assumed to be one-dimensional.
#' @param dct (`logical(1)`)\cr
#'   Since the Chebyshev coefficients are closely related to the DCT-II transform of `val`, the
#'   non-normalized real-even DCT-II coefficients may be retrieved instead. I.e. those from
#'   `FFTW_REDFT10` in each dimension. This is not used anywhere in the package, it is merely
#'   provided as a convenience for those who might need it. Default `FALSE`.
#' @return An array of Chebyshev coefficients for an interpolating Chebyshev polynomial.
#' @seealso [has_fftw()]
#' @family Chebyshev tools
#' @export
#' @examples
#' # Coefficients for a 2x3x4 grid
#' a <- array(rnorm(24), dim = c(2, 3, 4))
#' chebcoef(a)
chebcoef <- function(val, dct = FALSE) {
  assert_numeric(val, what = "vector or array")
  assert_flag(dct)
  val <- as_double(as.array(val))
  .Call(c_chebyshev_coef, val, dct, getOption("chebpol.threads"))
}

#' Evaluate a Chebyshev interpolation in a point
#'
#' Given Chebyshev coefficients, evaluate the interpolation in a point.
#'
#' @param x (`numeric()` | `matrix()`)\cr
#'   The point to evaluate, or a matrix of column vectors.
#' @param coef (`array()` | `numeric()`)\cr
#'   The Chebyshev coefficients. Typically from a call to [chebcoef()], possibly modified. A vector
#'   without a `dim` attribute is treated as one-dimensional.
#' @inheritParams chebknots
#' @inheritParams interpolant
#' @return A numeric. The interpolated value.
#' @family Chebyshev tools
#' @export
#' @examples
#' # make a function which is known to be unsuitable for Chebyshev approximation
#' f <- function(x) sign(x)
#' # make a standard Chebyshev interpolation
#' ch <- ipol(f, dims = 50, method = "chebyshev")
#' # then do a truncated interpolation
#' val <- evalongrid(f, 50)
#' coef <- chebcoef(val)
#' # truncate the high frequencies
#' coef[-(1:10)] <- 0
#' # make a truncated approximation
#' tch <- Vectorize(\(x) chebeval(x, coef))
#' # make a lower degree also
#' ch2 <- ipol(f, dims = 10, method = "chebyshev")
#' # plot the functions
#' s <- seq(-1, 1, length.out = 400)
#' plot(s, ch(s), col = "red", type = "l")
#' lines(s, tch(s), col = "blue")
#' lines(s, f(s))
#' lines(s, ch2(s), col = "green")
chebeval <- function(x, coef, intervals = NULL, threads = getOption("chebpol.threads")) {
  assert_numeric(x)
  assert_numeric(coef, what = "vector or array")
  x <- as_double(x)
  coef <- as_double(as.array(coef))
  intervals <- as_intervals(intervals, length(dim(coef)), what = "coef")
  map <- interval_map(intervals)
  .Call(c_eval_chebyshev, map(x), coef, threads)
}

chebyshev_evaluator <- function(coef, map, n_dim) {
  fun <- function(x, threads = getOption("chebpol.threads")) {
    x <- as_points(x, n_dim)
    .Call(c_eval_chebyshev, map(x), coef, threads)
  }
  crate(fun, coef, map, n_dim)
}

ipol_chebyshev <- function(val, dims, intervals, ...) {
  call <- sys.call(sys.parent())
  if (is.function(val)) {
    intervals <- as_intervals(intervals, length(dims), what = "dims", call = call)
    val <- evalongrid(\(x) val(x, ...), dims, intervals)
    if (length(dim(val)) != length(dims)) {
      stopf("The function `val` must return a single number, not %d values.", dim(val)[1L], call = call)
    }
    names(dim(val)) <- names(dims)
  }
  val <- as.array(val)
  n_dim <- length(dim(val))
  intervals <- as_intervals(intervals, n_dim, call = call)
  coef <- chebcoef(val)
  map <- interval_map(intervals)
  fun <- chebyshev_evaluator(coef, map, n_dim)
  domain <- stats::setNames(intervals %||% rep(list(c(-1, 1)), n_dim), names(intervals) %||% names(dim(val)))
  new_interpolant(fun, method = "chebyshev", arity = n_dim, domain = domain)
}

# Interpolate on a Cartesian grid that is not a Chebyshev grid. `val` holds the function values in
# the order of expand.grid(grid), and each grid dimension, increasing or decreasing, is mapped onto
# the Chebyshev knots in [-1, 1]. This may be less accurate than a Chebyshev interpolation.
ipol_general <- function(val, grid, ...) {
  call <- sys.call(sys.parent())
  if (is.function(val)) {
    val <- evalongrid(\(x) val(x, ...), grid = grid)
  }
  assert_length(val, prod(lengths(grid)), what = "grid point", call = call)
  dim(val) <- lengths(grid)

  intervals <- lapply(grid, range)
  # create monotone splines with splinefun, method hyman, which gives NA for a single grid point.
  # That point maps onto the single Chebyshev knot, 0.
  maps <- Map(
    \(axis, knots) if (length(axis) == 1L) crate(\(x) 0 * x) else stats::splinefun(axis, knots, method = "hyman"),
    grid,
    chebknots(dim(val))
  )
  map <- crate(
    function(x) {
      if (!is.matrix(x)) {
        return(vapply(seq_along(maps), \(i) maps[[i]](x[i]), numeric(1L)))
      }
      for (i in seq_along(maps)) {
        x[i, ] <- maps[[i]](x[i, ])
      }
      x
    },
    maps
  )
  coef <- chebcoef(val)
  n_dim <- length(grid)
  fun <- chebyshev_evaluator(coef, map, n_dim)
  new_interpolant(fun, method = "general", arity = n_dim, domain = intervals)
}
