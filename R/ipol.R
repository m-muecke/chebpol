#' Create an interpolating function
#'
#' Create an interpolating function from given values. Several interpolation methods are supported.
#'
#' `ipol()` is a wrapper around various interpolation methods in package chebpol. Which arguments to
#' specify depends on the method. The interpolation methods are described in `vignette("chebpol")`.
#'
#' The method `"chebyshev"` needs only the number of Chebyshev knots in each dimension. This is
#' either the `"dim"` attribute of the array `val`, or the `dims` argument if `val` is a function.
#' Also the intervals can be specified if different from `[-1, 1]`.
#'
#' The method `"uniform"` is similar to the `"chebyshev"`, but uniformly spaced knots are created.
#' The argument `intervals` generally goes with `dims` when other than standard intervals `[-1, 1]`
#' are used.
#'
#' The methods `"multilinear"`, `"fh"` (Floater-Hormann), `"stalker"`, `"hstalker"`, `"oldstalker"`,
#' and `"general"` need the argument `grid`. These are the methods which can use arbitrary Cartesian
#' grids. The stalker spline is described in `vignette("stalker")`. The Floater-Hormann method
#' (`"fh"`) also needs the `k` argument, the degree of the blending polynomials. It defaults to 4.
#' It must be between 0 and one less than the number of grid points in each dimension. Give either
#' one value for all dimensions or one value per dimension.
#'
#' The method `"oldstalker"` is an older implementation of the stalker spline with a fixed degree.
#' The degree is given by `k`, which defaults to 2, either one value for all dimensions or one value
#' per dimension. With `k = NA` the degree is chosen from the data, as with `"stalker"`.
#'
#' The method `"polyharmonic"` needs the argument `knots`. The argument `k` selects the radial basis
#' function of the distance `r` to a knot, and defaults to 3. A positive whole number gives the
#' polyharmonic kernel, `r^k` for odd `k` and `r^k * log(r)` for even `k`, so `k = 2` is the thin
#' plate spline. A negative number gives the Gaussian kernel `exp(k * r^2)`.
#'
#' The method `"polyharmonic"` can also take the
#' logical argument `normalize` for normalizing the knots to the unit hypercube. The default is
#' `NA`, which uses normalization if any of the knots are outside the unit hypercube. `normalize`
#' can also be a vector `c(a, b)`, or a matrix with columns `a` and `b` and one row per dimension,
#' in which case each coordinate is transformed as `a * (x - b)`. Also, a logical `nowarn` is
#' accepted. It is used to suppress a warning in case the system can't be solved exactly and a least
#' squares fallback method is used. Fitting solves a dense linear system with one row and column per
#' knot, so it becomes slow beyond a few thousand knots.
#'
#' The method `"simplexlinear"` needs the argument `knots`. It creates a Delaunay triangulation from
#' the knots, and does linear interpolation in each simplex by weighting the vertex values with the
#' barycentric coordinates. The triangulation needs the \CRANpkg{geometry} package.
#'
#' If knots are required, but the `grid` argument is given, knots are constructed as
#' `t(expand.grid(grid))`.
#'
#' There are also some usage examples and more in `vignette("chebpol")` and `vignette("chebusage")`.
#'
#' @param val (`array()` | `function()`)\cr
#'   Function values on a grid, or the function itself. If it is the values, the `"dim"` attribute
#'   must be appropriately set. If it is a function, it will be evaluated in the grid points.
#' @param dims (`integer()` | `NULL`)\cr
#'   The number of grid points in each dimension. Not needed if `val` is an array or `grid` is used.
#'   Default `NULL`.
#' @param intervals (`list()` | `numeric(2)` | `NULL`)\cr
#'   The lower and upper bounds, one `c(lower, upper)` pair per dimension. In one dimension the pair
#'   can be given without a list. Not used if `grid` is specified. Default `NULL`, which means
#'   `[-1, 1]` in each dimension.
#' @param grid (`list()` | `NULL`)\cr
#'   Each element is a vector of ordered grid points for a dimension. These need not be Chebyshev
#'   knots, nor evenly spaced. Default `NULL`.
#' @param knots (`matrix()` | `NULL`)\cr
#'   Each column is a point in an M-dimensional space. Default `NULL`.
#' @param k (`numeric()` | `NULL`)\cr
#'   A parameter whose meaning depends on the method: the degree of the blending polynomials for
#'   `"fh"`, the kernel for `"polyharmonic"`, and the degree of the spline for `"oldstalker"`. The
#'   other methods do not use it. Default `NULL`, which uses the default of the method, see Details.
#' @param method (`character(1)`)\cr
#'   The interpolation method to use, one of `"chebyshev"`, `"multilinear"`, `"fh"`, `"uniform"`,
#'   `"general"`, `"polyharmonic"`, `"simplexlinear"`, `"hstalker"`, `"stalker"` and
#'   `"oldstalker"`. See Details for the arguments each one needs. Default `"chebyshev"`.
#' @param ... (`any`)\cr
#'   Further arguments to the function, if `is.function(val)`. And some extra arguments for
#'   interpolant creation described in section Details.
#' @return An [interpolant], a function of `x` and `threads`. Outside the domain it still returns
#'   values, though typically poor approximations, except for `"simplexlinear"`, which returns `NA`
#'   there unless evaluated with `epol = TRUE`.
#' @export
#' @examples
#' # evenly spaced grid points
#' su <- seq(0, 1, length.out = 10)
#' # irregularly spaced grid points
#' s <- su^3
#' # create approximation on the irregularly spaced grid
#' ml1 <- ipol(exp, grid = list(s), method = "multilinear")
#' fh1 <- ipol(exp, grid = list(s), method = "fh")
#' # test it, since exp is convex, the linear approximation lies above
#' # the exp between the grid points
#' ml1(su) - exp(su)
#' fh1(su) - exp(su)
#'
#' # multidimensional approximation
#' f <- function(x) 10 / (1 + 25 * mean(x^2))
#' # a 3-dimensional 10x10x10 grid, first and third coordinate are non-uniform
#' grid <- list(s, su, sort(1 - s))
#'
#' # make multilinear, Floater-Hormann, hyperbolic stalker, Chebyshev and polyharmonic interpolants
#' ml2 <- ipol(f, grid = grid, method = "multilinear")
#' fh2 <- ipol(f, grid = grid, method = "fh")
#' hst <- ipol(f, grid = grid, method = "hstalker")
#' ch2 <- ipol(f, dims = c(10, 10, 10), intervals = list(0:1, 0:1, 0:1), method = "chebyshev")
#' knots <- matrix(runif(3 * 1000), 3)
#' ph2 <- ipol(f, knots = knots, k = 2, method = "polyharmonic")
#' # make 7 points in R3 to test them on
#' m <- matrix(runif(3 * 7), 3)
#' rbind(
#'   true = apply(m, 2, f),
#'   ml = ml2(m),
#'   fh = fh2(m),
#'   cheb = ch2(m),
#'   poly = ph2(m),
#'   hst = hst(m)
#' )
#' @examplesIf requireNamespace("geometry", quietly = TRUE)
#' # simplex linear interpolation needs the geometry package
#' sl2 <- ipol(f, knots = knots, method = "simplexlinear")
#' rbind(true = apply(m, 2, f), sl = sl2(m))
ipol <- function(
  val,
  dims = NULL,
  intervals = NULL,
  grid = NULL,
  knots = NULL,
  k = NULL,
  method = c(
    "chebyshev",
    "multilinear",
    "fh",
    "uniform",
    "general",
    "polyharmonic",
    "simplexlinear",
    "hstalker",
    "stalker",
    "oldstalker"
  ),
  ...
) {
  method <- match.arg(method)
  # function values may be logical, such as those of a predicate
  if (!is.function(val) && !is.numeric(val) && !is.logical(val)) {
    stopf("`val` must be numeric values or a function, not %s.", obj_type(val))
  }
  val <- as_double(val)
  if (!is.null(dims) && (!is_whole(dims) || any(dims < 1))) {
    stop("`dims` must be positive whole numbers.")
  }
  grid <- as_grid(grid)
  for (axis in grid) {
    if (!all(is.finite(axis))) {
      stop("`grid` must not contain missing or infinite values.")
    }
  }
  switch(
    method,
    chebyshev = {
      if (is.function(val) && is.null(dims)) {
        stop("`dims` must be given when `val` is a function.")
      }
      if (!is.function(val) && is.null(dim(val)) && !is.null(dims)) {
        dim(val) <- dims
      }
      ipol_chebyshev(val = val, dims = dims, intervals = intervals, ...)
    },
    multilinear = {
      assert_grid(grid, method, min_points = 2L)
      ipol_multilinear(val = val, grid = grid, ...)
    },
    simplexlinear = {
      if (is.null(knots) && is.null(grid)) {
        stop("`knots` or `grid` must be given for method = \"simplexlinear\".")
      }
      knots <- as_knots(knots) %||% grid_knots(grid)
      ipol_simplexlinear(val = val, knots = knots, ...)
    },
    fh = {
      assert_grid(grid, method)
      k <- k %||% pmin(4L, lengths(grid) - 1L)
      if (!length(k) %in% c(1L, length(grid))) {
        stopf(
          "`k` must have length 1%s, not %d.",
          if (length(grid) > 1L) sprintf(" or %d", length(grid)) else "",
          length(k)
        )
      }
      k <- rep_len(k, length(grid))
      if (!is_whole(k) || any(k < 0 | k > lengths(grid) - 1L)) {
        stop("`k` must be whole numbers between 0 and one less than the number of grid points in each dimension.")
      }
      ipol_fh(val = val, grid = grid, k = k, ...)
    },
    uniform = {
      if (is.function(val) && is.null(dims)) {
        stop("`dims` must be given when `val` is a function.")
      }
      if (is.null(intervals) && !is.null(grid)) {
        intervals <- lapply(grid, range)
        warning("`intervals` not given, using the range of `grid`.")
      }
      if (!is.function(val) && is.null(dim(val)) && !is.null(dims)) {
        dim(val) <- dims
      }
      ipol_uniform(val = val, dims = dims, intervals = intervals, ...)
    },
    general = {
      assert_grid(grid, method)
      ipol_general(val = val, grid = grid, ...)
    },
    polyharmonic = {
      if (is.null(knots) && is.null(grid)) {
        stop("`knots` or `grid` must be given for method = \"polyharmonic\".")
      }
      knots <- as_knots(knots) %||% grid_knots(grid)
      k <- k %||% 3
      ipol_polyharmonic(val = val, knots = knots, k = k, ...)
    },
    oldstalker = {
      assert_grid(grid, method, min_points = 2L)
      k <- k %||% 2
      ipol_oldstalker(val = val, grid = grid, k = k, ...)
    },
    hstalker = ,
    stalker = {
      assert_grid(grid, method, min_points = 2L)
      ipol_stalker(val = val, grid = grid, method = method, ...)
    }
  )
}
