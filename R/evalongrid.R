#' Evaluate a function on a grid
#'
#' Evaluate a function on a Chebyshev grid, or on a user-specified grid.
#'
#' The function `fun` should be a `function(x, ...)`, where `length(x)` equals `length(dims)` (or
#' `length(grid)`).
#'
#' If `grid` is provided, `fun` is evaluated on each point in the Cartesian product of the vectors
#' in `grid`.
#'
#' If `intervals` is not provided, it is assumed that the domain of the function is the hypercube
#' `[-1, 1] x [-1, 1] x ... x [-1, 1]`. Thus, the function is evaluated on a standard Chebyshev
#' grid.
#'
#' If `intervals` is provided, it should be a `list` with elements of length 2, providing minimum
#' and maximum for each dimension.
#'
#' The grid itself may be produced by `expand.grid(chebknots(dims, intervals))`, or
#' `expand.grid(grid)`.
#'
#' This function does the same as `apply(expand.grid(grid), 1, fun)`, but it's faster and more
#' memory-efficient for large grids because it does not actually expand the grid.
#'
#' With `vectorized = TRUE`, `fun` is called once with a matrix that has one grid point per column,
#' as in `fun(t(expand.grid(grid)))`. It must return one value per grid point, or for a vector
#' valued function a matrix with one column per grid point. The result is the same as with
#' `vectorized = FALSE`. A single call is much faster for a function that is cheap to evaluate, but
#' it expands the grid, so it needs more memory.
#'
#' @param fun (`function()`)\cr
#'   A multivariate real-valued function to be evaluated. Must be defined on the hypercube described
#'   by `intervals`.
#' @inheritParams chebknots
#' @param ... (`any`)\cr
#'   Further arguments to `fun`.
#' @param grid (`list()` | `NULL`)\cr
#'   Rather than specifying `dims` and `intervals` to get a Chebyshev grid, you may specify your own
#'   `grid` as a list of vectors whose Cartesian product will be the grid, as in
#'   `expand.grid(grid)`. Default `NULL`.
#' @param vectorized (`logical(1)`)\cr
#'   Whether `fun` is vectorized, i.e. takes a matrix with one point per column and returns the
#'   values at all of them. Default `FALSE`, which calls `fun` once per grid point.
#' @return An array with the value of `fun` on each grid point. The `dim` attribute has been
#'   appropriately set for the grid. If `fun` returns a vector, this will be the first dimension of
#'   the returned array.
#' @family Chebyshev tools
#' @export
#' @examples
#' f <- function(x) {
#'   a <- sum(x^2)
#'   ifelse(a == 0, 0, exp(-1 / a))
#' }
#' # Standard Chebyshev grid
#' evalongrid(f, dims = c(3, 5))
#' # Then Chebyshev on [0,1] x [2,3]
#' evalongrid(f, dims = c(3, 5), intervals = list(c(0, 1), c(2, 3)))
#' # And on my own grid
#' grid <- list(sort(rnorm(3)), sort(rnorm(5)))
#' evalongrid(f, grid = grid)
#' g <- ipol(f, grid = grid, method = "fh")
#' # an interpolant is vectorized, so it can be evaluated on the whole grid in one call
#' evalongrid(g, grid = grid, vectorized = TRUE, threads = 2)
#' # vector valued function
#' f <- function(x) c(prod(x), sum(x^2))
#' evalongrid(f, grid = grid)
evalongrid <- function(fun, dims, intervals = NULL, ..., grid = NULL, vectorized = FALSE) {
  assert_flag(vectorized)
  grid <- as_grid(grid) %||% chebknots(dims, intervals)
  fun <- match.fun(fun)
  if (!vectorized) {
    # the C code steps through the grid points without expanding the grid
    return(.Call(c_eval_on_grid, \(x) fun(x, ...), grid))
  }
  out_dim <- lengths(grid, use.names = FALSE)
  n_points <- prod(out_dim)
  if (n_points == 0) {
    stopf("`grid` dimension %d must have at least one point.", which.min(out_dim))
  }
  val <- fun(t(expand.grid(grid, KEEP.OUT.ATTRS = FALSE)), ...)
  if (!is.numeric(val) && !is.logical(val)) {
    stop("`fun` must return a numeric value.")
  }
  if (length(val) != n_points) {
    # a vector valued function gives a matrix with one column per grid point
    if (!is.matrix(val) || ncol(val) != n_points) {
      got <- if (is.matrix(val)) {
        sprintf("a %d x %d matrix", nrow(val), ncol(val))
      } else {
        sprintf("%.0f value%s", length(val), if (length(val) == 1L) "" else "s")
      }
      stopf(
        "`fun` must return one value or one column per grid point (%.0f) when `vectorized = TRUE`, not %s.",
        n_points,
        got
      )
    }
    out_dim <- c(nrow(val), out_dim)
  }
  val <- as_double(val)
  dim(val) <- out_dim
  val
}
