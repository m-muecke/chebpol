ipol_fh <- function(val, grid, k, ...) {
  call <- sys.call(sys.parent())
  if (is.function(val)) {
    val <- evalongrid(\(x) val(x, ...), grid = grid)
  }
  dims <- lengths(grid, use.names = FALSE)
  if (!is.array(val)) {
    assert_length(val, prod(dims), what = "grid point", call = call)
    dim(val) <- dims
  } else if (!identical(unname(dim(val)), dims)) {
    stopf(
      "`val` must have dimensions %s to match `grid`, not %s.",
      paste(dims, collapse = " x "),
      paste(dim(val), collapse = " x "),
      call = call
    )
  }
  # calculate weights, formula 18 in Floater & Hormann, in C, parallelized
  weights <- .Call(c_fh_weights, grid, k, getOption("chebpol.threads"))
  n_dim <- length(grid)
  fun <- function(x, threads = getOption("chebpol.threads")) {
    x <- as_points(x, n_dim)
    .Call(c_eval_fh, x, grid, val, weights, threads)
  }
  new_interpolant(crate(fun, val, grid, weights, n_dim), method = "fh", arity = n_dim, domain = lapply(grid, range))
}
