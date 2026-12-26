ipol_multilinear <- function(val, grid, ..., blend = NULL) {
  call <- sys.call(sys.parent())
  grid <- sort_grid(grid, "multilinear", sortable = is.function(val), call = call)
  if (is.function(val)) {
    val <- evalongrid(\(x) val(x, ...), grid = grid)
  }
  assert_length(val, prod(lengths(grid)), what = "grid point", call = call)
  val <- as.numeric(val)
  n_dim <- length(grid)
  blends <- c("linear", "cubic", "sigmoid", "parodic", "square")
  default_blend <- match.arg(blend, blends)
  fun <- function(x, threads = getOption("chebpol.threads"), blend = default_blend) {
    x <- as_points(x, n_dim)
    blend <- blend_types[[match.arg(blend, blends)]]
    .Call(c_eval_multilinear, x, grid, val, blend, threads)
  }
  fun <- crate(fun, grid, val, n_dim, blends, default_blend)
  new_interpolant(fun, method = "multilinear", arity = n_dim, domain = lapply(grid, range))
}
