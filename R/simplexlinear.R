ipol_simplexlinear <- function(val, knots, ..., blend = NULL) {
  call <- sys.call(sys.parent())
  if (!requireNamespace("geometry", quietly = TRUE)) {
    stopf("method = \"simplexlinear\" requires the geometry package.", call = call)
  }
  if (is.function(val)) {
    val <- apply(knots, 2L, \(x) val(x, ...))
  }
  assert_length(val, ncol(knots), what = "knot", call = call)
  val <- as_double(val)
  dtri <- t(geometry::delaunayn(t(knots), options = "Qt Pp"))
  if (length(dtri) == 0L) {
    stopf("Can't triangulate `knots` for method = \"simplexlinear\".", call = call)
  }
  # For fast evaluation: For each simplex, we precompute the LU-factorization
  # needed for transforming to barycentric coordinates. These are used for finding the right simplex.
  simplices <- .Call(c_make_simplexlinear, dtri, knots, getOption("chebpol.threads"))
  n_dim <- nrow(knots)
  blends <- c("linear", "cubic", "sigmoid", "parodic", "square", "mean")
  default_blend <- match.arg(blend, blends)
  fun <- function(x, threads = getOption("chebpol.threads"), epol = FALSE, blend = default_blend) {
    x <- as_points(x, n_dim)
    assert_flag(epol)
    blend <- blend_types[[match.arg(blend, blends)]]
    .Call(c_eval_simplexlinear, x, knots, dtri, simplices, val, epol, blend, threads)
  }
  fun <- crate(fun, knots, dtri, simplices, val, n_dim, blends, default_blend)
  new_interpolant(fun, method = "simplexlinear", arity = n_dim, domain = apply(knots, 1L, range, simplify = FALSE))
}
