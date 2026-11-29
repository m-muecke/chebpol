ipol_simplexlinear <- function(val, knots, ..., blend = NULL) {
  if (!requireNamespace("geometry", quietly = TRUE)) {
    stop("method = \"simplexlinear\" requires the geometry package.")
  }
  if (is.null(dim(knots))) {
    dim(knots) <- c(1L, length(knots))
  }
  if (is.function(val)) {
    val <- apply(knots, 2L, val, ...)
  }
  if (length(val) != ncol(knots)) {
    stop(sprintf("`val` must have one value per knot (%d), not %d.", ncol(knots), length(val)))
  }
  if (is.integer(val) || is.logical(val)) {
    storage.mode(val) <- "double"
  }
  dtri <- t(geometry::delaunayn(t(knots), options = "Qt Pp"))
  if (length(dtri) == 0L) {
    stop("Can't triangulate `knots` for method = \"simplexlinear\".")
  }
  # For fast evaluation: For each simplex, we precompute the LU-factorization
  # needed for transforming to barycentric coordinates. These are used for finding the right simplex.
  simplices <- .Call(c_make_simplexlinear, dtri, knots, getOption("chebpol.threads"))
  n_dim <- nrow(knots)
  blends <- c("linear", "cubic", "sigmoid", "parodic", "square", "mean")
  default_blend <- match.arg(blend, blends)
  fun <- function(x, threads = getOption("chebpol.threads"), epol = FALSE, blend = default_blend) {
    x <- as_points(x, n_dim)
    if (!is_flag(epol)) {
      stop("`epol` must be `TRUE` or `FALSE`.")
    }
    blend <- blend_types[[match.arg(blend, blends)]]
    .Call(c_eval_simplexlinear, x, knots, dtri, simplices, val, epol, blend, threads)
  }
  fun <- crate(fun, knots, dtri, simplices, val, n_dim, blends, default_blend)
  new_interpolant(fun, method = "simplexlinear", arity = n_dim, domain = knots_domain(knots))
}
