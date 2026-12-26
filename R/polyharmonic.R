# A polyharmonic spline with a linear term. The centers are the columns of `knots`, and `val` holds
# the function values there. A positive k uses the kernel r^k, times log(r) for even k, so k = 2
# gives thin-plate splines. A negative k uses the Gaussian kernel exp(k * r^2), with sigma^2 = -1 / k.
ipol_polyharmonic <- function(val, knots, k, ..., normalize = NA, nowarn = FALSE) {
  call <- sys.call(sys.parent())
  assert_flag(nowarn, call = call)
  if (is.function(val)) {
    val <- apply(knots, 2L, \(x) val(x, ...))
  }
  n_knots <- ncol(knots)
  n_dim <- nrow(knots)
  assert_length(val, n_knots, what = "knot", call = call)
  domain <- apply(knots, 1L, range, simplify = FALSE)
  if (!is_number(k) || k == 0 || k > .Machine$integer.max) {
    stopf("`k` must be a positive whole number or a negative number.", call = call)
  }
  if (k > 0) {
    if (!is_whole(k)) {
      stopf("A positive `k` must be a whole number, not %s.", format(k, digits = 15L), call = call)
    }
    k <- as.integer(k)
  }

  if (length(normalize) == 1L && is.na(normalize)) {
    bounds <- range(domain)
    normalize <- bounds[1L] < 0 || bounds[2L] > 1
  } else if (!is.matrix(normalize) && length(normalize) == 2L) {
    dim(normalize) <- c(1L, 2L)
  }
  flag <- !is.matrix(normalize) && is.logical(normalize) && length(normalize) == 1L
  pairs <- is.matrix(normalize) && is.numeric(normalize) && ncol(normalize) == 2L
  if (!flag && !pairs) {
    stopf("`normalize` must be a logical, a vector `c(a, b)`, or a two-column matrix.", call = call)
  }
  if (pairs) {
    if (n_dim %% nrow(normalize) != 0L) {
      stopf(
        "The number of rows of `normalize` (%d) must divide the number of dimensions (%d).",
        nrow(normalize),
        n_dim,
        call = call
      )
    }
    scale <- normalize[, 1L]
    offset <- normalize[, 2L]
  } else if (normalize) {
    spans <- vapply(domain, diff, numeric(1L), USE.NAMES = FALSE)
    scale <- 1 / ifelse(spans > 0, spans, 1)
    offset <- vapply(domain, \(x) x[[1L]], numeric(1L))
  }
  normalized <- pairs || normalize
  normfun <- if (normalized) crate(\(x) scale * (x - offset), scale, offset) else identity
  knots <- normfun(knots)

  threads <- getOption("chebpol.threads")
  A <- .Call(c_polyharmonic_kernel_matrix, knots, k, threads)
  # fit the linear term in the directions the centered knots span, so that knots on a line or plane and large
  # offsets give a regular, well-conditioned system
  center <- rowMeans(knots)
  centered <- knots - center
  s <- svd(centered)
  # a direction is flat when the knots spread less along it than 1e-10 of their largest spread or than the rounding
  # of the coordinates it combines, so that a coordinate on a much smaller scale than the others still counts
  size <- sqrt(n_knots) * drop(crossprod(abs(s$u), apply(abs(knots), 1L, max)))
  flat <- pmax(1e-10 * pmin(s$d[1L], size), max(dim(knots)) * .Machine$double.eps * size)
  spread <- s$d > flat
  U <- s$u[, spread, drop = FALSE]
  # orthonormal rows on the scale of the kernel matrix keep the system well scaled whatever the spread
  balance <- norm(A, "F")
  if (balance == 0) {
    balance <- 1
  }
  B <- balance * rbind(1 / sqrt(n_knots), t(s$v[, spread, drop = FALSE]))
  n_lin <- nrow(B)
  n <- n_knots + n_lin
  mat <- matrix(0, n, n)
  mat[seq_len(n_knots), seq_len(n_knots)] <- A
  mat[n_knots + seq_len(n_lin), seq_len(n_knots)] <- B
  mat[seq_len(n_knots), n_knots + seq_len(n_lin)] <- t(B)
  # free the kernel matrix before solve() makes its own copy of mat
  rm(A, B)
  rhs <- c(val, rep(0, n_lin))
  sol <- tryCatch(solve(mat, rhs), error = \(e) NULL)
  if (is.null(sol)) {
    if (!nowarn) {
      warningf(
        "Can't fit the spline exactly, falling back to a least squares fit.%s",
        if (normalized) "" else " Try `normalize = TRUE`.",
        call = call
      )
    }
    sol <- stats::lm.fit(mat, rhs)$coefficients
    sol[is.na(sol)] <- 0
  }
  w <- sol[seq_len(n_knots)]
  basis_coef <- balance * sol[n_knots + seq_len(n_lin)]
  lin <- drop(U %*% (basis_coef[-1L] / s$d[spread]))
  lw <- c(basis_coef[1L] / sqrt(n_knots), lin)
  fun <- function(x, threads = getOption("chebpol.threads")) {
    x <- as_points(x, n_dim)
    .Call(c_eval_polyharmonic, normfun(x), knots, w, lw, center, k, threads)
  }
  fun <- crate(fun, normfun, knots, w, lw, center, k, n_dim)
  new_interpolant(fun, method = "polyharmonic", arity = n_dim, domain = domain)
}
