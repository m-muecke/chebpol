`%||%` <- function(lhs, rhs) {
  if (is.null(lhs)) rhs else lhs # nolint
}

crate <- function(.fn, ..., .parent = topenv(parent.frame())) {
  nms <- vapply(as.list(substitute(list(...)))[-1L], as.character, character(1L))
  environment(.fn) <- list2env(stats::setNames(list(...), nms), parent = .parent)
  .fn
}

as_double <- function(x) {
  if (is.integer(x) || is.logical(x)) {
    storage.mode(x) <- "double"
  }
  x
}

as_intervals <- function(intervals, n_dim, what = "val", call = sys.call(sys.parent())) {
  if (is.null(intervals)) {
    return()
  }
  if (is.numeric(intervals) && length(intervals) == 2L) {
    intervals <- list(intervals)
  }
  if (!is.list(intervals) || length(intervals) != n_dim || any(lengths(intervals) != 2L)) {
    msg <- sprintf("`intervals` must be a list of %d `c(lower, upper)` pairs, one per dimension of `%s`.", n_dim, what)
    stop(errorCondition(msg, call = call))
  }
  bounds <- unlist(intervals, use.names = FALSE)
  if (!is.numeric(bounds) || !all(is.finite(bounds)) || any(vapply(intervals, \(x) x[1L] == x[2L], logical(1L)))) {
    stop(errorCondition("Each pair in `intervals` must be two different finite numbers.", call = call))
  }
  intervals
}

as_knots <- function(knots, call = sys.call(sys.parent())) {
  if (is.null(knots)) {
    return()
  }
  if (!is.numeric(knots) && !is.logical(knots)) {
    what <- if (!is.atomic(knots) || is.object(knots)) {
      class(knots)[1L]
    } else {
      paste(typeof(knots), if (is.matrix(knots)) "matrix" else "vector")
    }
    msg <- sprintf("`knots` must be a numeric vector or matrix, not a %s.", what)
    stop(errorCondition(msg, call = call))
  }
  if (length(dim(knots)) > 2L) {
    msg <- sprintf(
      "`knots` must be a matrix with one knot per column, not an array with %d dimensions.",
      length(dim(knots))
    )
    stop(errorCondition(msg, call = call))
  }
  if (length(knots) == 0L) {
    stop(errorCondition("`knots` must not be empty.", call = call))
  }
  if (!all(is.finite(knots))) {
    stop(errorCondition("`knots` must not contain missing or infinite values.", call = call))
  }
  knots <- as_double(knots)
  if (!is.matrix(knots)) {
    dim(knots) <- c(1L, length(knots))
  }
  knots
}

knots_domain <- function(knots) {
  domain <- lapply(seq_len(nrow(knots)), \(i) range(knots[i, ]))
  names(domain) <- rownames(knots)
  domain
}

as_points <- function(x, n_dim, call = sys.call(sys.parent())) {
  if (!is.numeric(x) && !is.logical(x)) {
    msg <- sprintf("`x` must be a numeric vector or matrix, not a %s.", class(x)[1L])
    stop(errorCondition(msg, call = call))
  }
  x <- as_double(x)
  if (is.matrix(x)) {
    if (nrow(x) != n_dim) {
      msg <- sprintf("`x` must have %d rows, one per dimension, not %d.", n_dim, nrow(x))
      stop(errorCondition(msg, call = call))
    }
    return(x)
  }
  if (length(x) == n_dim) {
    return(x)
  }
  if (n_dim == 1L) {
    return(matrix(x, 1L))
  }
  if (length(x) %% n_dim != 0L) {
    msg <- sprintf("`x` must have length %d or be a matrix with %d rows, not length %d.", n_dim, n_dim, length(x))
    stop(errorCondition(msg, call = call))
  }
  n <- length(x) / n_dim
  if (n > 1L) {
    msg <- sprintf("Treating `x` of length %d as a %d x %d matrix, one point per column.", length(x), n_dim, n)
    warning(warningCondition(msg, call = call))
  }
  dim(x) <- c(n_dim, n)
  x
}

grid_knots <- function(grid) {
  knots <- t(expand.grid(lapply(grid, as.numeric)))
  rownames(knots) <- names(grid)
  knots
}

blend_types <- c(linear = 0L, sigmoid = 1L, parodic = 2L, cubic = 3L, square = 4L, mean = 5L)
