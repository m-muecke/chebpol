is_flag <- function(x) {
  is.logical(x) && length(x) == 1L && !is.na(x)
}

is_number <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x)
}

is_whole <- function(x) {
  is.numeric(x) && all(is.finite(x) & x == trunc(x))
}

obj_type <- function(x) {
  if (is.null(x)) {
    return("`NULL`")
  }
  type <- if (!is.atomic(x) || is.object(x)) {
    class(x)[1L]
  } else if (length(dim(x)) > 2L) {
    paste(typeof(x), "array")
  } else {
    paste(typeof(x), if (is.matrix(x)) "matrix" else "vector")
  }
  paste(if (grepl("^[aeiou]", type)) "an" else "a", type)
}

assert_flag <- function(x, var_name = deparse1(substitute(x)), call = sys.call(sys.parent())) {
  if (!is_flag(x)) {
    stopf("`%s` must be `TRUE` or `FALSE`.", var_name, call = call)
  }
  invisible(x)
}

assert_numeric <- function(
  x,
  what = "vector or matrix",
  var_name = deparse1(substitute(x)),
  call = sys.call(sys.parent())
) {
  if (!is.numeric(x) && !is.logical(x)) {
    stopf("`%s` must be a numeric %s, not %s.", var_name, what, obj_type(x), call = call)
  }
  invisible(x)
}

assert_length <- function(x, len, what, var_name = deparse1(substitute(x)), call = sys.call(sys.parent())) {
  if (length(x) != len) {
    stopf("`%s` must have one value per %s (%.0f), not %.0f.", var_name, what, len, length(x), call = call)
  }
  invisible(x)
}

assert_grid <- function(grid, method, min_points = 1L, call = sys.call(sys.parent())) {
  if (is.null(grid)) {
    stopf("`grid` must be given for method = \"%s\".", method, call = call)
  }
  if (any(lengths(grid) < min_points)) {
    stopf(
      "Each `grid` dimension must have at least %s for method = \"%s\".",
      if (min_points == 1L) "one point" else "two points",
      method,
      call = call
    )
  }
  unsorted <- vapply(grid, \(x) is.unsorted(x, strictly = TRUE) && is.unsorted(-x, strictly = TRUE), logical(1L))
  if (any(unsorted)) {
    stopf("Each `grid` dimension must be strictly increasing or strictly decreasing.", call = call)
  }
  invisible(grid)
}

as_grid <- function(grid, call = sys.call(sys.parent())) {
  if (is.null(grid)) {
    return()
  }
  # a single dimension may be given as a bare vector
  if (!is.list(grid)) {
    grid <- list(grid)
  }
  if (length(grid) == 0L) {
    stopf("`grid` must have at least one dimension.", call = call)
  }
  ok <- vapply(grid, \(x) is.numeric(x) || is.logical(x), logical(1L))
  if (!all(ok)) {
    stopf("Each `grid` dimension must be a numeric vector, not %s.", obj_type(grid[[which.min(ok)]]), call = call)
  }
  lapply(grid, as.numeric)
}

sort_grid <- function(grid, method, sortable, call = sys.call(sys.parent())) {
  if (!any(vapply(grid, is.unsorted, logical(1L)))) {
    return(grid)
  }
  if (!sortable) {
    stopf("`grid` must be increasing for method = \"%s\".", method, call = call)
  }
  lapply(grid, sort)
}

as_intervals <- function(intervals, n_dim, what = "val", call = sys.call(sys.parent())) {
  if (is.null(intervals)) {
    return()
  }
  if (is.numeric(intervals) && length(intervals) == 2L) {
    intervals <- list(intervals)
  }
  if (!is.list(intervals) || length(intervals) != n_dim || any(lengths(intervals) != 2L)) {
    stopf(
      "`intervals` must be a list of %d `c(lower, upper)` pairs, one per dimension of `%s`.",
      n_dim,
      what,
      call = call
    )
  }
  bounds <- unlist(intervals, use.names = FALSE)
  if (!is.numeric(bounds) || !all(is.finite(bounds)) || any(vapply(intervals, \(x) x[1L] == x[2L], logical(1L)))) {
    stopf("Each pair in `intervals` must be two different finite numbers.", call = call)
  }
  intervals
}

as_knots <- function(knots, call = sys.call(sys.parent())) {
  if (is.null(knots)) {
    return()
  }
  assert_numeric(knots, call = call)
  if (length(dim(knots)) > 2L) {
    stopf(
      "`knots` must be a matrix with one knot per column, not an array with %d dimensions.",
      length(dim(knots)),
      call = call
    )
  }
  if (length(knots) == 0L) {
    stopf("`knots` must not be empty.", call = call)
  }
  if (!all(is.finite(knots))) {
    stopf("`knots` must not contain missing or infinite values.", call = call)
  }
  knots <- as_double(knots)
  if (!is.matrix(knots)) {
    dim(knots) <- c(1L, length(knots))
  }
  knots
}

as_points <- function(x, n_dim, call = sys.call(sys.parent())) {
  assert_numeric(x, call = call)
  x <- as_double(x)
  if (is.matrix(x)) {
    if (nrow(x) != n_dim) {
      stopf("`x` must have %d rows, one per dimension, not %d.", n_dim, nrow(x), call = call)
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
    stopf("`x` must have length %d or be a matrix with %d rows, not length %d.", n_dim, n_dim, length(x), call = call)
  }
  n <- length(x) / n_dim
  if (n > 1L) {
    warningf("Treating `x` of length %d as a %d x %d matrix, one point per column.", length(x), n_dim, n, call = call)
  }
  dim(x) <- c(n_dim, n)
  x
}
