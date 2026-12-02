`%||%` <- function(lhs, rhs) {
  if (is.null(lhs)) rhs else lhs # nolint
}

stopf <- function(fmt, ..., call = sys.call(sys.parent())) {
  stop(errorCondition(sprintf(fmt, ...), call = call))
}

warningf <- function(fmt, ..., call = sys.call(sys.parent())) {
  warning(warningCondition(sprintf(fmt, ...), call = call))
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

knots_domain <- function(knots) {
  domain <- lapply(seq_len(nrow(knots)), \(i) range(knots[i, ]))
  names(domain) <- rownames(knots)
  domain
}

grid_knots <- function(grid) {
  knots <- t(expand.grid(grid, KEEP.OUT.ATTRS = FALSE))
  rownames(knots) <- names(grid)
  knots
}

blend_types <- c(linear = 0L, sigmoid = 1L, parodic = 2L, cubic = 3L, square = 4L, mean = 5L)
