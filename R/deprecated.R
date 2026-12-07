#' Deprecated functions
#'
#' @description
#' These functions are deprecated:
#'
#' * `evalongridV()` is replaced by [evalongrid()] with `vectorized = TRUE`.
#' * `havefftw()` is replaced by [has_fftw()].
#' * `havealglib()` always returns `FALSE`, since chebpol no longer supports ALGLIB.
#'
#' @inheritParams evalongrid
#' @keywords internal
#' @name chebpol-deprecated
NULL

#' @rdname chebpol-deprecated
#' @export
evalongridV <- function(fun, dims, intervals = NULL, ..., grid = NULL) {
  .Deprecated(msg = "'evalongridV' is deprecated. Use 'evalongrid' with `vectorized = TRUE` instead.")
  evalongrid(fun = fun, dims = dims, intervals = intervals, ..., grid = grid, vectorized = TRUE)
}

#' @rdname chebpol-deprecated
#' @export
havefftw <- function() {
  .Deprecated("has_fftw", package = "chebpol")
  has_fftw()
}

#' @rdname chebpol-deprecated
#' @export
havealglib <- function() {
  .Deprecated(msg = "'havealglib' is deprecated. chebpol no longer supports ALGLIB.")
  FALSE
}
