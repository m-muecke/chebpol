#' Evaluate an interpolant in a point
#'
#' An interpolant is a function returned by [ipol()] which has prespecified values in some points,
#' and which fills in between with some reasonable values.
#'
#' Interpolants have class `chebpol_interpolant` and the attributes `method`, the interpolation
#' method, `arity`, the number of variables, and `domain`, a data frame with one row per variable
#' and the columns `name`, `lower` and `upper`. The variables take their names from `grid`, `dims`,
#' `intervals` or the row names of `knots`, and are named `X1`, `X2`, ... otherwise.
#' Printing an interpolant shows these together with the defaults of its extra arguments, such as
#' `blend`.
#'
#' @name interpolant
#' @usage \special{ip(x, threads = getOption("chebpol.threads"), ...)}
#' @param x (`numeric()` | `matrix()`)\cr
#'   The argument of the function. A function of more than one variable takes a vector. `x` can also
#'   be a matrix of column vectors.
#' @param threads (`integer(1)`)\cr
#'   The number of threads to use for evaluation. If given a matrix argument `x`, the vectors are
#'   evaluated in parallel. It has no effect unless chebpol was built with OpenMP, see
#'   [has_openmp()]. Default `getOption("chebpol.threads")`.
#' @param ... (`any`)\cr
#'   Extra arguments, which only some methods take:
#'   * `blend` (`character(1)`): for `"stalker"`, `"hstalker"`, `"oldstalker"`, `"multilinear"` and
#'     `"simplexlinear"`. The blending function described in `vignette("stalker")`, one of
#'     `"linear"`, `"cubic"`, `"sigmoid"`, `"parodic"` and `"square"`. `"stalker"`, `"hstalker"` and
#'     `"simplexlinear"` also take `"mean"`. Defaults to the `blend` given to [ipol()], otherwise
#'     `"cubic"` for `"stalker"` and `"hstalker"`, and `"linear"` for the others.
#'   * `epol` (`logical(1)`): for `"simplexlinear"`. If `TRUE`, the interpolant extrapolates to
#'     points outside the domain. Defaults to `FALSE`.
#'   * `degree` (`numeric()`): for `"oldstalker"`. The degree of the spline, overriding the `k`
#'     given to [ipol()].
#' @return A numeric. If more than one point was evaluated, a vector.
#' @examples
#' grid <- list(x = seq(0, 1, length.out = 10), y = seq(0, 1, length.out = 10))
#' val <- runif(100)
#' dim(val) <- c(10, 10)
#' ip <- ipol(val, grid = grid, method = "fh")
#' ip
#' ip(c(0.3, 0.8))
#' ip(matrix(runif(12), 2), threads = 2)
NULL

new_interpolant <- function(fun, method, arity, domain) {
  structure(
    fun,
    method = method,
    arity = arity,
    domain = as_domain(domain),
    class = c("chebpol_interpolant", "function")
  )
}

# One row per variable, named X1, X2, ... where no name was given
as_domain <- function(domain) {
  nms <- names(domain) %||% character(length(domain))
  unnamed <- is.na(nms) | !nzchar(nms)
  nms[unnamed] <- paste0("X", which(unnamed))
  list2DF(list(
    name = nms,
    lower = vapply(domain, min, numeric(1L), USE.NAMES = FALSE),
    upper = vapply(domain, max, numeric(1L), USE.NAMES = FALSE)
  ))
}

#' @export
print.chebpol_interpolant <- function(x, ...) {
  arity <- attr(x, "arity")
  cat(sprintf("<chebpol_interpolant> %s, %d variable%s\n", attr(x, "method"), arity, if (arity == 1L) "" else "s"))
  domain <- attr(x, "domain")
  lower <- vapply(domain$lower, format, character(1L))
  upper <- vapply(domain$upper, format, character(1L))
  bounds <- sprintf("[%s, %s]", lower, upper)
  cat("Domain: ", paste(bounds, collapse = " x "), "\n", sep = "")
  defaults <- formals(x)
  defaults <- defaults[setdiff(names(defaults), c("x", "threads"))]
  if (length(defaults) > 0L) {
    # evaluated in the interpolant, since `degree = default_degree` refers to a value there
    shown <- vapply(
      names(defaults),
      function(arg) {
        value <- eval(defaults[[arg]], environment(x))
        paste(arg, "=", deparse1(value))
      },
      character(1L)
    )
    cat("Defaults: ", paste(shown, collapse = ", "), "\n", sep = "")
  }
  invisible(x)
}
