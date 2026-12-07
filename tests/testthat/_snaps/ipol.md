# ipol() errors on a grid without dimensions

    Code
      ipol(1, grid = list(), method = "multilinear")
    Condition
      Error in `ipol()`:
      ! `grid` must have at least one dimension.
    Code
      ipol(sum, grid = list(), method = "fh")
    Condition
      Error in `ipol()`:
      ! `grid` must have at least one dimension.

# ipol() errors on a grid with missing or infinite values

    Code
      ipol(1:3, grid = c(0, NA, 1), method = "multilinear")
    Condition
      Error in `ipol()`:
      ! `grid` must not contain missing or infinite values.
    Code
      ipol(sum, grid = list(0:2, c(0, NaN, 1)), method = "fh")
    Condition
      Error in `ipol()`:
      ! `grid` must not contain missing or infinite values.
    Code
      ipol(1:3, grid = c(0, 1, Inf), method = "multilinear")
    Condition
      Error in `ipol()`:
      ! `grid` must not contain missing or infinite values.

# ipol() errors on a grid that is not numeric

    Code
      ipol(1:2, grid = c("a", "b"), method = "fh")
    Condition
      Error in `ipol()`:
      ! Each `grid` dimension must be a numeric vector, not a character vector.
    Code
      ipol(1:3, grid = list(c("1", "2", "3")), method = "fh")
    Condition
      Error in `ipol()`:
      ! Each `grid` dimension must be a numeric vector, not a character vector.
    Code
      ipol(sum, grid = list(0:2, factor(c("a", "b", "c"))), method = "fh")
    Condition
      Error in `ipol()`:
      ! Each `grid` dimension must be a numeric vector, not a factor.
    Code
      ipol(1:2, grid = c(TRUE, FALSE), method = "fh")
    Condition
      Error in `ipol()`:
      ! Each `grid` dimension must be a numeric vector, not a logical vector.

# ipol() errors when dims is not positive whole numbers

    Code
      ipol(1:4, dims = c(2.5, 2))
    Condition
      Error in `ipol()`:
      ! `dims` must be positive whole numbers.
    Code
      ipol(1:4, dims = c(2.5, 2), method = "uniform")
    Condition
      Error in `ipol()`:
      ! `dims` must be positive whole numbers.
    Code
      ipol(1:6, dims = c(-2, -3))
    Condition
      Error in `ipol()`:
      ! `dims` must be positive whole numbers.
    Code
      ipol(sin, dims = 0)
    Condition
      Error in `ipol()`:
      ! `dims` must be positive whole numbers.
    Code
      ipol(1:6, dims = "a")
    Condition
      Error in `ipol()`:
      ! `dims` must be positive whole numbers.

# ipol() errors on knots that are not a numeric vector or matrix of finite values

    Code
      ipol(sum, knots = c(0, NA, 1), method = "polyharmonic")
    Condition
      Error in `ipol()`:
      ! `knots` must not contain missing or infinite values.
    Code
      ipol(sum, knots = rbind(c(0, 1, 0), c(0, 0, Inf)), method = "simplexlinear")
    Condition
      Error in `ipol()`:
      ! `knots` must not contain missing or infinite values.
    Code
      ipol(sum, knots = matrix(c("0", "1", "2", "3"), 2L), method = "polyharmonic")
    Condition
      Error in `ipol()`:
      ! `knots` must be a numeric vector or matrix, not a character matrix.
    Code
      ipol(sum, knots = data.frame(a = c(0, 0), b = c(1, 0), c = c(0, 1)), method = "polyharmonic")
    Condition
      Error in `ipol()`:
      ! `knots` must be a numeric vector or matrix, not a data.frame.
    Code
      ipol(sum, knots = list(c(0, 1), c(0, 1)), method = "simplexlinear")
    Condition
      Error in `ipol()`:
      ! `knots` must be a numeric vector or matrix, not a list.
    Code
      ipol(sum, knots = array(0, c(2L, 3L, 4L)), method = "polyharmonic")
    Condition
      Error in `ipol()`:
      ! `knots` must be a matrix with one knot per column, not an array with 3 dimensions.
    Code
      ipol(sum, knots = matrix(0, 2L, 0L), method = "polyharmonic")
    Condition
      Error in `ipol()`:
      ! `knots` must not be empty.

# ipol() errors when the function does not return a single number

    Code
      ipol(function(x) c(x, 1), dims = 3, method = "chebyshev")
    Condition
      Error in `ipol_chebyshev()`:
      ! The function `val` must return a single number, not 2 values.
    Code
      ipol(function(x) c(x, 1), dims = c(3, 4), method = "uniform")
    Condition
      Error in `ipol_uniform()`:
      ! The function `val` must return a single number, not 3 values.
    Code
      ipol(function(x) numeric(0), dims = 3, method = "chebyshev")
    Condition
      Error in `ipol_chebyshev()`:
      ! The function `val` must return a single number, not 0 values.

# ipol() errors when val is neither values nor a function

    Code
      ipol("sum", grid = grid, method = "fh")
    Condition
      Error in `ipol()`:
      ! `val` must be numeric values or a function, not a character vector.
    Code
      ipol(as.list(1:6), grid = grid, method = "multilinear")
    Condition
      Error in `ipol()`:
      ! `val` must be numeric values or a function, not a list.
    Code
      ipol(data.frame(a = 1:6), dims = 6, method = "chebyshev")
    Condition
      Error in `ipol()`:
      ! `val` must be numeric values or a function, not a data.frame.

