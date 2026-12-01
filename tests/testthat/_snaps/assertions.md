# assert_flag() and assert_numeric() name the argument in the error

    Code
      f(NA)
    Condition
      Error in `f()`:
      ! `dct` must be `TRUE` or `FALSE`.
    Code
      f(c(TRUE, FALSE))
    Condition
      Error in `f()`:
      ! `dct` must be `TRUE` or `FALSE`.
    Code
      f(1)
    Condition
      Error in `f()`:
      ! `dct` must be `TRUE` or `FALSE`.
    Code
      g("a")
    Condition
      Error in `g()`:
      ! `coef` must be a numeric vector or array, not a character vector.
    Code
      g(list(1))
    Condition
      Error in `g()`:
      ! `coef` must be a numeric vector or array, not a list.
    Code
      h(NULL)
    Condition
      Error in `h()`:
      ! `x` must be a numeric vector or matrix, not `NULL`.
    Code
      h(TRUE)
    Condition
      Error in `h()`:
      ! `x` must be a numeric vector or matrix, not a logical vector.

# assert_length() names the argument in the error

    Code
      f(1:6)
    Condition
      Error in `f()`:
      ! `val` must have one value per knot (4), not 6.
    Code
      g(1:6)
    Condition
      Error in `g()`:
      ! `val` must have one value per grid point (8000000000), not 6.

# ipol() checks the grid of the grid methods

    Code
      ipol(sum, method = "fh")
    Condition
      Error in `ipol()`:
      ! `grid` must be given for method = "fh".
    Code
      ipol(sum, grid = list(1), method = "multilinear")
    Condition
      Error in `ipol()`:
      ! Each `grid` dimension must have at least two points for method = "multilinear".
    Code
      ipol(sum, grid = list(numeric()), method = "fh")
    Condition
      Error in `ipol()`:
      ! Each `grid` dimension must have at least one point for method = "fh".
    Code
      ipol(sum, grid = c(0, 2, 1), method = "general")
    Condition
      Error in `ipol()`:
      ! Each `grid` dimension must be strictly increasing or strictly decreasing.

# sort_grid() sorts a grid that may be sorted and errors otherwise

    Code
      f(grid)
    Condition
      Error in `f()`:
      ! `grid` must be increasing for method = "multilinear".

# interpolants accept a point, a matrix, or a vector of several points

    Code
      out <- ml(c(m))
    Condition
      Warning in `ml()`:
      Treating `x` of length 6 as a 2 x 3 matrix, one point per column.

# interpolants error when the input length does not fit the number of variables

    Code
      ml(c(0.1, 0.2))
    Condition
      Error in `ml()`:
      ! `x` must have length 3 or be a matrix with 3 rows, not length 2.
    Code
      gen(c(0.1, 0.2))
    Condition
      Error in `gen()`:
      ! `x` must have length 3 or be a matrix with 3 rows, not length 2.
    Code
      gen(matrix(0, 2, 4))
    Condition
      Error in `gen()`:
      ! `x` must have 3 rows, one per dimension, not 2.
    Code
      uni(matrix(0, 2, 4))
    Condition
      Error in `uni()`:
      ! `x` must have 3 rows, one per dimension, not 2.

# interpolants error when the input is not numeric

    Code
      ml(c("0.1", "0.2"))
    Condition
      Error in `ml()`:
      ! `x` must be a numeric vector or matrix, not a character vector.
    Code
      ml(data.frame(x = 0.1, y = 0.2))
    Condition
      Error in `ml()`:
      ! `x` must be a numeric vector or matrix, not a data.frame.
    Code
      ml(list(0.1, 0.2))
    Condition
      Error in `ml()`:
      ! `x` must be a numeric vector or matrix, not a list.
    Code
      ml(factor(c(0, 1)))
    Condition
      Error in `ml()`:
      ! `x` must be a numeric vector or matrix, not a factor.
    Code
      ml(c(TRUE, FALSE))
    Condition
      Error in `ml()`:
      ! `x` must be a numeric vector or matrix, not a logical vector.

