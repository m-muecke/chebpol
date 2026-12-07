# evalongrid() with vectorized = TRUE errors when the function value is not usable

    Code
      evalongrid(sum, c(3, 4), vectorized = TRUE)
    Condition
      Error in `evalongrid()`:
      ! `fun` must return one value or one column per grid point (12) when `vectorized = TRUE`, not 1 value.
    Code
      evalongrid(function(x) t(x), c(3, 4), vectorized = TRUE)
    Condition
      Error in `evalongrid()`:
      ! `fun` must return one value or one column per grid point (12) when `vectorized = TRUE`, not a 12 x 2 matrix.
    Code
      evalongrid(function(x) "a", 3, vectorized = TRUE)
    Condition
      Error in `evalongrid()`:
      ! `fun` must return a numeric value.
    Code
      evalongrid(colSums, dims = c(2, 0), vectorized = TRUE)
    Condition
      Error in `evalongrid()`:
      ! `grid` dimension 2 must have at least one point.
    Code
      evalongrid(sum, 3, vectorized = NA)
    Condition
      Error in `evalongrid()`:
      ! `vectorized` must be `TRUE` or `FALSE`.

# evalongrid() errors when the function value is not usable

    Code
      evalongrid(function(x) "a", 3)
    Condition
      Error in `evalongrid()`:
      ! `fun` must return a numeric value.
    Code
      evalongrid(growing, 4)
    Condition
      Error in `evalongrid()`:
      ! `fun` must return a value of length 1 at every grid point, not 2.

# evalongrid() errors on an empty grid dimension

    Code
      evalongrid(sum, grid = list(numeric(0), 1:3))
    Condition
      Error in `evalongrid()`:
      ! `grid` dimension 1 must have at least one point.
    Code
      evalongrid(sum, dims = c(2, 0))
    Condition
      Error in `evalongrid()`:
      ! `grid` dimension 2 must have at least one point.
    Code
      evalongrid(sum, grid = list())
    Condition
      Error in `evalongrid()`:
      ! `grid` must have at least one dimension.
    Code
      evalongrid(sum, dims = integer(0))
    Condition
      Error in `evalongrid()`:
      ! `grid` must have at least one dimension.

# evalongrid() errors on a grid that is not numeric

    Code
      evalongrid(sum, grid = list(0:1, c("a", "b")))
    Condition
      Error in `evalongrid()`:
      ! Each `grid` dimension must be a numeric vector, not a character vector.
    Code
      evalongrid(colSums, grid = "a", vectorized = TRUE)
    Condition
      Error in `evalongrid()`:
      ! Each `grid` dimension must be a numeric vector, not a character vector.

# evalongrid() errors on a grid with too many points

    Code
      evalongrid(sum, grid = list(axis, axis, axis, axis))
    Condition
      Error in `evalongrid()`:
      ! `grid` has too many points.
    Code
      evalongrid(function(x) numeric(8), grid = rep(list(axis[1:1024]), 5))
    Condition
      Error in `evalongrid()`:
      ! `fun` returns too many values on `grid` to store them.

