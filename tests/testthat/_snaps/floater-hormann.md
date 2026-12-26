# ipol() rejects a Floater-Hormann degree outside the valid range

    Code
      ipol(f, grid = grid, method = "fh", k = -1)
    Condition
      Error in `ipol()`:
      ! `k` must be whole numbers between 0 and one less than the number of grid points in each dimension.
    Code
      ipol(f, grid = grid, method = "fh", k = 4)
    Condition
      Error in `ipol()`:
      ! `k` must be whole numbers between 0 and one less than the number of grid points in each dimension.
    Code
      ipol(f, grid = grid, method = "fh", k = c(6, 3))
    Condition
      Error in `ipol()`:
      ! `k` must be whole numbers between 0 and one less than the number of grid points in each dimension.
    Code
      ipol(f, grid = grid, method = "fh", k = 1.5)
    Condition
      Error in `ipol()`:
      ! `k` must be whole numbers between 0 and one less than the number of grid points in each dimension.

# ipol() errors when the Floater-Hormann degree does not match the grid dimensions

    Code
      ipol(sum, grid = grid, method = "fh", k = c(1, 2))
    Condition
      Error in `ipol()`:
      ! `k` must have length 1 or 3, not 2.
    Code
      ipol(sum, grid = grid[1L], method = "fh", k = c(1, 2))
    Condition
      Error in `ipol()`:
      ! `k` must have length 1, not 2.

# ipol() errors when the values do not match the Floater-Hormann grid

    Code
      ipol(array(0, c(3, 4)), grid = grid, method = "fh")
    Condition
      Error in `ipol()`:
      ! `val` must have dimensions 4 x 3 to match `grid`, not 3 x 4.
    Code
      ipol(1:5, grid = grid, method = "fh")
    Condition
      Error in `ipol()`:
      ! `val` must have one value per grid point (12), not 5.

