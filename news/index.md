# Changelog

## chebpol 3.0.0

### Breaking changes

- chebpol now requires R \>= 4.1.0.
- `chebappx()`, `chebappxf()`, `chebappxg()`, `chebappxgf()`,
  `fhappx()`, `mlappx()`, `polyh()`, `slappx()`, `ucappx()` and
  `ucappxf()`, deprecated since version 1.7, have been removed. Use
  [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  instead.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants no longer have a `chebpol.version` attribute. Nothing in
  chebpol used it, and looking up the version took most of the time
  needed to create a small interpolant, which is now about five times as
  fast.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants saved with an earlier version of chebpol can no longer be
  evaluated, because the internal functions they call have been renamed.
  Create them again with
  [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md).
- The C routines `evalcheb`, `evalmlip` and `evalongrid`, registered for
  other packages to call through `R_GetCCallable()`, have been removed.
  They were undocumented, had no header file, and no known package used
  them.
- geometry is now a suggested package instead of a required one, so
  installing chebpol no longer pulls in geometry and its dependencies.
  [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "simplexlinear"` needs it to build the triangulation and
  stops with an error when it is missing. Saved simplex linear
  interpolants can be evaluated without it.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "simplexlinear"` now use
  `blend = "linear"` by default instead of `"cubic"`, so they
  interpolate linearly in each simplex, as documented.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) no
  longer has `method = "crbf"`. It needed ALGLIB, which chebpol has not
  supported since version 2.1, so it always stopped with an error.

### Lifecycle changes

- [`havefftw()`](https://m-muecke.github.io/chebpol/reference/chebpol-deprecated.md)
  is deprecated in favor of
  [`has_fftw()`](https://m-muecke.github.io/chebpol/reference/has_fftw.md).
  [`havealglib()`](https://m-muecke.github.io/chebpol/reference/chebpol-deprecated.md)
  is deprecated and always returns `FALSE`. The new
  [`has_gsl()`](https://m-muecke.github.io/chebpol/reference/has_fftw.md)
  reports whether chebpol was built with GSL, which the stalker methods
  need to solve for the degree on a non-uniform grid.

### Minor improvements

- Attaching chebpol no longer prints a message when it was built without
  FFTW. Use
  [`has_fftw()`](https://m-muecke.github.io/chebpol/reference/has_fftw.md)
  to check.
- chebpol can be built without FFTW or GSL by setting the environment
  variable `CHEBPOL_DISABLE_FFTW` or `CHEBPOL_DISABLE_GSL` before
  installing, as an alternative to `--configure-args`.
- [`evalongridV()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)
  and [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  methods that convert a grid to knots now build the point matrix faster
  on grids with long axes.
- New
  [`has_openmp()`](https://m-muecke.github.io/chebpol/reference/has_fftw.md)
  reports whether chebpol was built with OpenMP. Without it, `threads`
  has no effect.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "polyharmonic"` now reports the warning about falling back
  to a least squares fit for the
  [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) call.
  Previously it showed the source of an internal function, e.g. “In
  (function (val, knots, k = 2, …”.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "polyharmonic"` evaluate about 1.5
  times as fast or more, both with an odd `k`, including the default
  `k = 3`, and with an even `k`. The kernel is now computed from the
  squared distance without a call to a power function.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  builds `method = "stalker"` interpolants faster when many grid points
  have degree 1 or 2.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "stalker"`, or with
  `method = "oldstalker"` and the default `k = 2`, evaluate about twice
  as fast. A degree of 2, the most common one, is now computed as a
  square instead of with a call to a power function.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "multilinear"` evaluate about 2.5
  times as fast at points that are not in increasing order. The search
  for the grid interval of a point now makes one comparison per step
  instead of two.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "multilinear"`, `"stalker"` or
  `"hstalker"` evaluate faster in several dimensions with a blend other
  than `"linear"`, e.g. about four times faster for `"multilinear"` and
  twice as fast for the stalker methods with `blend = "sigmoid"` in five
  dimensions. The blending weights are now computed once per dimension
  instead of once per corner of the grid cell.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "simplexlinear"` evaluate much
  faster with many knots, e.g. about 75 times faster with 10,000 knots
  in two or three dimensions. The simplex holding a point is now looked
  up in a grid instead of by scanning all simplices, so the time per
  point no longer grows with the number of knots in up to three
  dimensions. The gain is smaller in higher dimensions.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "simplexlinear"` now record the
  range of their knots in the `domain` attribute, as polyharmonic
  interpolants do.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants now have class `chebpol_interpolant` and a `method`
  attribute. Printing one shows the method, the number of variables, the
  domain and the defaults of extra arguments such as `blend`, instead of
  the source code of the function.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "general"` or `"uniform"` evaluate
  a matrix of points about three times faster. The points are now mapped
  onto the Chebyshev grid one dimension at a time instead of one point
  at a time.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants take about half the time per call, which matters when
  they are called one point at a time. Errors about their input now name
  the interpolant, e.g. “Error in `ip()`” instead of “Error”.

### Bug fixes

- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants no longer keep the extra arguments passed to the
  interpolated function, nor intermediate results such as the function
  values next to the Chebyshev coefficients. Previously an interpolant
  built with a large extra argument,
  e.g. `ipol(f, grid = grid, method = "fh", data = big)`, kept `big` in
  memory and in saved files.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants now have a `domain` attribute with one row per variable
  and the columns `name`, `lower` and `upper`. The variables are named
  after `grid`, `dims`, `intervals` or the row names of `knots`, and
  `X1`, `X2`, … otherwise. Previously it had one column per variable,
  with names made from the bounds for unnamed variables, such as
  `c.0..1.`, and names given in `dims` were dropped.
- chebpol compiles again with current versions of R. FFTW is now found
  when it is installed outside the default include path.
- Error messages are now consistent across interpolation methods and
  report the value that was given, e.g. “`x` must have 2 rows, not 3.”
  instead of four differently worded messages for the same mistake.
- Integer input is now accepted everywhere a number is expected: the
  points passed to an interpolant, the values, grids and knots passed to
  [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md), the
  grid in
  [`evalongrid()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md),
  and the arguments of
  [`chebcoef()`](https://m-muecke.github.io/chebpol/reference/chebcoef.md)
  and
  [`chebeval()`](https://m-muecke.github.io/chebpol/reference/chebeval.md).
  Previously most of these failed with “REAL() can only be applied to a
  ‘numeric’”.
- Unloading chebpol’s shared library no longer calls `fftw_cleanup()`,
  which invalidated the FFTW plans of other packages using the same FFTW
  library.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "fh"`, `"stalker"` or `"hstalker"` now accepts logical
  values, as the other methods do. Previously these failed with “REAL()
  can only be applied to a ‘numeric’, not a ‘logical’”.
- [`chebeval()`](https://m-muecke.github.io/chebpol/reference/chebeval.md)
  now works with `intervals` for a matrix of points, and for a single
  interval given as a vector `c(a, b)`. Before, only a single point in
  two or more dimensions was mapped correctly.
- [`chebcoef()`](https://m-muecke.github.io/chebpol/reference/chebcoef.md)
  now stops with an error when `dct` is `NA` or not a single logical.
  Previously `dct = NA` was treated as `TRUE`.
- [`chebcoef()`](https://m-muecke.github.io/chebpol/reference/chebcoef.md)
  and
  [`chebeval()`](https://m-muecke.github.io/chebpol/reference/chebeval.md)
  now stop with an error when `val`, `x` or `coef` is not numeric.
  Previously these failed with “REAL() can only be applied to a
  ‘numeric’, not a ‘character’”.
- [`chebeval()`](https://m-muecke.github.io/chebpol/reference/chebeval.md)
  and [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  with `method = "uniform"` now stop with an error when `intervals` is
  not a list with one `c(lower, upper)` pair per dimension, as
  `method = "chebyshev"` does. Previously a list of the wrong length was
  silently recycled, which mapped the points wrongly or gave an
  interpolant that could not be evaluated.
- [`chebeval()`](https://m-muecke.github.io/chebpol/reference/chebeval.md)
  now treats coefficients without a `dim` attribute, such as
  `c(1, 0.5, 0.25)` or `as.numeric(chebcoef(val))`, as one-dimensional.
  Previously it failed with “INTEGER() can only be applied to a
  ‘integer’, not a ‘NULL’”.
- [`chebeval()`](https://m-muecke.github.io/chebpol/reference/chebeval.md)
  now errors when `coef` is empty. Previously it could crash R.
- [`chebknots()`](https://m-muecke.github.io/chebpol/reference/chebknots.md),
  [`chebeval()`](https://m-muecke.github.io/chebpol/reference/chebeval.md)
  and [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  now stop with an error when a pair in `intervals` is not two different
  finite numbers. Previously `intervals = c(1, 1)` gave `NaN`.
- [`chebknots()`](https://m-muecke.github.io/chebpol/reference/chebknots.md),
  [`evalongrid()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)
  and [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  with `method = "chebyshev"` now stop with an error when `dims` is not
  whole numbers, or when `intervals` is not a list with one
  `c(lower, upper)` pair per dimension. Previously `dims = 2.5` gave two
  knots that are not Chebyshev knots, so
  [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  silently returned a wrong interpolant, and a list of `intervals` of
  the wrong length was silently recycled or gave an unrelated error.
- Loading chebpol no longer overwrites the `chebpol.threads` option when
  it is already set, for example in `.Rprofile`. The `CHEBPOL_THREADS`
  environment variable is only used when the option is unset.
- [`evalongrid()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)
  and [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  no longer overwrite an argument vector that the function has kept.
  Previously one vector was reused for every grid point, so a function
  that kept its argument, for example to record the points it was called
  with, saw every copy change to the last grid point.
- [`evalongrid()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)
  and [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  now call the function once at each grid point. Previously it was
  called twice at the first grid point, so a function that draws random
  numbers, counts its calls or has other side effects did so once more
  than the grid has points.
- [`evalongrid()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)
  now stops with an error when a grid dimension has no points.
  Previously it crashed R.
- [`evalongrid()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)
  and [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  now stop with an error when `grid` has more points than R can store,
  e.g. four dimensions of 65,536 points each. Previously the number of
  points overflowed and R could crash.
- [`evalongrid()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)
  and [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  now stop with an error when `grid` has no dimensions,
  e.g. `grid = list()`. Previously
  [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  returned an interpolant without variables for several methods, and
  other methods failed with “‘dim’ cannot be of length 0”.
- [`evalongrid()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)
  and [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  now accept functions that return integer or logical values, and stop
  with an error when the length of the returned value changes between
  grid points.
- [`evalongrid()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)
  and
  [`evalongridV()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)
  now stop with an error when `grid` is not numeric, such as strings or
  a factor, as
  [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) does.
- [`evalongridV()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)
  now returns doubles when the function returns integer or logical
  values, as
  [`evalongrid()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)
  does.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with an explicit `blend` now keep their `arity`
  and `domain` attributes. Previously setting the default blend dropped
  them.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) now
  stops with an error when `grid` contains missing or infinite values,
  or values that are not numbers, such as strings. Previously these
  failed with “missing value where TRUE/FALSE needed” or gave an
  interpolant that returned `NaN`.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) now
  stops with an error when `dims` is not whole numbers and `val` holds
  values. Previously `dims = c(2.5, 2)` was silently truncated to
  `c(2, 2)`.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) now
  stops with an error when `knots` is not a numeric vector or matrix, is
  empty, or contains missing or infinite values. Previously these failed
  with unrelated errors, such as “missing value where TRUE/FALSE needed”
  for a missing value or “REAL() can only be applied to a ‘numeric’, not
  a ‘list’” for a data frame.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "chebyshev"` or `"uniform"` now stops with an error when the
  function does not return a single number. Previously a function
  returning a vector gave an interpolant with one variable too many,
  treating the position in the returned vector as an extra dimension.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) now
  stops with an error when `val` is neither numeric values nor a
  function, such as a function name given as a string. Previously such
  input failed with unrelated errors, and a list of values was accepted
  by some methods.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) now
  stops with an error when `blend` is not supported by the chosen
  method. Previously `blend = "mean"` was accepted for
  `method = "multilinear"` and `"oldstalker"` and silently treated as
  linear blending.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "multilinear"` or `"oldstalker"`
  no longer return huge or `NaN` values just outside the grid with a
  blend other than `"linear"`, e.g. about 3.6e8 at -0.01 for
  [`sin()`](https://rdrr.io/r/base/Trig.html) on `[0, 1]` with
  `blend = "sigmoid"`. Outside the grid these blends now give the value
  at the nearest edge for `"multilinear"`, and continue linearly from
  the edge for `"oldstalker"`. Values inside the grid, and with
  `blend = "linear"`, are unchanged.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "multilinear"` now return `NA` for
  `NA` or `NaN` input. Previously the evaluation never returned.
  [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) also
  stops with an error for a multilinear grid dimension with a single
  point, which was read out of bounds.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "simplexlinear"` no longer return
  `NaN` with `blend = "square"` or `blend = "sigmoid"`. Square blending
  now uses the value at the vertex with the largest barycentric
  coordinate, and coordinates are clamped to `[0, 1]` before blending.
  `NA` or `NaN` input now gives `NA` for every blend.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "fh"` now stops with an error when the degree `k` is
  negative, not a whole number or not smaller than the number of grid
  points in a dimension. Before, the interpolant returned `NaN` between
  the grid points, and `k = 1.5` was silently used as 1.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "fh"` now stops with an error when `k` has neither length 1
  nor one value per grid dimension. Previously a shorter `k` was
  silently repeated, or failed with “Length of grid (3) should equal
  length of d (2)”.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) now
  forwards all extra arguments in `...` to the function being
  interpolated. Previously most methods silently dropped unnamed
  arguments, and some lost arguments named like those of internal
  helpers, such as `simplify`.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "fh"` now stops with an error when the dimensions of the
  values do not match the grid lengths. Previously the interpolant read
  past the end of the grid and returned meaningless values.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "fh"` no longer returns `NaN` between the grid points of a
  very fine or very coarse grid, e.g. one spaced 1e-90 or 1e90 apart
  with the default `k`. The weights are now computed relative to the
  extent of the grid.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "fh"` no longer overflows to `Inf` very close to a grid
  point when the values are very large, e.g. 1e300.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "fh"` now returns the value at a grid point only for a point
  exactly on it, and evaluates the interpolant everywhere else.
  Previously any point within 2e-15 of a grid point got the value at
  that grid point, which made the interpolant inaccurate on grids spaced
  less than about 1e-12 apart.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "uniform"` now accepts a one-dimensional `grid` given as a
  bare vector, as the other grid methods do. Previously the interpolant
  returned `NaN`s.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "general"` now handles a grid dimension with a single point,
  along which the interpolant is constant, as `method = "fh"` does.
  Previously the interpolant returned `NA` everywhere.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "uniform"` now handles a reversed interval such as `c(1, 0)`
  when given a function. Previously the interpolant was silently wrong.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "uniform"` now accepts a single interval given as a vector
  `c(a, b)` together with values. It already did when given a function.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "simplexlinear"` now stops with an error when the number of
  values differs from the number of knots. Previously the interpolant
  read past the end of the values and returned meaningless values or
  `NA`.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "simplexlinear"` now accepts a function that returns integer
  or logical values, as the other methods do. Previously the interpolant
  failed with “REAL() can only be applied to a ‘numeric’, not a
  ‘integer’” when it was evaluated.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "simplexlinear"` now accepts one-dimensional knots given as
  a vector, as `method = "polyharmonic"` does. Previously it failed with
  “argument is of length zero”.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "simplexlinear"` now stops with an error when the knots
  can’t be triangulated, e.g. three knots on a line in two dimensions.
  Previously it returned an interpolant that was `NA` everywhere.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "polyharmonic"` accepts `normalize` as a vector `c(a, b)` or
  a two-column matrix again. Both forms failed with “the condition has
  length \> 1” on R \>= 4.2, and the knots were never transformed, so
  the fit did not match the evaluation.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "polyharmonic"` now stops with an error when `normalize` has
  the wrong type, e.g. `"yes"` or `5`.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "polyharmonic"` now report the
  range of the knots in their `domain` attribute. With normalization it
  was the range after scaling, `[0, 1]`.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "polyharmonic"` no longer drops extra arguments in `...` for
  the function being interpolated when neither `normalize` nor `nowarn`
  is given.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "polyharmonic"` now computes the size of the knots-by-knots
  distance matrix correctly for 46,341 or more knots. Previously the
  size computation overflowed, giving “negative length vectors are not
  allowed” or, from 65,536 knots, possibly writing outside the allocated
  memory. Fitting that many knots still needs enough memory for the
  matrix, about 17 GB at 46,341 knots.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "polyharmonic"` now fits knots on a line or plane and is
  more accurate when coordinates have large offsets or very different
  scales.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "polyharmonic"` now fits a spline with a single knot.
  Previously it failed with “invalid ‘nrow’ value”.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "polyharmonic"` now stops with an error when `k` is zero,
  missing, infinite or not a single number. Previously `k = 0` silently
  fitted a spline with a logarithmic kernel that could be far off
  between the knots, and the other cases failed with “missing value
  where TRUE/FALSE needed” or “the condition has length \> 1”.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "polyharmonic"` now stops with an error for a positive `k`
  that is almost a whole number, e.g. `2 + 1e-9`, instead of rounding
  it.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "polyharmonic"` now stops with an error when `nowarn` is not
  `TRUE` or `FALSE`. Previously `nowarn = NA` failed with “missing value
  where TRUE/FALSE needed”, and only when the fit fell back to least
  squares.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "polyharmonic"` now stops with an error when the number of
  values differs from the number of knots. Previously it warned about
  falling back to a least squares fit and suggested `normalize = TRUE`.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "stalker"`, `"hstalker"` or `"oldstalker"` now stops with an
  error when a grid dimension has a single point. Previously the spline
  read past the end of the values and the grid.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "hstalker"` no longer return `NaN`
  at a grid point with `blend = "mean"` when two neighboring values are
  equal.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "hstalker"` no longer depends on the scale of the values or
  of the grid. Previously small differences between neighboring values
  were treated as constant or linear, and could produce a narrow spike
  between grid points.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "hstalker"` now varies smoothly as the values approach a
  line or a parabola. Previously nearly linear or nearly parabolic
  values were interpolated by a line or a parabola through only one of
  the two neighboring values, so the interpolant jumped when the values
  crossed that threshold.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "hstalker"` no longer overflows when the values are very
  large relative to the grid spacing, e.g. values of 1e300 on a grid
  spaced 1e-10 apart.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "stalker"` no longer depends on the scale of the values.
  Previously small differences between neighboring values were treated
  as constant or linear, so interpolating small values, e.g. `1e-6 * f`,
  gave a different curve than interpolating `f` and scaling the result.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "stalker"` on a uniform grid now gives the same spline
  whether or not chebpol was built with GSL. Previously a build without
  GSL used degree 2 next to every local extremum, where a build with GSL
  lowers the degree to limit the overshoot. The warning that a
  non-uniform grid needs GSL no longer depends on the scale of the grid
  either: a non-uniform grid spaced less than about 1e-5 apart gave no
  warning, and a uniform grid with coordinates around 1e12 warned.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "stalker"` or `"oldstalker"` no longer depends on the scale
  of very small values. Previously differences between neighboring
  values below about 1e-162 made the test for a local extremum
  underflow, so e.g. values scaled by 1e-200 gave a different spline.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "stalker"` no longer overshoots next to a flat stretch on a
  non-uniform grid, when chebpol is built with GSL. Previously a grid
  point followed by an equal value got a degree that was too high, so
  e.g. the values `c(0, 1, 3, 3, 3)` on the grid `c(0, 1, 2.5, 3, 4)`
  rose above 3 and came back down.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "oldstalker"` and `k = NA` no
  longer return `NaN` around a grid point that has the same value as
  both of its neighbors and is equally far from them on an otherwise
  non-uniform grid, when chebpol is built with GSL. Previously
  e.g. constant values on the grid `c(0, 1, 2, 7)` gave `NaN` between 0
  and 2.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "oldstalker"` and `k = NA` no longer depends on the scale of
  the grid. Previously a non-uniform grid spaced less than about 1e-8
  apart was treated as uniform, and the interpolant could overshoot the
  data by orders of magnitude.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) with
  `method = "oldstalker"` and `k = 0` no longer depends on the scale of
  the values or of the grid. Previously values below about 1e-9 or a
  grid spaced less than about 1e-6 apart gave a different interpolant,
  which could overshoot the data by orders of magnitude at a local
  extremum.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "simplexlinear"` now stop with an
  error when `epol` is not `TRUE` or `FALSE`. Previously `epol = NA`
  extrapolated as if it were `TRUE`.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "stalker"`, `"hstalker"` or
  `"simplexlinear"` now stop with an error when given a matrix with the
  wrong number of rows. Previously they returned values silently, and
  could read past the end of the input.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants created with `method = "oldstalker"` now report both
  ranks when given input of the wrong dimension.
- [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md)
  interpolants now stop with a clear error when the input is not
  numeric.

### Documentation

- The vignettes are now R Markdown documents rendered to HTML instead of
  Sweave documents rendered to PDF.

## chebpol 2.0

CRAN release: 2018-09-15

- The stalker spline now works in N dimensions.
- A new hyperbolic stalker has also been introduced.
