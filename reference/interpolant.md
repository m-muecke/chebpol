# Evaluate an interpolant in a point

An interpolant is a function returned by
[`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md) which
has prespecified values in some points, and which fills in between with
some reasonable values.

## Usage

``` r
ip(x, threads = getOption("chebpol.threads"), ...)
```

## Arguments

- x:

  ([`numeric()`](https://rdrr.io/r/base/numeric.html) \|
  [`matrix()`](https://rdrr.io/r/base/matrix.html))  
  The argument of the function. A function of more than one variable
  takes a vector. `x` can also be a matrix of column vectors.

- threads:

  (`integer(1)`)  
  The number of threads to use for evaluation. If given a matrix
  argument `x`, the vectors are evaluated in parallel. It has no effect
  unless chebpol was built with OpenMP, see
  [`has_openmp()`](https://m-muecke.github.io/chebpol/reference/has_fftw.md).
  Default `getOption("chebpol.threads")`.

- ...:

  (`any`)  
  Extra arguments, which only some methods take:

  - `blend` (`character(1)`): for `"stalker"`, `"hstalker"`,
    `"oldstalker"`, `"multilinear"` and `"simplexlinear"`. The blending
    function described in
    [`vignette("stalker")`](https://m-muecke.github.io/chebpol/articles/stalker.md),
    one of `"linear"`, `"cubic"`, `"sigmoid"`, `"parodic"` and
    `"square"`. `"stalker"`, `"hstalker"` and `"simplexlinear"` also
    take `"mean"`. Defaults to the `blend` given to
    [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md),
    otherwise `"cubic"` for `"stalker"` and `"hstalker"`, and `"linear"`
    for the others.

  - `epol` (`logical(1)`): for `"simplexlinear"`. If `TRUE`, the
    interpolant extrapolates to points outside the domain. Defaults to
    `FALSE`.

  - `degree` ([`numeric()`](https://rdrr.io/r/base/numeric.html)): for
    `"oldstalker"`. The degree of the spline, overriding the `k` given
    to [`ipol()`](https://m-muecke.github.io/chebpol/reference/ipol.md).

## Value

A numeric. If more than one point was evaluated, a vector.

## Details

Interpolants have class `chebpol_interpolant` and the attributes
`method`, the interpolation method, `arity`, the number of variables,
and `domain`, a data frame with one row per variable and the columns
`name`, `lower` and `upper`. The variables take their names from `grid`,
`dims`, `intervals` or the row names of `knots`, and are named `X1`,
`X2`, ... otherwise. Printing an interpolant shows these together with
the defaults of its extra arguments, such as `blend`.

## Examples

``` r
grid <- list(x = seq(0, 1, length.out = 10), y = seq(0, 1, length.out = 10))
val <- runif(100)
dim(val) <- c(10, 10)
ip <- ipol(val, grid = grid, method = "fh")
ip
#> <chebpol_interpolant> fh, 2 variables
#> Domain: [0, 1] x [0, 1]
ip(c(0.3, 0.8))
#> [1] 0.6969905
ip(matrix(runif(12), 2), threads = 2)
#> [1] 0.2505217 1.2011162 1.2852535 0.6764973 1.0305336 1.3035894
```
