# Evaluate a Chebyshev interpolation in a point

Given Chebyshev coefficients, evaluate the interpolation in a point.

## Usage

``` r
chebeval(x, coef, intervals = NULL, threads = getOption("chebpol.threads"))
```

## Arguments

- x:

  ([`numeric()`](https://rdrr.io/r/base/numeric.html) \|
  [`matrix()`](https://rdrr.io/r/base/matrix.html))  
  The point to evaluate, or a matrix of column vectors.

- coef:

  ([`array()`](https://rdrr.io/r/base/array.html) \|
  [`numeric()`](https://rdrr.io/r/base/numeric.html))  
  The Chebyshev coefficients. Typically from a call to
  [`chebcoef()`](https://m-muecke.github.io/chebpol/reference/chebcoef.md),
  possibly modified. A vector without a `dim` attribute is treated as
  one-dimensional.

- intervals:

  ([`list()`](https://rdrr.io/r/base/list.html) \| `numeric(2)` \|
  `NULL`)  
  The lower and upper bounds of the hypercube, one `c(lower, upper)`
  pair per dimension. In one dimension the pair can be given without a
  list. Default `NULL`, which means `[-1, 1]` in each dimension.

- threads:

  (`integer(1)`)  
  The number of threads to use for evaluation. If given a matrix
  argument `x`, the vectors are evaluated in parallel. It has no effect
  unless chebpol was built with OpenMP, see
  [`has_openmp()`](https://m-muecke.github.io/chebpol/reference/has_fftw.md).
  Default `getOption("chebpol.threads")`.

## Value

A numeric. The interpolated value.

## See also

Other Chebyshev tools:
[`chebcoef()`](https://m-muecke.github.io/chebpol/reference/chebcoef.md),
[`chebknots()`](https://m-muecke.github.io/chebpol/reference/chebknots.md),
[`evalongrid()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)

## Examples

``` r
# make a function which is known to be unsuitable for Chebyshev approximation
f <- function(x) sign(x)
# make a standard Chebyshev interpolation
ch <- ipol(f, dims = 50, method = "chebyshev")
# then do a truncated interpolation
val <- evalongrid(f, 50)
coef <- chebcoef(val)
# truncate the high frequencies
coef[-(1:10)] <- 0
# make a truncated approximation
tch <- Vectorize(function(x) chebeval(x, coef))
# make a lower degree also
ch2 <- ipol(f, dims = 10, method = "chebyshev")
# plot the functions
s <- seq(-1, 1, length.out = 400)
plot(s, ch(s), col = "red", type = "l")
lines(s, tch(s), col = "blue")
lines(s, f(s))
lines(s, ch2(s), col = "green")
```
