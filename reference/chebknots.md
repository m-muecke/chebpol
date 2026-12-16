# Create a Chebyshev grid

Create a Chebyshev grid on a hypercube.

## Usage

``` r
chebknots(dims, intervals = NULL)
```

## Arguments

- dims:

  ([`integer()`](https://rdrr.io/r/base/integer.html))  
  The number of grid points in each dimension. A dimension with `n`
  points gives a Chebyshev polynomial of degree `n - 1`.

- intervals:

  ([`list()`](https://rdrr.io/r/base/list.html) \| `numeric(2)` \|
  `NULL`)  
  The lower and upper bounds of the hypercube, one `c(lower, upper)`
  pair per dimension. In one dimension the pair can be given without a
  list. Default `NULL`, which means `[-1, 1]` in each dimension.

## Value

A list with one numeric vector per dimension, named like `dims`. Each
vector holds the Chebyshev knots of that dimension. Their Cartesian
product, as in
[`expand.grid()`](https://rdrr.io/r/base/expand.grid.html), is the
Chebyshev grid.

## Details

If `intervals` is not provided, it is assumed that the domain of the
function in each dimension is `[-1, 1]`. Thus, standard Chebyshev knots
are produced. If `dims` is of length 1, `intervals` may be a vector of
length 2 rather than a list with a vector of length 2.

## See also

Other Chebyshev tools:
[`chebcoef()`](https://m-muecke.github.io/chebpol/reference/chebcoef.md),
[`chebeval()`](https://m-muecke.github.io/chebpol/reference/chebeval.md),
[`evalongrid()`](https://m-muecke.github.io/chebpol/reference/evalongrid.md)

## Examples

``` r
# Standard knots for degree 3
chebknots(4)
#> [[1]]
#> [1]  0.9238795  0.3826834 -0.3826834 -0.9238795
#> 
# Knots in the interval [2, 3] for degree 3
chebknots(4, intervals = c(2, 3))
#> [[1]]
#> [1] 2.961940 2.691342 2.308658 2.038060
#> 
# Multivariate knots
chebknots(c(x = 3, y = 4, z = 3))
#> $x
#> [1]  0.8660254  0.0000000 -0.8660254
#> 
#> $y
#> [1]  0.9238795  0.3826834 -0.3826834 -0.9238795
#> 
#> $z
#> [1]  0.8660254  0.0000000 -0.8660254
#> 
# Multivariate grid
head(expand.grid(chebknots(c(x = 3, y = 4, z = 5), list(c(1, 3), c(4, 6), c(800, 900)))))
#>          x        y        z
#> 1 2.866025 5.923880 897.5528
#> 2 2.000000 5.923880 897.5528
#> 3 1.133975 5.923880 897.5528
#> 4 2.866025 5.382683 897.5528
#> 5 2.000000 5.382683 897.5528
#> 6 1.133975 5.382683 897.5528
```
