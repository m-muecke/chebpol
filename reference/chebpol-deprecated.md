# Deprecated functions

These functions are deprecated:

- `havefftw()` is replaced by
  [`has_fftw()`](https://m-muecke.github.io/chebpol/reference/has_fftw.md).

- `havealglib()` always returns `FALSE`, since chebpol no longer
  supports ALGLIB.

## Usage

``` r
havefftw()

havealglib()
```

## Value

`havefftw()` returns `TRUE` if chebpol was built with FFTW, otherwise
`FALSE`. `havealglib()` returns `FALSE`.
