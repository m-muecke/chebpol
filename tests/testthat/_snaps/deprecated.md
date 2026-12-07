# havefftw() and havealglib() are deprecated

    Code
      . <- havefftw()
    Condition
      Warning in `havefftw()`:
      'havefftw' is deprecated.
      Use 'has_fftw' instead.
      See help("Deprecated") and help("chebpol-deprecated").
    Code
      . <- havealglib()
    Condition
      Warning in `havealglib()`:
      'havealglib' is deprecated. chebpol no longer supports ALGLIB.

# evalongridV() is deprecated

    Code
      . <- evalongridV(colSums, 3)
    Condition
      Warning in `evalongridV()`:
      'evalongridV' is deprecated. Use 'evalongrid' with `vectorized = TRUE` instead.

