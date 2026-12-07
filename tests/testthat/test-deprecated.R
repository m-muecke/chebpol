test_that("havefftw() and havealglib() are deprecated", {
  expect_snapshot({
    . <- havefftw()
    . <- havealglib()
  })
})

test_that("evalongridV() is deprecated", {
  expect_snapshot(. <- evalongridV(colSums, 3))
})

test_that("evalongridV() returns what evalongrid() does with vectorized = TRUE", {
  grid <- list(1:2, 1:3)
  f <- function(x, a) a * colSums(x)
  suppressWarnings({
    expect_identical(evalongridV(f, grid = grid, a = 2), evalongrid(f, grid = grid, a = 2, vectorized = TRUE))
    expect_identical(evalongridV(f, c(3, 2), NULL, 2), evalongrid(f, c(3, 2), a = 2, vectorized = TRUE))
  })
})

test_that("havefftw() returns what has_fftw() does and havealglib() returns FALSE", {
  suppressWarnings({
    expect_identical(havefftw(), has_fftw())
    expect_identical(havealglib(), FALSE)
  })
})
