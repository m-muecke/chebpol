test_that("has_fftw(), has_gsl() and has_openmp() return a single logical", {
  expect_type(has_fftw(), "logical")
  expect_length(has_fftw(), 1L)
  expect_type(has_gsl(), "logical")
  expect_length(has_gsl(), 1L)
  expect_type(has_openmp(), "logical")
  expect_length(has_openmp(), 1L)
})
