#ifndef CHEBPOL_H
#define CHEBPOL_H
#ifndef R_NO_REMAP
#define R_NO_REMAP
#endif
#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#include <float.h>
#include <stdbool.h>
#include <Rmath.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include <R_ext/Visibility.h>

#ifndef FCONE
#define FCONE
#endif

// .Call entry points, registered in init.c
SEXP c_eval_chebyshev(SEXP, SEXP, SEXP);
SEXP c_chebyshev_coef(SEXP, SEXP, SEXP);
SEXP c_eval_fh(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP c_fh_weights(SEXP, SEXP, SEXP);
SEXP c_eval_multilinear(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP c_eval_on_grid(SEXP, SEXP);
SEXP c_has_fftw(void);
SEXP c_polyharmonic_kernel_matrix(SEXP, SEXP, SEXP);
SEXP c_eval_polyharmonic(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP c_eval_simplexlinear(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP c_eval_oldstalker(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP c_make_hstalker(SEXP, SEXP);
SEXP c_eval_hstalker(SEXP, SEXP, SEXP, SEXP);
SEXP c_make_stalker(SEXP, SEXP);
SEXP c_eval_stalker(SEXP, SEXP, SEXP, SEXP);
SEXP c_make_simplexlinear(SEXP, SEXP, SEXP);
SEXP c_has_gsl(void);
SEXP c_has_openmp(void);

typedef enum {
  BLEND_LINEAR = 0,
  BLEND_SIGMOID = 1,
  BLEND_PARODIC = 2,
  BLEND_CUBIC = 3,
  BLEND_SQUARE = 4,
  BLEND_MEAN = 5
} blend_type;

static inline int count_points(SEXP x, const int ndim) {
  if (Rf_isMatrix(x)) {
    if (Rf_nrows(x) != ndim)
      Rf_error("`x` must have %d rows, one per dimension, not %d.", ndim, Rf_nrows(x));
    return Rf_ncols(x);
  }
  if (LENGTH(x) != ndim)
    Rf_error("`x` must have length %d, one per dimension, not %d.", ndim, LENGTH(x));
  return 1;
}

// Fill in the length and the knots of each dimension of the grid. Returns the number of grid points.
static inline R_xlen_t read_grid(SEXP grid, int *dims, const double **gridp) {
  R_xlen_t ngrid = 1;
  for (int i = 0; i < LENGTH(grid); i++) {
    SEXP axis = VECTOR_ELT(grid, i);
    dims[i] = LENGTH(axis);
    gridp[i] = REAL_RO(axis);
    ngrid *= dims[i];
  }
  return ngrid;
}

// Index i of the grid interval [axis[i], axis[i + 1]) that holds x, clamped to 0 .. n - 2.
static inline int find_interval(const double *axis, const int n, const double x) {
  int lo = 0, hi = n - 1;
  while (hi - lo > 1) {
    const int mid = lo + (hi - lo) / 2;
    if (x >= axis[mid])
      lo = mid;
    else
      hi = mid;
  }
  return lo;
}

static inline double blend_fun(double w, blend_type blend) {
  // only the linear blend is defined outside [0, 1], where it extrapolates
  if (blend != BLEND_LINEAR)
    w = w < 0 ? 0 : (w > 1 ? 1 : w);
  switch (blend) {
  case BLEND_LINEAR:
    break;
  case BLEND_SIGMOID:
    w = w < 0.5 ? 0.5 * exp(2 - 1 / w) : 1 - 0.5 * exp(2 - 1 / (1 - w)); // smooth sigmoid blending
    break;
  case BLEND_PARODIC:
    w = w < 0.5 ? 0.5 * exp(4 - 1 / (w * w)) : 1 - 0.5 * exp(4 - 1 / ((1 - w) * (1 - w))); // parodic sigmoid blending
    break;
  case BLEND_CUBIC:
    w = (-2 * w + 3) * w * w; // cubic blending
    break;
  case BLEND_SQUARE:
    w = (w < 0.5) ? 0 : 1; // discontinuous blending
    break;
  case BLEND_MEAN:
    w = 0.5; // mean blending
  }
  return w;
}
#endif
