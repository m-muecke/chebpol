#include "chebpol.h"
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef HAVE_FFTW
#include <fftw3.h>
#endif

// At least one thread, and at most one per processor and per point.
static int clamp_threads(int nthreads, const int npoints) {
#ifdef _OPENMP
  if (nthreads > npoints)
    nthreads = npoints;
  if (nthreads < 1) // also NA
    return 1;
  const int nprocs = omp_get_num_procs();
  return nthreads > nprocs ? nprocs : nthreads;
#else
  return 1;
#endif
}

static inline int thread_num(void) {
#ifdef _OPENMP
  return omp_get_thread_num();
#else
  return 0;
#endif
}

// Scratch space of one thread for tensor_contract(): the basis of every dimension but the first, the last dimension
// first, the knot each of these dimensions is on, or -1, and a buffer for the contracted values.
typedef struct {
  double *basis, *buf;
  int *knot;
} tensor_work;

// Allocated before the threads start, since R_alloc() is not thread safe. The padding keeps the space of two threads a
// cache line (128 bytes on Apple silicon) apart.
static tensor_work *alloc_tensor_work(const int *dims, const int ndim, const int nthreads) {
  tensor_work *work = (tensor_work *)R_alloc(nthreads, sizeof(tensor_work));
  size_t nbasis = 0, nbuf = 1;
  for (int d = 1; d < ndim; d++)
    nbasis += dims[d];
  for (int d = 0; d < ndim - 1; d++)
    nbuf *= dims[d];
  for (int t = 0; t < nthreads; t++) {
    // one dimension needs no scratch space
    if (ndim == 1) {
      work[t] = (tensor_work){NULL, NULL, NULL};
      continue;
    }
    work[t].basis = (double *)R_alloc(nbasis + nbuf + 16, sizeof(double));
    work[t].buf = work[t].basis + nbasis;
    work[t].knot = (int *)R_alloc(ndim + 32, sizeof(int));
  }
  return work;
}

// out[j] = sum_i b[i] * in[(i * len + j) * step], for the len values j of each of the n rows i. out may be the first
// row of in, if step is 1.
static void contract_rows(double *out, const double *in, const double *b, const int n, const R_xlen_t len,
                          const R_xlen_t step) {
  // short rows: one sum per value, since the loops over the values below only pay off once they vectorize
  if (len < 8) {
    for (R_xlen_t j = 0; j < len; j++) {
      double sum = 0;
      for (int i = 0; i < n; i++)
        sum += b[i] * in[(i * len + j) * step];
      out[j] = sum;
    }
    return;
  }
  for (R_xlen_t j = 0; j < len; j++)
    out[j] = b[0] * in[j * step];
  for (int i = 1; i < n; i++) {
    double *restrict sum = out;
    const double *restrict row = in + i * len * step;
    const double bi = b[i];
    // the loop the compiler vectorizes
    if (step == 1) {
      for (R_xlen_t j = 0; j < len; j++)
        sum[j] += bi * row[j];
    } else {
      for (R_xlen_t j = 0; j < len; j++)
        sum[j] += bi * row[j * step];
    }
  }
}

// Sum factorization: contract the values with the basis of one dimension after the other, the last dimension first,
// each time leaving an array a factor dims[d] smaller. Every dimension but the first is contracted, and the dims[0]
// values that are left are returned for the caller to evaluate in one dimension. Along a dimension on a knot, the
// slice there is taken instead, which needs no copy, so the values elsewhere, such as NA or Inf, do not matter. With
// first >= 0, only the values at that index of the first dimension are contracted, and one value is left.
static const double *tensor_contract(const double *val, const int *dims, const int ndim, const int first,
                                     const tensor_work *work) {
  const double *b = work->basis;
  const bool sliced = first >= 0;
  // the values left to contract: step apart in val, and adjacent once they are in the buffer
  const double *cur = sliced ? val + first : val;
  R_xlen_t step = sliced ? dims[0] : 1;
  // the number of values in a slice of the dimension that is contracted
  R_xlen_t len = 1;
  for (int d = sliced ? 1 : 0; d < ndim - 1; d++)
    len *= dims[d];
  for (int d = ndim - 1; d >= 1; d--) {
    const int n = dims[d], knot = work->knot[d];
    if (knot >= 0) {
      cur += knot * len * step;
    } else {
      contract_rows(work->buf, cur, b, n, len, step);
      cur = work->buf;
      step = 1;
    }
    b += n;
    if (d > 1)
      len /= dims[d - 1];
  }
  return cur;
}

// The DCT-II of val with FFTW, scaled to Chebyshev coefficients unless dct. Returns false if FFTW can't plan it,
// and always when chebpol is built without FFTW.
#ifdef HAVE_FFTW
static bool dct_fftw(const double *val, const int *dims, const int ndim, const R_xlen_t ngrid, double *coef, bool dct,
                     int threads) {
  int rdims[ndim];
  fftw_r2r_kind kind[ndim];
  for (int i = 0; i < ndim; i++)
    kind[i] = FFTW_REDFT10; // type II DCT

  // reverse the dimensions. fftw uses row-major order.
  for (int i = 0; i < ndim; i++)
    rdims[i] = dims[ndim - i - 1];

  fftw_plan plan = fftw_plan_r2r(ndim, rdims, (double *)val, coef, kind, FFTW_ESTIMATE | FFTW_PRESERVE_INPUT);
  if (plan != NULL) {
    fftw_execute(plan);
    fftw_destroy_plan(plan);
  } else {
    // The multi-dimensional plan can fail, e.g. with the FFTW interface of MKL. Fall back to strided 1-D transforms.
    memcpy(coef, val, ngrid * sizeof(double));
    int stride = 1;
    for (int i = 0; i < ndim; i++) {
      fftw_iodim dim;
      fftw_plan plan;
      fftw_r2r_kind kind = FFTW_REDFT10;
      const int tlen = dims[i];
      const R_xlen_t ntrans = ngrid / tlen;
      dim.n = tlen;
      dim.is = stride;
      dim.os = stride;
      plan = fftw_plan_guru_r2r(1, &dim, 0, NULL, coef, coef, &kind, FFTW_ESTIMATE | FFTW_UNALIGNED);
      if (plan == NULL) {
        if (tlen > 10000)
          Rf_warning("FFTW can't transform a dimension of length %d, falling back to a matrix product. This happens "
                     "with the FFTW interface of MKL.",
                     tlen);
        return false;
      }
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static) if (threads > 1)
#endif
      for (R_xlen_t j = 0; j < ntrans; j++) {
        const R_xlen_t offset = j % stride + (R_xlen_t)stride * tlen * (j / stride);
        fftw_execute_r2r(plan, coef + offset, coef + offset);
      }
      fftw_destroy_plan(plan);
      stride *= tlen;
    }
  }
  // adjust scale to fit our setup
  if (!dct) {
    const double scale = 1.0 / ngrid;
    for (R_xlen_t i = 0; i < ngrid; i++)
      coef[i] *= scale;
  }
  return true;
}
#else
static bool dct_fftw(const double *val, const int *dims, const int ndim, const R_xlen_t ngrid, double *coef, bool dct,
                     int threads) {
  return false;
}
#endif

// The same transform without FFTW, by multiplying with a cosine matrix in each dimension
static void dct_matrix(const double *val, const int *dims, const int ndim, const R_xlen_t ngrid, double *coef,
                       bool dct) {
  double *src, *dest, *buf;
  double **mat;
  double beta = 0;

  buf = (double *)R_alloc(ngrid, sizeof(double));
  mat = (double **)R_alloc(ndim, sizeof(double *));
  // Create the needed transform matrices
  // reuse same dimension matrices
  for (int j = 0; j < ndim; j++) {
    int n = dims[j];
    if (n > 10000)
      Rf_warning("A dimension of length %d needs a large matrix without FFTW, which may run out of memory.", n);
    double *jmat = NULL;
    for (int k = 0; k < j; k++) {
      if (dims[k] == n) {
        jmat = mat[k];
        break;
      }
    }
    if (jmat != NULL) {
      mat[j] = jmat;
      continue;
    }
    jmat = mat[j] = (double *)R_alloc((size_t)n * n, sizeof(double));
    for (int k = 0; k < n; k++) {
      double *jkvec = &jmat[(R_xlen_t)k * n];
      for (int i = 0; i < n; i++) {
        jkvec[i] = cospi(k * (i + 0.5) / n);
      }
    }
  }
  // We will switch src and dest between coef and buf
  // We should end up with dest=coef, so if
  // ndim is odd we should start with src = coef, dest=buf
  if ((ndim & 1) == 1) {
    src = coef;
    dest = buf;
  } else {
    src = buf;
    dest = coef;
  }
  memcpy(dest, val, ngrid * sizeof(double));
  for (int i = ndim - 1; i >= 0; i--) {
    // transformation of dimension i, put in front
    int n = dims[i]; // length of transform
    int stride = (int)(ngrid / n);
    double alpha = dct ? 2.0 : 2.0 / n; // Constant for transform
    double *p = src;
    src = dest;
    dest = p;

    F77_CALL(dgemm)("TRANS", "TRANS", &n, &stride, &n, &alpha, mat[i], &n, src, &stride, &beta, dest, &n FCONE FCONE);
  }
}

static void chebyshev_coef(const double *val, const int *dims, const int ndim, double *coef, bool dct, int threads) {
  R_xlen_t ngrid = 1;
  for (int i = 0; i < ndim; i++)
    ngrid *= dims[i];

  if (!dct_fftw(val, dims, ndim, ngrid, coef, dct, threads))
    dct_matrix(val, dims, ndim, ngrid, coef, dct);

  if (!dct) {
    // We need to adjust the first element in each dimension by 0.5
    // The DCT-II isn't exactly equal to the Chebyshev transform
    R_xlen_t blocklen = 1; // length of block
    R_xlen_t stride = 1;   // distance between blocks
    for (int i = 0; i < ndim; i++) {
      stride *= dims[i];
      for (R_xlen_t j = 0; j < ngrid; j += stride) {
        for (R_xlen_t s = 0; s < blocklen; s++) {
          coef[j + s] *= 0.5;
        }
      }
      blocklen = stride;
    }
  }
}

SEXP c_chebyshev_coef(SEXP val, SEXP dct, SEXP threads) {
  int nthreads = Rf_asInteger(threads);
  bool use_dct = Rf_asLogical(dct);
  SEXP dim = Rf_getAttrib(val, R_DimSymbol);
  if (XLENGTH(val) > INT_MAX)
    Rf_error("`val` must have at most %d elements, not %lld.", INT_MAX, (long long)XLENGTH(val));
  // If no dim-attribute, assume one-dimensional
  const int len = (int)XLENGTH(val);
  int ndim = 1;
  const int *dims = &len;
  if (!Rf_isNull(dim)) {
    ndim = LENGTH(dim);
    if (ndim <= 0)
      Rf_error("`val` must have at least one dimension.");
    dims = INTEGER_RO(dim);
  }
  R_xlen_t ngrid = 1;
  for (int i = 0; i < ndim; i++)
    ngrid *= dims[i];
  if (ngrid == 0)
    Rf_error("`val` must have at least one element.");

  SEXP out = PROTECT(Rf_allocVector(REALSXP, ngrid));
  chebyshev_coef(REAL_RO(val), dims, ndim, REAL(out), use_dct, nthreads);
  Rf_setAttrib(out, R_DimSymbol, dim);
  Rf_setAttrib(out, R_DimNamesSymbol, Rf_getAttrib(val, R_DimNamesSymbol));
  UNPROTECT(1);

  return out;
}

// Index of the knot nearest to x, by bisection. The knots are strictly increasing or strictly decreasing.
static inline int nearest_knot(const double *axis, const int n, const double x) {
  const bool increasing = axis[n - 1] > axis[0];
  int lo = 0, hi = n - 1;
  while (hi - lo > 1) {
    const int mid = (lo + hi) / 2;
    if ((x >= axis[mid]) == increasing)
      lo = mid;
    else
      hi = mid;
  }
  return fabs(x - axis[lo]) <= fabs(x - axis[hi]) ? lo : hi;
}

// Next to a knot, or on an extremely fine or coarse grid, the terms w[i] / (xx - axis[i]) of the barycentric formula
// overflow or underflow. Dividing the distances xx - axis[i] by a power of two no larger than the distance to the
// nearest knot leaves every quotient at least 1 in magnitude. That keeps every term within its weight, and adds no
// rounding, since a division by a power of two is exact unless the quotient underflows. Returns that power of two, or
// 0 with knot set to the knot xx is on, whose value the interpolant takes there.
static inline double fh_scale(const double *axis, const int n, const double xx, int *knot) {
  *knot = nearest_knot(axis, n, xx);
  const double dist = xx - axis[*knot];
  if (dist == 0)
    return 0;
  *knot = -1;
  return ldexp(1.0, ilogb(dist));
}

// Whether a sum of barycentric terms neither overflowed nor underflowed. The terms that matter are then not subnormal.
static inline bool fh_in_range(const double denom) {
  return R_FINITE(denom) && fabs(denom) >= DBL_MIN / DBL_EPSILON;
}

// The barycentric formula along a single dimension, with the distances to the knots divided by scale. Stores the sum
// of the terms in denom.
static inline double fh_1d_scaled(const double *axis, const double *w, const int n, const double xx, const double *val,
                                  const double scale, double *denom) {
  double num = 0, sum = 0;
  for (int i = 0; i < n; i++) {
    const double term = w[i] / ((xx - axis[i]) / scale);
    num += term * val[i];
    sum += term;
  }
  *denom = sum;
  return num / sum;
}

// The barycentric formula along a single dimension.
static inline double fh_1d(const double *axis, const double *w, const int n, const double xx, const double *val) {
  // the interpolant is constant along a dimension with a single knot
  if (n == 1 && R_FINITE(xx))
    return val[0];
  double denom;
  const double value = fh_1d_scaled(axis, w, n, xx, val, 1.0, &denom);
  if (R_FINITE(value) && fh_in_range(denom))
    return value;
  int knot;
  const double scale = fh_scale(axis, n, xx, &knot);
  return knot >= 0 ? val[knot] : fh_1d_scaled(axis, w, n, xx, val, scale, &denom);
}

// The terms of the barycentric formula along one dimension, with the distances divided by scale, and their sum.
static inline double fh_terms(const double *axis, const double *w, const int n, const double xx, const double scale,
                              double *term) {
  double sum = 0;
  for (int i = 0; i < n; i++) {
    term[i] = w[i] / ((xx - axis[i]) / scale);
    sum += term[i];
  }
  return sum;
}

// The barycentric basis along one dimension at xx, the weight of each knot in the interpolant. The weights sum to 1.
// Returns the knot xx is on, whose value the interpolant takes there, or -1.
static inline int fh_basis(const double *axis, const double *w, const int n, const double xx, double *lambda) {
  // the interpolant is constant along a dimension with a single knot
  if (n == 1 && R_FINITE(xx))
    return 0;
  double denom = fh_terms(axis, w, n, xx, 1.0, lambda);
  if (!fh_in_range(denom)) {
    int knot;
    const double scale = fh_scale(axis, n, xx, &knot);
    if (knot >= 0)
      return knot;
    denom = fh_terms(axis, w, n, xx, scale, lambda);
  }
  for (int i = 0; i < n; i++)
    lambda[i] /= denom;
  return -1;
}

// The knot xx is on, or -1. A point is on the knot of a dimension with a single knot, along which the interpolant is
// constant.
static inline int fh_knot(const double *axis, const int n, const double xx) {
  if (n == 1)
    return R_FINITE(xx) ? 0 : -1;
  const int knot = nearest_knot(axis, n, xx);
  return xx == axis[knot] ? knot : -1;
}

// Contracts the values with the basis of every dimension but the first, and evaluates the values that are left with
// the barycentric formula, which needs no basis. A knot of the first dimension is looked up before the contraction, so
// that only the values there are contracted.
static double eval_fh(const double *x, const int ndim, const int *dims, const double **grid, const double **weights,
                      const double *val, const tensor_work *work) {
  if (ndim == 1)
    return fh_1d(grid[0], weights[0], dims[0], x[0], val);
  double *basis = work->basis;
  for (int d = ndim - 1; d >= 1; d--) {
    work->knot[d] = fh_basis(grid[d], weights[d], dims[d], x[d], basis);
    basis += dims[d];
  }
  const int first = fh_knot(grid[0], dims[0], x[0]);
  const double *left = tensor_contract(val, dims, ndim, first, work);
  return first >= 0 ? left[0] : fh_1d(grid[0], weights[0], dims[0], x[0], left);
}

SEXP c_eval_fh(SEXP x, SEXP grid, SEXP val, SEXP weights, SEXP threads) {
  R_xlen_t ngrid = 1;
  const double *valp = REAL_RO(val);
  SEXP dim = Rf_getAttrib(val, R_DimSymbol);
  const int *dims = INTEGER_RO(dim);
  const int ndim = LENGTH(dim);
  if (ndim <= 0)
    Rf_error("`val` must have at least one dimension.");
  if (Rf_isMatrix(x)) {
    if (ndim != Rf_nrows(x))
      Rf_error("`x` must have %d rows, one per dimension, not %d.", ndim, Rf_nrows(x));
  } else {
    if (ndim != LENGTH(x))
      Rf_error("`x` must have length %d, one per dimension, not %d.", ndim, LENGTH(x));
  }
  // This shouldn't happen, but we check it anyway since we'll bomb if it's wrong
  for (int i = 0; i < ndim; i++)
    ngrid *= dims[i];
  if (XLENGTH(val) != ngrid)
    Rf_error("`val` must have one value per grid point (%lld), not %lld.", (long long)ngrid, (long long)XLENGTH(val));

  if (LENGTH(grid) != ndim || LENGTH(weights) != ndim)
    Rf_error("`grid` and the weights must have %d dimensions, one per dimension of `val`, not %d and %d.", ndim,
             LENGTH(grid), LENGTH(weights));
  const double **gridp = (const double **)R_alloc(ndim, sizeof(double *));
  const double **weightsp = (const double **)R_alloc(ndim, sizeof(double *));
  for (int i = 0; i < ndim; i++) {
    SEXP axis = VECTOR_ELT(grid, i), w = VECTOR_ELT(weights, i);
    if (XLENGTH(axis) != dims[i] || XLENGTH(w) != dims[i])
      Rf_error("`grid` dimension %d and its weights must have %d points, one per value along it, not %lld and %lld.",
               i + 1, dims[i], (long long)XLENGTH(axis), (long long)XLENGTH(w));
    gridp[i] = REAL_RO(axis);
    weightsp[i] = REAL_RO(w);
  }
  const double *xp = REAL_RO(x);
  const int npoints = Rf_isMatrix(x) ? Rf_ncols(x) : 1;
  SEXP out = PROTECT(Rf_allocVector(REALSXP, npoints));
  double *outp = REAL(out);
  const int nthreads = clamp_threads(Rf_asInteger(threads), npoints);
  const tensor_work *work = alloc_tensor_work(dims, ndim, nthreads);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static) if (nthreads > 1)
#endif
  for (R_xlen_t i = 0; i < npoints; i++) {
    outp[i] = eval_fh(xp + i * ndim, ndim, dims, gridp, weightsp, valp, &work[thread_num()]);
  }
  UNPROTECT(1);
  return out;
}

static void fh_weights(const int last, const double *axis, const int degree, double *w, int threads) {
  // Only the ratios of the weights matter. Measuring the distances between knots in units of a power of two near the
  // extent of the grid keeps the weights from overflowing or underflowing on a very fine or very coarse grid, and adds
  // no rounding. The extent is halved, so that it does not overflow on a grid that spans most of the range of a double.
  const double extent = fabs(axis[last] / 2 - axis[0] / 2);
  const double unit = extent > 0 ? ldexp(1.0, ilogb(extent)) : 1.0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
  for (int k = 0; k <= last; k++) {
    const int start = (k < degree) ? 0 : k - degree, end = (k < last - degree) ? k : last - degree;
    double sum = 0.0;
    for (int i = start; i <= end; i++) {
      double prod = 1.0;
      for (int j = i; j <= i + degree; j++) {
        if (j == k)
          continue;
        prod *= (axis[k] - axis[j]) / unit;
      }
      sum += 1.0 / fabs(prod);
    }
    w[k] = sum * ((k % 2 != degree % 2) ? -1.0 : 1.0);
  }
  // Scale the largest weight to between 1/2 and 1 by a power of two, which adds no rounding, so that the scaled terms
  // of the barycentric formula stay within the values.
  double largest = 0;
  for (int k = 0; k <= last; k++)
    largest = fmax(largest, fabs(w[k]));
  if (largest > 0 && R_FINITE(largest)) {
    const double scale = ldexp(1.0, -ilogb(largest) - 1);
    for (int k = 0; k <= last; k++)
      w[k] *= scale;
  }
}

// Compute the weights for Floater-Hormann. Formula (18) of the FH-paper
SEXP c_fh_weights(SEXP grid, SEXP degree, SEXP threads) {
  if (LENGTH(grid) != LENGTH(degree))
    Rf_error("`degree` must have length %d, one per dimension of `grid`, not %d.", LENGTH(grid), LENGTH(degree));

  const int ndim = LENGTH(grid);
  const double *gridp[ndim];
  int *dims = (int *)R_alloc(ndim, sizeof(int));
  for (int i = 0; i < ndim; i++) {
    gridp[i] = REAL_RO(VECTOR_ELT(grid, i));
    dims[i] = LENGTH(VECTOR_ELT(grid, i));
  }
  double *wlist[ndim];
  SEXP out = PROTECT(Rf_allocVector(VECSXP, ndim));
  for (int i = 0; i < ndim; i++) {
    SET_VECTOR_ELT(out, i, Rf_allocVector(REALSXP, dims[i]));
    wlist[i] = REAL(VECTOR_ELT(out, i));
  }

  degree = PROTECT(Rf_coerceVector(degree, INTSXP));
  const int *degreep = INTEGER_RO(degree);
  int nthreads = Rf_asInteger(threads);
  for (int i = 0; i < ndim; i++) {
    // The paper use index from 0 to n, i.e. n+1 knots in each dimension. Therefore dims[i]-1
    fh_weights(dims[i] - 1, gridp[i], degreep[i], wlist[i], nthreads);
  }

  UNPROTECT(2);
  return out;
}

// The Clenshaw algorithm in one dimension.
static inline double chebyshev_clenshaw_1d(const double x, const int n, const double *coef) {
  const double x2 = 2.0 * x;
  double bn1 = 0, bn2 = 0, bn = 0;
  for (int i = n - 1; i > 0; i--) {
    bn2 = bn1;
    bn1 = bn;
    bn = x2 * bn1 - bn2 + coef[i];
  }
  return x * bn - bn1 + coef[0];
}

// The Clenshaw algorithm, recursing over the dimensions.
static double chebyshev_clenshaw(const double *x, const int ndim, const int *dims, const double *coef) {
  // not needed for correctness, it saves a recursion level
  if (ndim == 1)
    return chebyshev_clenshaw_1d(x[0], dims[0], coef);
  R_xlen_t stride = 1;
  const int last = ndim - 1;
  const int n = dims[last];
  double x2 = 2.0 * x[last], bn1 = 0, bn2 = 0, bn = 0;
  for (int i = 0; i < last; i++)
    stride *= dims[i];
  for (int i = n - 1; i >= 0; i--) {
    bn2 = bn1;
    bn1 = bn;
    bn = x2 * bn1 - bn2 + chebyshev_clenshaw(x, last, dims, &coef[i * stride]);
  }
  return bn - x[last] * bn1;
}

// The Chebyshev polynomials T_0, ..., T_{n - 1} at x.
static inline void chebyshev_basis(const double x, const int n, double *basis) {
  basis[0] = 1;
  if (n > 1)
    basis[1] = x;
  for (int i = 2; i < n; i++)
    basis[i] = 2 * x * basis[i - 1] - basis[i - 2];
}

// Contracts the coefficients with the Chebyshev polynomials of every dimension but the first, and evaluates the
// coefficients that are left with the Clenshaw algorithm, which needs no basis.
static double eval_chebyshev(const double *x, const int ndim, const int *dims, const double *coef,
                             const tensor_work *work) {
  if (ndim == 1)
    return chebyshev_clenshaw_1d(x[0], dims[0], coef);
  // Outside [-1, 1] the Chebyshev polynomials grow fast, and overflow where the Clenshaw recursion stays finite. It
  // also takes the missing and infinite coordinates.
  for (int d = 1; d < ndim; d++) {
    if (!(fabs(x[d]) <= 1))
      return chebyshev_clenshaw(x, ndim, dims, coef);
  }
  double *basis = work->basis;
  for (int d = ndim - 1; d >= 1; d--) {
    // T_0 is 1, so a dimension with a single coefficient is on its knot
    work->knot[d] = dims[d] == 1 ? 0 : -1;
    chebyshev_basis(x[d], dims[d], basis);
    basis += dims[d];
  }
  return chebyshev_clenshaw_1d(x[0], dims[0], tensor_contract(coef, dims, ndim, -1, work));
}

SEXP c_eval_chebyshev(SEXP x, SEXP coef, SEXP threads) {
  if (XLENGTH(coef) == 0)
    Rf_error("`coef` must have at least one element.");
  R_xlen_t ncoef = 1;
  const double *coefp = REAL_RO(coef);
  SEXP dim = Rf_getAttrib(coef, R_DimSymbol);
  const int *dims = INTEGER_RO(dim);
  const int ndim = LENGTH(dim);
  if (ndim <= 0)
    Rf_error("`coef` must have at least one dimension.");
  if (Rf_isMatrix(x)) {
    if (ndim != Rf_nrows(x))
      Rf_error("`x` must have %d rows, one per dimension, not %d.", ndim, Rf_nrows(x));
  } else {
    if (ndim != LENGTH(x))
      Rf_error("`x` must have length %d, one per dimension, not %d.", ndim, LENGTH(x));
  }
  // This shouldn't happen, but we check it anyway since we'll bomb if it's wrong
  for (int i = 0; i < ndim; i++)
    ncoef *= dims[i];
  if (XLENGTH(coef) != ncoef)
    Rf_error("`coef` must have %lld elements, the product of its dimensions, not %lld.", (long long)ncoef,
             (long long)XLENGTH(coef));

  const double *xp = REAL_RO(x);
  const int npoints = Rf_isMatrix(x) ? Rf_ncols(x) : 1;
  SEXP out = PROTECT(Rf_allocVector(REALSXP, npoints));
  double *outp = REAL(out);
  const int nthreads = clamp_threads(Rf_asInteger(threads), npoints);
  const tensor_work *work = alloc_tensor_work(dims, ndim, nthreads);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static) if (nthreads > 1)
#endif
  for (R_xlen_t i = 0; i < npoints; i++) {
    outp[i] = eval_chebyshev(xp + i * ndim, ndim, dims, coefp, &work[thread_num()]);
  }
  UNPROTECT(1);
  return out;
}

static inline double squared_distance(const double *x, const double *y, const int ndim) {
  double sqdist = 0.0;
  for (int i = 0; i < ndim; i++) {
    const double delta = x[i] - y[i];
    sqdist += delta * delta;
  }
  return sqdist;
}

static inline double polyharmonic_kernel(const double sqdist, const double k) {
  if (k < 0)
    return exp(k * sqdist);
  if (sqdist == 0)
    return 0.0;
  // r^k from r^2 by repeated squaring, times log(r) for even k. Only an odd k needs the square root.
  const int ki = (int)k;
  double value = ki % 2 == 1 ? sqrt(sqdist) : 0.5 * log(sqdist);
  double base = sqdist;
  for (int n = ki / 2; n > 0; n >>= 1) {
    if (n & 1)
      value *= base;
    base *= base;
  }
  return value;
}

SEXP c_polyharmonic_kernel_matrix(SEXP knots, SEXP k, SEXP threads) {
  const int ndim = Rf_nrows(knots), nknots = Rf_ncols(knots);
  const double *knotsp = REAL_RO(knots);
  const double kd = Rf_asReal(k);
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, nknots, nknots));
  double *outp = REAL(out);
#ifdef _OPENMP
  int nthreads = Rf_asInteger(threads);
#pragma omp parallel for num_threads(nthreads) schedule(guided) if (nknots > 1 && nthreads > 1)
#endif
  for (R_xlen_t j = 0; j < nknots; j++) {
    const double *knot = knotsp + j * ndim;
    double *col = outp + j * nknots;
    // Each knot pair contributes the same value to both halves of the matrix.
    for (R_xlen_t i = 0; i < j; i++) {
      const double sqdist = squared_distance(knotsp + i * ndim, knot, ndim);
      const double value = polyharmonic_kernel(sqdist, kd);
      col[i] = value;
      outp[i * nknots + j] = value;
    }
    col[j] = polyharmonic_kernel(0.0, kd);
  }
  UNPROTECT(1);
  return out;
}

static double eval_polyharmonic(const double *x, const double *knots, const double *w, const double *lw,
                                const double *center, const int ndim, const int nknots, const double k) {
  double sum = 0.0;
  for (R_xlen_t i = 0; i < nknots; i++) {
    const double sqdist = squared_distance(x, knots + i * ndim, ndim);
    sum += w[i] * polyharmonic_kernel(sqdist, k);
  }
  sum += lw[0];
  for (int i = 0; i < ndim; i++)
    sum += lw[i + 1] * (x[i] - center[i]);
  return sum;
}
SEXP c_eval_polyharmonic(SEXP x, SEXP knots, SEXP w, SEXP lw, SEXP center, SEXP k, SEXP threads) {
  const double *xp = REAL_RO(x);
  const double *knotsp = REAL_RO(knots);
  const double *wp = REAL_RO(w);
  const double *lwp = REAL_RO(lw);
  const double *centerp = REAL_RO(center);
  const double kd = Rf_asReal(k);
#ifdef _OPENMP
  int nthreads = Rf_asInteger(threads);
#endif
  const int ndim = Rf_nrows(knots), nknots = Rf_ncols(knots);
  if (XLENGTH(lw) != (R_xlen_t)ndim + 1 || XLENGTH(center) != ndim)
    Rf_error("The linear term needs one intercept, %d slopes, and %d center coordinates.", ndim, ndim);
  if (LENGTH(w) != nknots)
    Rf_error("The weights must have length %d, one per knot, not %d.", nknots, LENGTH(w));
  if (Rf_isMatrix(x)) {
    if (Rf_nrows(x) != ndim)
      Rf_error("`x` must have %d rows, one per dimension, not %d.", ndim, Rf_nrows(x));
  } else {
    if (LENGTH(x) != ndim)
      Rf_error("`x` must have length %d, one per dimension, not %d.", ndim, LENGTH(x));
  }
  const int npoints = Rf_isMatrix(x) ? Rf_ncols(x) : 1;
  SEXP out = PROTECT(Rf_allocVector(REALSXP, npoints));
  double *outp = REAL(out);

#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static) if (npoints > 1 && nthreads > 1)
#endif
  for (R_xlen_t i = 0; i < npoints; i++) {
    outp[i] = eval_polyharmonic(xp + i * ndim, knotsp, wp, lwp, centerp, ndim, nknots, kd);
  }
  UNPROTECT(1);
  return out;
}

SEXP c_eval_on_grid(SEXP fun, SEXP grid) {
  if (!Rf_isFunction(fun))
    Rf_error("`fun` must be a function.");
  const int ndim = LENGTH(grid);
  if (ndim == 0)
    Rf_error("`grid` must have at least one dimension.");
  const double **gridp = (const double **)R_alloc(ndim, sizeof(double *));
  int *index = (int *)R_alloc(ndim, sizeof(int));
  double *point = (double *)R_alloc(ndim, sizeof(double));
  R_xlen_t ngrid = 1;
  SEXP dim = PROTECT(Rf_allocVector(INTSXP, ndim));
  int *dims = INTEGER(dim);
  for (int i = 0; i < ndim; i++) {
    gridp[i] = REAL_RO(VECTOR_ELT(grid, i));
    dims[i] = LENGTH(VECTOR_ELT(grid, i));
    if (dims[i] == 0)
      Rf_error("`grid` dimension %d must have at least one point.", i + 1);
    if (ngrid > R_XLEN_T_MAX / dims[i])
      Rf_error("`grid` has too many points.");
    ngrid *= dims[i];
    index[i] = 0;
    point[i] = gridp[i][0];
  }

  SEXP call = PROTECT(Rf_lang2(fun, R_NilValue));
  SETCADR(call, Rf_allocVector(REALSXP, ndim));
  SEXP out = R_NilValue;
  PROTECT_INDEX out_index;
  PROTECT_WITH_INDEX(out, &out_index);
  double *outp = NULL;
  int nval = 0;
  for (R_xlen_t i = 0; i < ngrid; i++) {
    // The call holds one reference to its argument. Replace it if the callback kept another.
    SEXP arg = CADR(call);
    if (MAYBE_SHARED(arg)) {
      arg = Rf_allocVector(REALSXP, ndim);
      SETCADR(call, arg);
    }
    memcpy(REAL(arg), point, ndim * sizeof(double));

    PROTECT_INDEX val_index;
    SEXP val = Rf_eval(call, R_BaseEnv);
    PROTECT_WITH_INDEX(val, &val_index);
    if (!Rf_isNumeric(val))
      Rf_error("`fun` must return a numeric value.");
    const int len = LENGTH(val);
    if (i == 0) {
      nval = len;
      if (nval > 0 && ngrid > R_XLEN_T_MAX / nval)
        Rf_error("`fun` returns too many values on `grid` to store them.");
      REPROTECT(out = Rf_allocVector(REALSXP, ngrid * nval), out_index);
      outp = REAL(out);
    } else if (len != nval) {
      Rf_error("`fun` must return a value of length %d at every grid point, not %d.", nval, len);
    }
    if (nval > 0) {
      REPROTECT(val = Rf_coerceVector(val, REALSXP), val_index);
      memcpy(outp + i * nval, REAL_RO(val), nval * sizeof(double));
    }
    UNPROTECT(1);

    // Advance the first axis fastest, carrying into the next axis when one wraps.
    for (int axis = 0; axis < ndim; axis++) {
      const bool wrap = ++index[axis] == dims[axis];
      if (wrap)
        index[axis] = 0;
      point[axis] = gridp[axis][index[axis]];
      if (!wrap)
        break;
    }
  }

  // Set the dim-attribute
  if (nval == 1) {
    Rf_setAttrib(out, R_DimSymbol, dim);
  } else {
    SEXP new_dim = PROTECT(Rf_allocVector(INTSXP, ndim + 1));
    int *new_dimp = INTEGER(new_dim);
    new_dimp[0] = nval;
    memcpy(new_dimp + 1, dims, ndim * sizeof(int));
    Rf_setAttrib(out, R_DimSymbol, new_dim);
    UNPROTECT(1);
  }
  UNPROTECT(3);
  return out;
}

static double eval_multilinear(const double *x, const int ndim, const int *dims, const double **grid, const double *val,
                               const blend_type blend) {

  // the blended weights of the lower and upper end of the interval in each dimension
  double wlo[ndim], whi[ndim];
  R_xlen_t hi_corner = 0;
  double sum = 0;
  // For each dimension, find the grid interval holding x and the weight within it, and accumulate the
  // linear position hi_corner of the upper corner. Points outside the grid use the outermost interval.

  R_xlen_t stride = 1;
  for (int i = 0; i < ndim; i++) {
    if (ISNAN(x[i]))
      return x[i];
    const double *axis = grid[i];
    // upper end of the grid interval holding x[i]
    const int hi = find_interval(axis, dims[i], x[i]) + 1;
    const double weight = (x[i] - axis[hi - 1]) / (axis[hi] - axis[hi - 1]);
    whi[i] = blend_fun(weight, blend);
    wlo[i] = blend_fun(1 - weight, blend);
    hi_corner += stride * hi;
    stride *= dims[i];
  }

  // loop over the corners of the box, sum values with weights
  double wsum = 0.0;
  for (int i = 0; i < (1 << ndim); i++) {
    // i represents a corner. bit=1 if upper corner, 0 if lower corner.
    // We should find its weight
    // it's a product of the weights from each dimension
    R_xlen_t corner = hi_corner;
    R_xlen_t stride = 1;
    double cw = 1;
    for (int j = 0; j < ndim; j++) {
      if ((1 << j) & i) {
        cw *= whi[j];
      } else {
        cw *= wlo[j];
        corner -= stride;
      }
      stride *= dims[j];
    }
    wsum += cw;
    sum += cw * val[corner];
  }
  return sum / wsum;
}

SEXP c_eval_multilinear(SEXP x, SEXP grid, SEXP val, SEXP blend, SEXP threads) {
  const int ndim = LENGTH(grid);
  R_xlen_t ngrid = 1;
  int dims[ndim];
#ifdef _OPENMP
  int nthreads = Rf_asInteger(threads);
#endif
  const double *gridp[ndim];
  blend_type btype = (blend_type)Rf_asInteger(blend);
  if (!Rf_isReal(val))
    Rf_error("`val` must be numeric.");
  if (!Rf_isReal(x))
    Rf_error("`x` must be numeric.");
  if (Rf_isMatrix(x) && Rf_nrows(x) != ndim)
    Rf_error("`x` must have %d rows, one per dimension, not %d.", ndim, Rf_nrows(x));
  if (!Rf_isMatrix(x) && LENGTH(x) != ndim)
    Rf_error("`x` must have length %d, one per dimension, not %d.", ndim, LENGTH(x));

  for (int i = 0; i < ndim; i++) {
    dims[i] = LENGTH(VECTOR_ELT(grid, i));
    gridp[i] = REAL_RO(VECTOR_ELT(grid, i));
    ngrid *= dims[i];
  }

  if (XLENGTH(val) != ngrid)
    Rf_error("`val` must have one value per grid point (%lld), not %lld.", (long long)ngrid, (long long)XLENGTH(val));
  const int npoints = Rf_isMatrix(x) ? Rf_ncols(x) : 1;
  const double *xp = REAL_RO(x);
  SEXP out = PROTECT(Rf_allocVector(REALSXP, npoints));
  double *outp = REAL(out);
  const double *valp = REAL_RO(val);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static) if (npoints > 1 && nthreads > 1)
#endif
  for (R_xlen_t i = 0; i < npoints; i++) {
    outp[i] = eval_multilinear(xp + i * ndim, ndim, dims, gridp, valp, btype);
  }
  UNPROTECT(1);
  return out;
}

// Saved simplex interpolants store these fields in this order.
enum {
  SIMPLEX_LU,
  SIMPLEX_PIVOTS,
  SIMPLEX_BBOX,
  SIMPLEX_GRID_BOUNDS,
  SIMPLEX_CELLS_PER_AXIS,
  SIMPLEX_OFFSETS,
  SIMPLEX_ITEMS,
  SIMPLEX_FIELD_COUNT
};

// A uniform grid over the knots. Cell i lists the simplices items[offsets[i]] .. items[offsets[i + 1] - 1]
// whose bounding box overlaps it.
typedef struct {
  const double *lo, *hi, *inv;
  int m;
  const int *offsets, *items;
} simplex_grid;

static int grid_cell(const double v, const double lo, const double inv, const int m) {
  const int c = (int)((v - lo) * inv);
  return c < 0 ? 0 : (c >= m ? m - 1 : c);
}

static void barycentric(const double *x, const R_xlen_t simplex, const double *lumats, const int *pivots,
                        const int ndim, double *bary) {
  int nvert = ndim + 1, one = 1, info;
  memcpy(bary, x, ndim * sizeof(double));
  bary[ndim] = 1.0;
  F77_CALL(dgetrs)("N", &nvert, &one, lumats + simplex * nvert * nvert, &nvert, pivots + simplex * nvert, bary, &nvert,
                   &info FCONE);
}

// Whether simplex holds x. If so, bary has the barycentric coordinates of x.
static bool in_simplex(const double *x, const R_xlen_t simplex, const double *lumats, const int *pivots,
                       const double *bbox, const int ndim, double *bary) {
  // x must be in the bounding box
  const double *box = bbox + simplex * 2 * ndim;
  for (int i = 0; i < ndim; i++) {
    if (x[i] < box[0] || x[i] > box[1])
      return false;
    box += 2;
  }
  // bounding box matches. Transform to barycentric coordinates, check that they are positive.
  barycentric(x, simplex, lumats, pivots, ndim, bary);
  for (int d = 0; d <= ndim; d++)
    if (bary[d] < -1e-10)
      return false;
  return true;
}

// The blended value in a simplex with vertices tri, at barycentric coordinates bary
static double simplex_value(const double *bary, const int *tri, const double *val, const int nvert,
                            const blend_type blend) {
  if (blend == BLEND_SQUARE) {
    // the value at the vertex with the largest barycentric coordinate
    int largest = 0;
    for (int d = 1; d < nvert; d++)
      if (bary[d] > bary[largest])
        largest = d;
    return val[tri[largest] - 1];
  }
  double sum = 0;
  double wsum = 0;
  for (int d = 0; d < nvert; d++) {
    // rounding can put a barycentric coordinate slightly outside [0, 1]; <= also turns -0.0 into 0
    const double coord = bary[d] <= 0 ? 0 : (bary[d] >= 1 ? 1 : bary[d]);
    const double w = blend_fun(coord, blend);
    if (w == 0)
      continue;
    wsum += w;
    sum += w * val[tri[d] - 1];
  }
  return sum / wsum;
}

static double eval_simplexlinear(const double *x, const double *knots, const int *dtri, const double *lumats,
                                 const int *pivots, const double *bbox, bool epol, const double *val, const int ndim,
                                 const int nsimplex, int nknots, blend_type blend, const simplex_grid *sg) {

  for (int i = 0; i < ndim; i++)
    if (ISNAN(x[i]))
      return x[i];

  const int nvert = ndim + 1;
  double bary[nvert];
  // Only the simplices whose bounding box overlaps the grid cell of x can hold it. They are listed in
  // increasing order, so the first hit is the same simplex a scan of all of them finds.
  R_xlen_t cell = 0, stride = 1;
  for (int i = 0; i < ndim; i++) {
    if (x[i] < sg->lo[i] || x[i] > sg->hi[i]) {
      cell = -1;
      break;
    }
    cell += stride * grid_cell(x[i], sg->lo[i], sg->inv[i], sg->m);
    stride *= sg->m;
  }
  if (cell >= 0) {
    const int *cand = sg->items + sg->offsets[cell];
    const int ncand = sg->offsets[cell + 1] - sg->offsets[cell];
    for (int c = 0; c < ncand; c++) {
      if (in_simplex(x, cand[c], lumats, pivots, bbox, ndim, bary))
        return simplex_value(bary, dtri + (R_xlen_t)cand[c] * nvert, val, nvert, blend);
    }
  }

  if (epol) {
    // Find the closest knot
    double mindist = INFINITY;
    int nearknot = 0;
    for (int k = 0; k < nknots; k++) {
      const double dist = squared_distance(x, knots + (R_xlen_t)k * ndim, ndim);
      if (dist < mindist) {
        mindist = dist;
        nearknot = k;
      }
    }

    R_xlen_t nearest = -1;
    for (R_xlen_t simplex = 0; simplex < nsimplex; simplex++) {
      for (int j = 0; j < nvert; j++)
        if (dtri[simplex * nvert + j] == nearknot + 1) {
          nearest = simplex;
          break;
        }
      if (nearest != -1)
        break;
    }

    if (nearest == -1)
      return NA_REAL;
    const int *tri = dtri + nearest * nvert;
    barycentric(x, nearest, lumats, pivots, ndim, bary);
    double sum = 0;
    for (int d = 0; d < nvert; d++)
      sum += bary[d] * val[tri[d] - 1];
    return sum;
  }
  return NA_REAL;
}

SEXP c_eval_simplexlinear(SEXP x, SEXP knots, SEXP dtri, SEXP simplices, SEXP val, SEXP epol, SEXP blend,
                          SEXP threads) {
  const int *dtrip = INTEGER_RO(dtri);
  const int nsimplex = Rf_ncols(dtri);
  const double *lumats = REAL_RO(VECTOR_ELT(simplices, SIMPLEX_LU));
  const int *pivots = INTEGER_RO(VECTOR_ELT(simplices, SIMPLEX_PIVOTS));
  const double *bbox = REAL_RO(VECTOR_ELT(simplices, SIMPLEX_BBOX));
  const double *xp = REAL_RO(x);
  const int ndim = Rf_nrows(knots);
  const int npoints = Rf_ncols(x);
  if (Rf_nrows(x) != ndim)
    Rf_error("`x` must have %d rows, one per dimension, not %d.", ndim, Rf_nrows(x));
  const int nknots = Rf_ncols(knots);
  if (XLENGTH(val) != nknots)
    Rf_error("`val` must have one value per knot (%d), not %lld.", nknots, (long long)XLENGTH(val));
  const double *knotsp = REAL_RO(knots);
  const double *valp = REAL_RO(val);
#ifdef _OPENMP
  int nthreads = Rf_asInteger(threads);
#endif
  SEXP out = PROTECT(Rf_allocVector(REALSXP, Rf_ncols(x)));
  double *outp = REAL(out);
  bool use_epol = Rf_asLogical(epol);
  blend_type btype = (blend_type)Rf_asInteger(blend);
  const double *bounds = REAL_RO(VECTOR_ELT(simplices, SIMPLEX_GRID_BOUNDS));
  const simplex_grid sg = {
      .lo = bounds,
      .hi = bounds + ndim,
      .inv = bounds + 2 * ndim,
      .m = Rf_asInteger(VECTOR_ELT(simplices, SIMPLEX_CELLS_PER_AXIS)),
      .offsets = INTEGER_RO(VECTOR_ELT(simplices, SIMPLEX_OFFSETS)),
      .items = INTEGER_RO(VECTOR_ELT(simplices, SIMPLEX_ITEMS)),
  };

#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(guided) if (nthreads > 1 && npoints > 1)
#endif
  for (R_xlen_t i = 0; i < npoints; i++) {
    outp[i] = eval_simplexlinear(xp + i * ndim, knotsp, dtrip, lumats, pivots, bbox, use_epol, valp, ndim, nsimplex,
                                 nknots, btype, &sg);
  }
  UNPROTECT(1);
  return out;
}

// The cells c0[j] .. c1[j] of the grid that a bounding box overlaps in each dimension, and how many cells that is
static R_xlen_t box_cells(const double *box, const double *lo, const double *inv, const int m, const int ndim, int *c0,
                          int *c1) {
  R_xlen_t ncells = 1;
  for (int j = 0; j < ndim; j++) {
    c0[j] = grid_cell(box[2 * j], lo[j], inv[j], m);
    c1[j] = grid_cell(box[2 * j + 1], lo[j], inv[j], m);
    ncells *= c1[j] - c0[j] + 1;
  }
  return ncells;
}

// The position of the cell with coordinates cc in the list of cells
static R_xlen_t cell_index(const int *cc, const int m, const int ndim) {
  R_xlen_t cell = 0, stride = 1;
  for (int j = 0; j < ndim; j++) {
    cell += stride * cc[j];
    stride *= m;
  }
  return cell;
}

// Step cc to the next cell in c0 .. c1. Returns false after the last one.
static bool next_cell(int *cc, const int *c0, const int *c1, const int ndim) {
  for (int j = 0; j < ndim; j++) {
    if (cc[j] < c1[j]) {
      cc[j]++;
      return true;
    }
    cc[j] = c0[j];
  }
  return false;
}

// Index the simplices by a uniform grid over the knots.
static void build_simplex_grid(SEXP out, const double *bbox, const int ndim, const int nsimplex) {
  // the bounds of the grid, and the number of cells per unit length in each dimension
  SEXP bounds = Rf_allocVector(REALSXP, 3 * ndim);
  SET_VECTOR_ELT(out, SIMPLEX_GRID_BOUNDS, bounds);
  double *lo = REAL(bounds), *hi = lo + ndim, *inv = lo + 2 * ndim;
  for (int j = 0; j < ndim; j++) {
    lo[j] = INFINITY;
    hi[j] = -INFINITY;
  }
  for (R_xlen_t s = 0; s < nsimplex; s++) {
    const double *box = bbox + s * 2 * ndim;
    for (int j = 0; j < ndim; j++) {
      if (box[2 * j] < lo[j])
        lo[j] = box[2 * j];
      if (box[2 * j + 1] > hi[j])
        hi[j] = box[2 * j + 1];
    }
  }

  // About one cell per simplex, with m cells in each dimension, halved while the simplices overlap too many
  int *c0 = (int *)R_alloc(ndim, sizeof(int)), *c1 = (int *)R_alloc(ndim, sizeof(int));
  int *cc = (int *)R_alloc(ndim, sizeof(int));
  // the lists of all cells together hold at most 16 entries per simplex
  const R_xlen_t maxitems = nsimplex < INT_MAX / 16 ? 16 * (R_xlen_t)nsimplex : INT_MAX;
  int m = nsimplex > 0 ? (int)floor(pow((double)nsimplex, 1.0 / ndim)) : 1;
  if (m < 1)
    m = 1;
  R_xlen_t nitems;
  for (;; m /= 2) {
    for (int j = 0; j < ndim; j++)
      inv[j] = hi[j] > lo[j] ? m / (hi[j] - lo[j]) : 0.0;
    nitems = 0;
    for (R_xlen_t s = 0; s < nsimplex && nitems <= maxitems; s++)
      nitems += box_cells(bbox + s * 2 * ndim, lo, inv, m, ndim, c0, c1);
    if (m == 1 || nitems <= maxitems)
      break;
  }
  R_xlen_t ncells = 1;
  for (int j = 0; j < ndim; j++)
    ncells *= m;
  SET_VECTOR_ELT(out, SIMPLEX_CELLS_PER_AXIS, Rf_ScalarInteger(m));

  SEXP offsets = Rf_allocVector(INTSXP, ncells + 1);
  SET_VECTOR_ELT(out, SIMPLEX_OFFSETS, offsets);
  SEXP items = Rf_allocVector(INTSXP, nitems);
  SET_VECTOR_ELT(out, SIMPLEX_ITEMS, items);
  int *offsetsp = INTEGER(offsets), *itemsp = INTEGER(items);

  // count the simplices of each cell
  memset(offsetsp, 0, (ncells + 1) * sizeof(int));
  for (R_xlen_t s = 0; s < nsimplex; s++) {
    box_cells(bbox + s * 2 * ndim, lo, inv, m, ndim, c0, c1);
    memcpy(cc, c0, ndim * sizeof(int));
    do {
      offsetsp[cell_index(cc, m, ndim) + 1]++;
    } while (next_cell(cc, c0, c1, ndim));
  }
  for (R_xlen_t i = 0; i < ncells; i++)
    offsetsp[i + 1] += offsetsp[i];

  // fill in the simplices in increasing order, next[i] is the free position in the list of cell i
  int *next = (int *)R_alloc(ncells, sizeof(int));
  memcpy(next, offsetsp, ncells * sizeof(int));
  for (R_xlen_t s = 0; s < nsimplex; s++) {
    box_cells(bbox + s * 2 * ndim, lo, inv, m, ndim, c0, c1);
    memcpy(cc, c0, ndim * sizeof(int));
    do {
      itemsp[next[cell_index(cc, m, ndim)]++] = (int)s;
    } while (next_cell(cc, c0, c1, ndim));
  }
}

SEXP c_make_simplexlinear(SEXP dtri, SEXP knots, SEXP threads) {
#ifdef _OPENMP
  int nthreads = Rf_asInteger(threads);
#endif
  const int *dtrip = INTEGER_RO(dtri);
  const double *knotsp = REAL_RO(knots);
  const int ndim = Rf_nrows(knots);
  const int nsimplex = Rf_ncols(dtri);
  int nvert = ndim + 1;
  // The LU factors, pivots and bounding boxes of the simplices, then the grid that indexes them
  SEXP out = PROTECT(Rf_allocVector(VECSXP, SIMPLEX_FIELD_COUNT));
  // Allocate everything before parallel for
  SET_VECTOR_ELT(out, SIMPLEX_LU, Rf_allocVector(REALSXP, (R_xlen_t)nsimplex * nvert * nvert));
  SET_VECTOR_ELT(out, SIMPLEX_PIVOTS, Rf_allocVector(INTSXP, (R_xlen_t)nsimplex * nvert));
  SET_VECTOR_ELT(out, SIMPLEX_BBOX, Rf_allocMatrix(REALSXP, 2 * ndim, nsimplex));
  double *lumats = REAL(VECTOR_ELT(out, SIMPLEX_LU));
  int *pivots = INTEGER(VECTOR_ELT(out, SIMPLEX_PIVOTS));
  double *bbox = REAL(VECTOR_ELT(out, SIMPLEX_BBOX));

#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static) if (nthreads > 1 && nsimplex > 1)
#endif
  for (R_xlen_t simplex = 0; simplex < nsimplex; simplex++) {
    const int *tri = dtrip + simplex * nvert;
    int *pivot = pivots + simplex * nvert;
    for (int j = 0; j < nvert; j++)
      pivot[j] = j + 1;
    double *lumat = lumats + simplex * nvert * nvert;
    int info;
    double *box = bbox + simplex * 2 * ndim;
    for (int j = 0; j < ndim; j++) {
      box[2 * j] = INFINITY;
      box[2 * j + 1] = -INFINITY;
    }
    // Copy all vertices into mat, with a final row of ones to LU-factorize
    // Preparation for transforming into barycentric coordinates
    for (int v = 0; v < nvert; v++) {
      const double *knot = knotsp + (tri[v] - 1) * ndim;
      for (int j = 0; j < ndim; j++) {
        lumat[v * nvert + j] = knot[j];
        if (knot[j] < box[2 * j])
          box[2 * j] = knot[j];
        if (knot[j] > box[2 * j + 1])
          box[2 * j + 1] = knot[j];
      }
      lumat[v * nvert + ndim] = 1.0;
    }
    F77_CALL(dgetrf)(&nvert, &nvert, lumat, &nvert, pivot, &info);
  }

  build_simplex_grid(out, bbox, ndim, nsimplex);

  UNPROTECT(1);
  return out;
}

SEXP c_has_fftw(void) {
#ifdef HAVE_FFTW
  return Rf_ScalarLogical(TRUE);
#else
  return Rf_ScalarLogical(FALSE);
#endif
}

SEXP c_has_openmp(void) {
#ifdef _OPENMP
  return Rf_ScalarLogical(TRUE);
#else
  return Rf_ScalarLogical(FALSE);
#endif
}
