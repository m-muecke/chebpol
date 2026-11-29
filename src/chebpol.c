#include "chebpol.h"
#ifdef HAVE_FFTW
#include <fftw3.h>
#endif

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
      plan = fftw_plan_guru_r2r(1, &dim, 0, NULL, coef, coef, &kind, FFTW_ESTIMATE);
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

static double eval_fh(const double *x, const int ndim, const int *dims, const double **grid, const double *val,
                      const double **weights) {
  if (ndim == 0)
    return val[0];
  R_xlen_t stride = 1;
  const int last = ndim - 1;
  const int n = dims[last];
  const double xx = x[last];
  const double *axis = grid[last];
  const double *w = weights[last];
  for (int i = 0; i < last; i++)
    stride *= dims[i];
  double num = 0, denom = 0;

  // x lies on a knot, to within the rounding of a grid of this extent
  const double tol = 10.0 * DBL_EPSILON * fabs(axis[n - 1] - axis[0]);
  for (int i = 0; i < n; i++) {
    if (fabs(xx - axis[i]) <= tol)
      return eval_fh(x, last, dims, grid, &val[i * stride], weights);
  }

  // save a recursion step
  if (last == 0) {
    for (int i = 0; i < n; i++) {
      const double v = val[i];
      double pole = w[i] / (xx - axis[i]);
      num += pole * v;
      denom += pole;
    }
    return num / denom;
  }
  for (int i = 0; i < n; i++) {
    const double v = eval_fh(x, last, dims, grid, &val[i * stride], weights);
    double pole = w[i] / (xx - axis[i]);
    num += pole * v;
    denom += pole;
  }
  return num / denom;
}

SEXP c_eval_fh(SEXP x, SEXP grid, SEXP val, SEXP weights, SEXP threads) {
  R_xlen_t ngrid = 1;
  const double *valp = REAL_RO(val);
#ifdef _OPENMP
  int nthreads = Rf_asInteger(threads);
#endif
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
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static) if (npoints > 1 && nthreads > 1)
#endif
  for (R_xlen_t i = 0; i < npoints; i++) {
    outp[i] = eval_fh(xp + i * ndim, ndim, dims, gridp, valp, weightsp);
  }
  UNPROTECT(1);
  return out;
}

static void fh_weights(const int last, const double *axis, const int degree, double *w, int threads) {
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
        prod *= axis[k] - axis[j];
      }
      sum += 1.0 / fabs(prod);
    }
    w[k] = sum * ((k % 2 != degree % 2) ? -1.0 : 1.0);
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

static double eval_chebyshev(const double *x, const int ndim, const int *dims, const double *coef) {
  if (ndim == 0)
    return coef[0];
  // Otherwise, use the Clenshaw algorithm
  R_xlen_t stride = 1;
  const int last = ndim - 1;
  const int n = dims[last];
  double x2 = 2.0 * x[last], bn1 = 0, bn2 = 0, bn = 0;

  // not needed for correctness, it saves a recursion level
  if (last == 0) {
    for (int i = n - 1; i > 0; i--) {
      bn2 = bn1;
      bn1 = bn;
      bn = x2 * bn1 - bn2 + coef[i];
    }
    return x[0] * bn - bn1 + coef[0];
  }
  for (int i = 0; i < last; i++)
    stride *= dims[i];
  for (int i = n - 1; i >= 0; i--) {
    bn2 = bn1;
    bn1 = bn;
    bn = x2 * bn1 - bn2 + eval_chebyshev(x, last, dims, &coef[i * stride]);
  }
  return bn - x[last] * bn1;
}

SEXP c_eval_chebyshev(SEXP x, SEXP coef, SEXP threads) {
  if (XLENGTH(coef) == 0)
    Rf_error("`coef` must have at least one element.");
  R_xlen_t ncoef = 1;
  const double *coefp = REAL_RO(coef);
#ifdef _OPENMP
  int nthreads = Rf_asInteger(threads);
#endif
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
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static) if (npoints > 1 && nthreads > 1)
#endif
  for (R_xlen_t i = 0; i < npoints; i++) {
    outp[i] = eval_chebyshev(xp + i * ndim, ndim, dims, coefp);
  }
  UNPROTECT(1);
  return out;
}

static double eval_polyharmonic(const double *x, const double *knots, const double *w, const double *lw,
                                const double *center, const int ndim, const int nknots, const double k) {
  // Find squared distance to each knot
  int ki = (int)k;
  double sum = 0.0;
  if (k < 0) {
    for (R_xlen_t i = 0; i < nknots; i++) {
      const double *kn = &knots[i * ndim];
      double sqdist = 0.0;
      for (int j = 0; j < ndim; j++)
        sqdist += (x[j] - kn[j]) * (x[j] - kn[j]);
      sum += w[i] * exp(k * sqdist);
    }
  } else if (ki % 2 == 1) {
    for (R_xlen_t i = 0; i < nknots; i++) {
      const double *kn = &knots[i * ndim];
      double sqdist = 0.0;
      for (int j = 0; j < ndim; j++)
        sqdist += (x[j] - kn[j]) * (x[j] - kn[j]);
      if (sqdist == 0)
        continue;
      sum += w[i] * R_pow_di(sqrt(sqdist), ki);
    }
  } else {
    for (R_xlen_t i = 0; i < nknots; i++) {
      const double *kn = &knots[i * ndim];
      double sqdist = 0.0;
      for (int j = 0; j < ndim; j++)
        sqdist += (x[j] - kn[j]) * (x[j] - kn[j]);
      if (sqdist == 0)
        continue;
      sum += w[i] * log(sqrt(sqdist)) * R_pow_di(sqrt(sqdist), ki);
    }
  }
  // Older saved interpolants store the affine term in the original coordinates.
  sum += lw[0];
  if (center == NULL) {
    for (int i = 0; i < ndim; i++)
      sum += lw[i + 1] * x[i];
  } else {
    for (int i = 0; i < ndim; i++)
      sum += lw[i + 1] * (x[i] - center[i]);
  }
  return sum;
}
SEXP c_eval_polyharmonic(SEXP x, SEXP knots, SEXP w, SEXP lw, SEXP k, SEXP threads) {
  const double *xp = REAL_RO(x);
  const double *knotsp = REAL_RO(knots);
  const double *wp = REAL_RO(w);
  const double *lwp = REAL_RO(lw);
  double kd = Rf_asReal(k);
#ifdef _OPENMP
  int nthreads = Rf_asInteger(threads);
#endif
  const int ndim = Rf_nrows(knots);
  const R_xlen_t nweights = (R_xlen_t)ndim + 1;
  const double *center = NULL;
  if (XLENGTH(lw) == nweights + ndim)
    center = lwp + nweights;
  else if (XLENGTH(lw) != nweights)
    Rf_error("The affine term must contain an intercept and one slope per dimension, with an optional center.");
  if (LENGTH(w) != Rf_ncols(knots))
    Rf_error("The weights must have length %d, one per knot, not %d.", Rf_ncols(knots), LENGTH(w));
  if (Rf_isMatrix(x)) {
    if (Rf_nrows(x) != Rf_nrows(knots))
      Rf_error("`x` must have %d rows, one per dimension, not %d.", Rf_nrows(knots), Rf_nrows(x));
  } else {
    if (Rf_length(x) != Rf_nrows(knots))
      Rf_error("`x` must have length %d, one per dimension, not %d.", Rf_nrows(knots), Rf_length(x));
  }
  const int npoints = Rf_isMatrix(x) ? Rf_ncols(x) : 1;
  SEXP out = PROTECT(Rf_allocVector(REALSXP, npoints));
  double *outp = REAL(out);
  const int nknots = Rf_ncols(knots);

#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static) if (npoints > 1 && nthreads > 1)
#endif
  for (R_xlen_t i = 0; i < npoints; i++) {
    outp[i] = eval_polyharmonic(xp + i * ndim, knotsp, wp, lwp, center, ndim, nknots, kd);
  }
  UNPROTECT(1);
  return out;
}

// an R-free evalongrid. Recursive
static void eval_on_grid(void (*fun)(double *point, double *y, int nval, void *ud), double *point, const double **grid,
                         const int *dims, const int ndim, const int nval, double *out, void *userdata) {
  int last = ndim - 1;
  R_xlen_t stride = nval;

  if (ndim == 0) {
    fun(point, &out[0], nval, userdata);
    return;
  }

  for (int i = 0; i < last; i++)
    stride *= dims[i];
  for (int i = 0; i < dims[last]; i++) {
    point[last] = grid[last][i];
    eval_on_grid(fun, point, grid, dims, last, nval, &out[i * stride], userdata);
  }
}

// The call to the R function, and its value at the first grid point until the traversal has used it
typedef struct {
  SEXP call;
  SEXP first;
} grid_call;

static void call_fun(double *point, double *y, const int nval, void *userdata) {
  grid_call *gcall = (grid_call *)userdata;
  // The first grid point was evaluated to find the length of the value, don't call the function there again
  if (gcall->first != NULL) {
    memcpy(y, REAL_RO(gcall->first), nval * sizeof(double));
    gcall->first = NULL;
    return;
  }
  SEXP call = gcall->call;
  // Reuse the argument vector of the previous call, unless the function kept a reference to it.
  // The call holds one reference itself, so the vector is shared only if something else does too.
  SEXP arg = CADR(call);
  const R_xlen_t ndim = XLENGTH(arg);
  if (MAYBE_SHARED(arg)) {
    arg = Rf_allocVector(REALSXP, ndim);
    SETCADR(call, arg);
  }
  if (ndim > 0)
    memcpy(REAL(arg), point, ndim * sizeof(double));
  PROTECT_INDEX ipx;
  SEXP val = Rf_eval(call, R_BaseEnv);
  PROTECT_WITH_INDEX(val, &ipx);
  if (!Rf_isNumeric(val))
    Rf_error("`fun` must return a numeric value.");
  if (LENGTH(val) != nval)
    Rf_error("`fun` must return a value of length %d at every grid point, not %d.", nval, LENGTH(val));
  REPROTECT(val = Rf_coerceVector(val, REALSXP), ipx);
  memcpy(y, REAL_RO(val), nval * sizeof(double));
  UNPROTECT(1);
}

SEXP c_eval_on_grid(SEXP fun, SEXP grid) {
  if (!Rf_isFunction(fun))
    Rf_error("`fun` must be a function.");
  const int ndim = LENGTH(grid);
  if (ndim == 0)
    Rf_error("`grid` must have at least one dimension.");
  const double *gridp[ndim];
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
  }

  // Create a call to fun
  SEXP call = PROTECT(Rf_lang2(fun, R_NilValue));
  // and an argument list to it
  SEXP arg = PROTECT(Rf_allocVector(REALSXP, ndim));
  SETCADR(call, arg);

  // find the dimension of the result from the value at the first grid point
  for (int i = 0; i < ndim; i++)
    REAL(arg)[i] = gridp[i][0];
  SEXP val = PROTECT(Rf_eval(call, R_BaseEnv));
  if (!Rf_isNumeric(val))
    Rf_error("`fun` must return a numeric value.");
  const int nval = LENGTH(val);
  grid_call gcall = {call, PROTECT(Rf_coerceVector(val, REALSXP))};
  if (nval > 0 && ngrid > R_XLEN_T_MAX / nval)
    Rf_error("`fun` returns too many values on `grid` to store them.");

  // Now, fill in the grid points one by one in a buffer, call_fun copies it into the call
  SEXP out = PROTECT(Rf_allocVector(REALSXP, ngrid * nval));
  double *point = (double *)R_alloc(ndim, sizeof(double));
  eval_on_grid(call_fun, point, gridp, dims, ndim, nval, REAL(out), (void *)&gcall);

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
  UNPROTECT(6);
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
  blend_type btype = BLEND_LINEAR;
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
  if (!Rf_isNull(blend))
    btype = (blend_type)Rf_asInteger(blend);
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

SEXP c_sq_dists(SEXP x1, SEXP x2, SEXP threads) {
  // The squared distance from each column of x1 to each column of x2, with one row per column of x1
  const int r1 = Rf_nrows(x1), c1 = Rf_ncols(x1), r2 = Rf_nrows(x2), c2 = Rf_ncols(x2);
  const R_xlen_t n = (R_xlen_t)c1 * c2;
#ifdef _OPENMP
  int nthreads = Rf_asInteger(threads);
#endif
  SEXP out = PROTECT(Rf_allocVector(REALSXP, n));
  double *outp = REAL(out);
  const double *x1p = REAL_RO(x1), *x2p = REAL_RO(x2);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static) if (nthreads > 1 && c2 > 1)
#endif
  for (R_xlen_t j = 0; j < c2; j++) {
    const double *p2 = x2p + j * r2;
    for (R_xlen_t i = 0; i < c1; i++) {
      const double *p1 = x1p + i * r1;
      double csum = 0.0;
      for (int k = 0; k < r1; k++) {
        csum += (p1[k] - p2[k]) * (p1[k] - p2[k]);
      }
      outp[i + j * c1] = csum;
    }
  }
  SEXP dim = PROTECT(Rf_allocVector(INTSXP, 2));
  INTEGER(dim)[0] = c1;
  INTEGER(dim)[1] = c2;
  Rf_setAttrib(out, R_DimSymbol, dim);
  UNPROTECT(2);
  return out;
}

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
  int nvert = ndim + 1, one = 1, info;
  memcpy(bary, x, ndim * sizeof(double));
  bary[ndim] = 1.0;
  F77_CALL(dgetrs)("N", &nvert, &one, lumats + simplex * nvert * nvert, &nvert, pivots + simplex * nvert, bary, &nvert,
                   &info FCONE);
  for (int d = 0; d < nvert; d++)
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

  int nvert = ndim + 1, one = 1, info;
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
      double dist = 0.0;
      for (int i = 0; i < ndim; i++)
        dist += (x[i] - knots[(R_xlen_t)k * ndim + i]) * (x[i] - knots[(R_xlen_t)k * ndim + i]);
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
    const double *lumat = lumats + nearest * nvert * nvert;
    const int *pivot = pivots + nearest * nvert;
    const int *tri = dtri + nearest * nvert;
    memcpy(bary, x, ndim * sizeof(double));
    bary[ndim] = 1.0;
    F77_CALL(dgetrs)("N", &nvert, &one, lumat, &nvert, pivot, bary, &nvert, &info FCONE);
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
  const double *lumats = REAL_RO(VECTOR_ELT(simplices, 0));
  const int *pivots = INTEGER_RO(VECTOR_ELT(simplices, 1));
  const double *bbox = REAL_RO(VECTOR_ELT(simplices, 2));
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
  blend_type btype = BLEND_LINEAR;
  if (!Rf_isNull(blend))
    btype = (blend_type)Rf_asInteger(blend);
  const double *bounds = REAL_RO(VECTOR_ELT(simplices, 3));
  const simplex_grid sg = {
      .lo = bounds,
      .hi = bounds + ndim,
      .inv = bounds + 2 * ndim,
      .m = Rf_asInteger(VECTOR_ELT(simplices, 4)),
      .offsets = INTEGER_RO(VECTOR_ELT(simplices, 5)),
      .items = INTEGER_RO(VECTOR_ELT(simplices, 6)),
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

// Index the simplices by a uniform grid over the knots. Fills in elements 3 to 6 of out: the bounds, the
// cells per dimension, and the offsets and items of the cell lists.
static void build_simplex_grid(SEXP out, const double *bbox, const int ndim, const int nsimplex) {
  // the bounds of the grid, and the number of cells per unit length in each dimension
  SEXP bounds = Rf_allocVector(REALSXP, 3 * ndim);
  SET_VECTOR_ELT(out, 3, bounds);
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
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(m));

  SEXP offsets = Rf_allocVector(INTSXP, ncells + 1);
  SET_VECTOR_ELT(out, 5, offsets);
  SEXP items = Rf_allocVector(INTSXP, nitems);
  SET_VECTOR_ELT(out, 6, items);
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
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 7));
  // Allocate everything before parallel for
  SET_VECTOR_ELT(out, 0, Rf_allocVector(REALSXP, (R_xlen_t)nsimplex * nvert * nvert));
  SET_VECTOR_ELT(out, 1, Rf_allocVector(INTSXP, (R_xlen_t)nsimplex * nvert));
  SET_VECTOR_ELT(out, 2, Rf_allocMatrix(REALSXP, 2 * ndim, nsimplex));
  double *lumats = REAL(VECTOR_ELT(out, 0));
  int *pivots = INTEGER(VECTOR_ELT(out, 1));
  double *bbox = REAL(VECTOR_ELT(out, 2));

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

// inplace to save memory, do repeated multiplication instead of pow(). It's faster.
SEXP c_rbf_kernel(SEXP x, SEXP k, SEXP threads) {
  double kd = Rf_asReal(k);
  double *xp = REAL(x);
  const R_xlen_t n = XLENGTH(x);
#ifdef _OPENMP
  int nthreads = Rf_asInteger(threads);
#endif
  double *y;
  SEXP out;
  if (MAYBE_REFERENCED(x)) {
    out = PROTECT(Rf_allocVector(REALSXP, n));
    Rf_setAttrib(out, R_DimSymbol, Rf_getAttrib(x, R_DimSymbol));
    y = REAL(out);
  } else {
    out = x;
    y = xp;
  }

  if (kd < 0) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static) if (nthreads > 1)
#endif
    for (R_xlen_t i = 0; i < n; i++)
      y[i] = exp(kd * xp[i]);
  } else {
    int ki = Rf_asInteger(k);
    if (ki % 2 == 1) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static) if (nthreads > 1)
#endif
      for (R_xlen_t i = 0; i < n; i++) {
        // it's the sqrt(x) to ki'th power
        if (xp[i] <= 0.0) {
          y[i] = 0.0;
          continue;
        }
        y[i] = R_pow_di(sqrt(xp[i]), ki);
      }
    } else {
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static) if (nthreads > 1)
#endif
      for (R_xlen_t i = 0; i < n; i++) {
        // it's sqrt(x) to ki'th power, multiplied by 0.5 log(x)
        if (xp[i] <= 0.0) {
          y[i] = 0.0;
          continue;
        }
        y[i] = 0.5 * log(xp[i]) * R_pow_di(sqrt(xp[i]), ki);
      }
    }
  }
  if (y != xp)
    UNPROTECT(1);
  return out;
}
