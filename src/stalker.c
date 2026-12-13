#include "chebpol.h"
#ifdef HAVE_GSL
#include <gsl/gsl_errno.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_roots.h>
#endif

static const double STALKER_EPS = 1e3 * 0x1p-26; // 1e3 * sqrt(DBL_EPSILON)
typedef struct {
  double dmin, dplus, vmin, vplus;
  bool zero_at_plus;
} oldstalker_degree_params;
typedef struct {
  double ratio, vmin, vplus;
} stalker_degree_params;
typedef struct {
  const double *inv_det, *pmin, *pplus;
  bool uniform;
} oldstalker_precomp;

enum {
  STALKER_B,
  STALKER_C,
  STALKER_DEGREE,
  STALKER_VAL,
  STALKER_GRID,
};
enum {
  HSTALKER_A,
  HSTALKER_B,
  HSTALKER_C,
  HSTALKER_VAL,
  HSTALKER_GRID,
};
enum {
  OLDSTALKER_VAL,
  OLDSTALKER_GRID,
  OLDSTALKER_INV_DET,
  OLDSTALKER_PMIN,
  OLDSTALKER_PPLUS,
  OLDSTALKER_UNIFORM,
};

static inline int sgn(const double x) { return (x > 0) - (x < 0); }

// |x|^degree, without a call to pow() for the common degrees
static inline double abs_pow(const double x, const double degree) {
  if (degree == 2)
    return x * x;
  if (degree == 1)
    return fabs(x);
  return pow(fabs(x), degree);
}

#ifdef HAVE_GSL
static double oldstalker_degree_root_fn(double degree, void *P) {
  oldstalker_degree_params *p = (oldstalker_degree_params *)P;
  const double dmin = p->dmin, dplus = p->dplus, vmin = p->vmin, vplus = p->vplus;
  bool zero_at_plus = p->zero_at_plus;
  if (zero_at_plus)
    return vmin * pow(dplus, degree) - vplus * pow(dmin, degree) -
           degree * pow(dplus, degree - 1) * (vmin * dplus + vplus * dmin);
  else
    return vmin * pow(dplus, degree) - vplus * pow(dmin, degree) +
           degree * pow(dmin, degree - 1) * (vmin * dplus + vplus * dmin);
}

static double oldstalker_degree(double dmin, double dplus, double vmin, double vplus) {
  double D2 = (vmin * dplus * dplus - vplus * dmin * dmin) / (vplus * dmin + dplus * vmin);
  double degree;
  if (D2 > 2 * dplus || D2 < -2 * dmin) {
    degree = 2.0;
  } else if (fabs(dplus - dmin) < STALKER_EPS * dplus) {
    // uniform grid
    degree = fabs((vplus - vmin) / (vplus + vmin));
  } else {
    // Find the largest degree which keeps it monotonic, i.e. derivative 0 in one
    // of the end points
    oldstalker_degree_params params = {dmin, dplus, vmin, vplus, true};
    if (sgn(oldstalker_degree_root_fn(1, &params)) * sgn(oldstalker_degree_root_fn(2, &params)) > 0)
      params.zero_at_plus = false;
    gsl_function F = {.function = &oldstalker_degree_root_fn, .params = &params};
    gsl_root_fsolver *s = gsl_root_fsolver_alloc(gsl_root_fsolver_brent);
    gsl_root_fsolver_set(s, &F, 1, 2);
    int status, iter = 0;
    double lo, hi;
    do {
      iter++;
      gsl_root_fsolver_iterate(s);
      lo = gsl_root_fsolver_x_lower(s);
      hi = gsl_root_fsolver_x_upper(s);
      status = gsl_root_test_interval(lo, hi, 0, 1e-8);
    } while (status == GSL_CONTINUE && iter < 50);
    // Err on the low side, this will ensure that we do not
    // overshoot due to numerical inaccuracy in the solution
    degree = lo;
    if (degree < 1)
      degree = 1;
    // If the solver did not converge we keep the current bracket: we may be inside an
    // OpenMP region, so we cannot signal an R error from here.
    gsl_root_fsolver_free(s);
  }
  return degree;
}

static double stalker_degree_root_fn(double degree, void *P) {
  stalker_degree_params *p = (stalker_degree_params *)P;
  const double ratio = p->ratio, vmin = p->vmin, vplus = p->vplus;
  return vplus * pow(-ratio, degree) - vmin - (vplus * ratio - vmin) * degree;
}
#endif

// The largest degree up to 2 that keeps the stalker monotonic through a monotonic triple. Only a non-uniform
// triple needs GSL to solve for it, without GSL it gets degree 2.
static double stalker_degree(double hmin, double hplus, double vmin, double vplus) {
  double bn = (vplus * hmin * hmin - vmin * hplus * hplus);
  double ncn = vplus * hmin - vmin * hplus;
  double degree;
  if (bn / ncn <= 2 * hmin || bn / ncn >= 2 * hplus) {
    degree = 2.0;
  } else if (fabs(hplus + hmin) < STALKER_EPS * hplus) {
    // uniform grid
    degree = fabs((vplus - vmin) / (vplus + vmin));
    if (degree < 1)
      degree = 1;
    else if (ISNAN(degree) || degree > 2)
      degree = 2;
  } else {
#ifdef HAVE_GSL
    // Find the largest degree which keeps it monotonic, i.e. derivative 0 in one
    // of the end points
    stalker_degree_params params;
    // the derivative is 0 in the end point with the flatter secant
    const bool eq1 = fabs(vmin * hplus) > fabs(vplus * hmin);
    if (eq1) {
      params.ratio = hmin / hplus;
      params.vmin = vmin;
      params.vplus = vplus;
    } else {
      params.ratio = hplus / hmin;
      params.vmin = vplus;
      params.vplus = vmin;
    }
    gsl_function F = {.function = &stalker_degree_root_fn, .params = &params};
    gsl_root_fsolver *s = gsl_root_fsolver_alloc(gsl_root_fsolver_brent);
    gsl_root_fsolver_set(s, &F, 1, 2);
    int status, iter = 0;
    do {
      iter++;
      gsl_root_fsolver_iterate(s);
      degree = gsl_root_fsolver_root(s);
      double lo = gsl_root_fsolver_x_lower(s);
      double hi = gsl_root_fsolver_x_upper(s);
      status = gsl_root_test_interval(lo, hi, 0, 1e-8);
    } while (status == GSL_CONTINUE && iter < 50);
    // If the solver did not converge we keep its current estimate.
    gsl_root_fsolver_free(s);
#else
    degree = 2.0;
#endif
  }
  return degree;
}

// The hyperbolic basis function of the "oldstalker" method around a grid point, used when the degree is 0
static double oldstalker_hyperbolic(double x, double vmin, double vplus, double dmin, double dplus) {
  if (fabs(x - dplus) < 1e3 * DBL_EPSILON * dplus)
    return vplus;
  if (fabs(x + dmin) < 1e3 * DBL_EPSILON * dmin)
    return vmin;
  // hyperbolic function
  // a+bx-a/(cx+1)
  // The special cases are detected relative to the size of the terms that cancel, so that they do not depend on
  // the scale of the values or of the grid
  if (fabs(vplus * dmin + vmin * dplus) <= 1e3 * DBL_EPSILON * (fabs(vplus) * dmin + fabs(vmin) * dplus))
    return x * (vplus - vmin) / (dplus + dmin); // linear
  if (sgn(vplus) * sgn(vmin) < 0) {
    // monotonic, set b=0
    const double c = (vmin * dplus + vplus * dmin) / (dmin * dplus * (vmin - vplus));
    const double a = vplus + vplus / (c * dplus);
    return a - a / (1 + c * x);
  } else {
    // non-monotonic
    const double D = dplus * dplus * vmin - dmin * dmin * vplus;

    if (fabs(D) <= 1e3 * DBL_EPSILON * (dplus * dplus * fabs(vmin) + dmin * dmin * fabs(vplus))) {
      // if c==0, it's a parabola y = a*x^2
      // we have (0,0), (-dmin,vmin), and (dplus,vplus)
      // vmin = a*dmin^2
      // vplus = a*dplus^2
      const double a = vmin / (dmin * dmin);
      return a * x * x;
    }
    const double c = D / (dmin * dplus * (dmin * vplus + dplus * vmin));
    const double b = vplus * (1 + c * dplus) / (c * dplus * dplus);
    const double a = -b / c;
    return a + b * x - a / (1 + c * x);
  }
}

// The "oldstalker" basis function with the degree chosen from the data, where the grid point is equally far from
// both neighbors. vmin and vplus are relative to v0.
static double oldstalker_basis_uniform(double x, double vmin, double v0, double vplus, double dplus) {
  // normalized coordinates, where the degree has a closed form
  x /= dplus;
  const double b = 0.5 * (vplus - vmin);
  const double c = 0.5 * (vplus + vmin);
  if (c == 0.0)
    return v0 + b * x;

  const double ac = fabs(c), ab = fabs(b);
  double degree;
  if (sgn(vplus) * sgn(vmin) <= 0) {
    // monotonic
    degree = (ab < 2.0 * ac) ? ab / ac : 2.0;
  } else {
    // non-monotonic
    // pretend sign change of vplus for computation of degree, that is, interchange |b| and |c|
    degree = (ac < 2.0 * ab) ? ac / ab : 2.0;
  }

  return v0 + b * x + c * abs_pow(x, degree);
}

#ifdef HAVE_GSL
// The same on a non-uniform grid, where the degree is the root of an equation
static double oldstalker_basis_solved(double x, double vmin, double v0, double vplus, double dmin, double dplus) {
  // Linear or constant, as in the uniform case. The degree is irrelevant, and has no solution if constant.
  if (dplus * vmin + dmin * vplus == 0.0)
    return v0 + x * vplus / dplus;

  // A non-monotonic triple gets the degree of the monotonic triple with the sign of vmin changed. Degree 2 would
  // interpolate it, but overshoots when the triple is only just non-monotonic.
  const double degree = oldstalker_degree(dmin, dplus, sgn(vmin) * sgn(vplus) < 0 ? vmin : -vmin, vplus);
  const double c = (dplus * vmin + dmin * vplus) / (pow(dmin, degree) * dplus + pow(dplus, degree) * dmin);
  const double b = (vplus - c * pow(dplus, degree)) / dplus;
  return v0 + b * x + c * abs_pow(x, degree);
}
#endif

// The basis function of the "oldstalker" method around a grid point in one dimension. A degree of 0 gives the
// hyperbolic basis function, and NaN chooses the degree from the data.
static double oldstalker_basis(double x, double vmin, double v0, double vplus, double dmin, double dplus, double degree,
                               double inv_det, double pmin, double pplus, bool uniform) {
  // linear at the ends of the grid
  if (ISNAN(vmin))
    return v0 + x / dplus * (vplus - v0);
  if (ISNAN(vplus))
    return v0 + x / dmin * (v0 - vmin);
  vmin -= v0;
  vplus -= v0;
  if (degree == 0)
    return v0 + oldstalker_hyperbolic(x, vmin, vplus, dmin, dplus);
  if (!ISNAN(degree)) {
    // use precomputed degree
    const double b = (vplus * pmin - vmin * pplus) * inv_det;
    const double c = (vplus * dmin + vmin * dplus) * inv_det;
    return v0 + b * x + c * abs_pow(x, degree);
  }
#ifdef HAVE_GSL
  if (!uniform)
    return oldstalker_basis_solved(x, vmin, v0, vplus, dmin, dplus);
#endif
  // without GSL, c_eval_oldstalker() has rejected a non-uniform grid
  return oldstalker_basis_uniform(x, vmin, v0, vplus, dplus);
}

static void make_stalker(const int ndim, const int *dims, const double **grid, const double *val, double *b, double *c,
                         double *degree, int depth, int *point) {
  // Loop over every grid point
  // In each grid point, find the function living there, i.e. b, c and degree for each dimension.
  // Recurse over the dimensions to visit every grid point
  if (depth < ndim) {
    for (int i = 0; i < dims[depth]; i++) {
      point[depth] = i;
      make_stalker(ndim, dims, grid, val, b, c, degree, depth + 1, point);
    }
    return;
  }

  // What is the index of the point?  (We could do this in the recursion as well).
  R_xlen_t pos = 0, stride = 1;

  for (int i = 0; i < ndim; i++) {
    pos += point[i] * stride;
    stride *= dims[i];
  }

  // Inner loop, we have a grid point in 'point'
  // loop over the dimensions, collecting b, c and degree
  double *bb = &b[ndim * pos], *cc = &c[ndim * pos], *degs = &degree[ndim * pos];
  stride = 1;

  for (int i = 0; i < ndim; i++) {
    const double *axis = grid[i];
    int idx = point[i];

    // Check border, we do it linearly there
    if (idx == 0) {
      // Nothing below us, we are linear upwards
      bb[i] = (val[pos + stride] - val[pos]) / (axis[idx + 1] - axis[idx]);
      cc[i] = degs[i] = 0.0;

    } else if (idx == dims[i] - 1) {
      // Nothing above us, linear downwards
      bb[i] = (val[pos - stride] - val[pos]) / (axis[idx - 1] - axis[idx]);
      cc[i] = degs[i] = 0.0;
    } else {
      // interior grid point
      double v0 = val[pos];
      double vplus = val[pos + stride] - v0;
      double vmin = val[pos - stride] - v0;
      // the signed steps to the neighboring grid points, hmin < 0 < hplus
      double hplus = axis[idx + 1] - axis[idx];
      double hmin = axis[idx - 1] - axis[idx];
      bool uniform = fabs(hplus + hmin) < STALKER_EPS * hplus;
      double deg;

      // If non-monotonic, simulate monotonic by changing sign on vmin when computing the degree
      if (sgn(vplus) * sgn(vmin) <= 0) {
        // monotonic
        if (vplus == 0 && vmin == 0) {
          // constant zero
          deg = 2.0;
        } else {
          // general. A linear or nearly linear triple gets degree 2 from either formula.
          if (uniform) {
            deg = fabs((vplus - vmin) / (vplus + vmin));
            if (deg < 1)
              deg = 1;
            if (ISNAN(deg) || deg > 2.0)
              deg = 2.0;
          } else {
            deg = stalker_degree(hmin, hplus, vmin, vplus);
          }
        }
      } else {
        // non-monotonic
        // At the outset, the degree is 2
        // But if we change sign on vmin, and the resulting monotonic triple
        // can't be handled by degree 2, we use the degree from there
        deg = stalker_degree(hmin, hplus, -vmin, vplus);
      }
      degs[i] = deg;
      const double ratio_power = abs_pow(hplus / hmin, deg);
      bb[i] = (vplus - vmin * ratio_power) / (hplus - hmin * ratio_power);
      cc[i] = (hplus * vmin - hmin * vplus) / (hplus * abs_pow(hmin, deg) - hmin * abs_pow(hplus, deg));
    }
    stride *= dims[i];
  }
}
static double eval_stalker(const double *x, const int ndim, const int *dims, const double **grid, const double *val,
                           blend_type blend, const double *b, const double *c, const double *degree) {
  // loop over the corners of the hypercube surrounding x.
  // For each corner, evaluate the function there.
  // Make weighted sum.

  R_xlen_t stride = 1;
  // the blended weights of the lower and upper end of the interval in each dimension
  double wlo[ndim], whi[ndim];
  int lo_idx[ndim];
  R_xlen_t lo_corner = 0;
  // lo_idx holds the index of the lower end of the interval in each dimension, lo_corner the position of the
  // grid point with those indices
  for (int i = 0; i < ndim; i++) {
    const double *axis = grid[i];
    int lo = find_interval(axis, dims[i], x[i]);
    lo_idx[i] = lo;
    double weight = 1 - (x[i] - axis[lo]) / (axis[lo + 1] - axis[lo]);
    // This ensures extrapolation is linear
    if (weight < 0)
      weight = 0;
    if (weight > 1)
      weight = 1;
    wlo[i] = blend_fun(weight, blend);
    whi[i] = blend_fun(1 - weight, blend);
    lo_corner += stride * lo;
    stride *= dims[i];
  }

  double sum = 0.0;
  double zx[ndim];
  double wsum = 0.0;
  for (int i = 0; i < (1 << ndim); i++) {
    // i is a corner represented as ndim bits
    // bit j is 1 if above in dimension j, 0 if below
    // Find the position and weight of the corner
    R_xlen_t stride = 1;
    R_xlen_t corner = lo_corner;
    double cw = 1.0;
    for (int j = 0; j < ndim; j++) {
      const double *axis = grid[j];
      if (i & (1 << j)) {
        cw *= whi[j];
        corner += stride;
        // zero based in this corner
        zx[j] = x[j] - axis[lo_idx[j] + 1];
      } else {
        zx[j] = x[j] - axis[lo_idx[j]];
        cw *= wlo[j];
      }
      stride *= dims[j];
    }
    if (cw == 0.0)
      continue;
    // Find b, c, and degree for the corner. These have stride 'ndim'
    const double *bb = &b[ndim * corner], *cc = &c[ndim * corner], *degs = &degree[ndim * corner];
    // These are for a zero-based function, i.e. based on the corner being 0,
    // and f(0)=0
    // Compute the stalker in x
    // The zero-based x is in zx
    double fval = val[corner];
    for (int j = 0; j < ndim; j++) {
      if (cc[j] == 0) {
        fval += bb[j] * zx[j];
      } else {
        fval += bb[j] * zx[j] + cc[j] * abs_pow(zx[j], degs[j]);
      }
    }
    wsum += cw;
    sum += cw * fval;
  }
  return sum / wsum;
}

// Find the parameters of the hyperbolic stalker in each grid point. In each dimension, with the grid point at 0 and
// f(0) = 0, the function there is u * (a + b * u) / (1 + c * u), where u is the distance from the grid point in units
// of the step to the next grid point, or to the previous one at the upper end of the grid. It turns into a line or a
// parabola as c goes to 0, so nearly linear and nearly parabolic values need no special case. a and b are on the
// scale of the values and c has no unit, so no coefficient overflows on a very fine or very coarse grid.
static void make_hstalker(const int ndim, const int *dims, const double **grid, const double *val, double *a, double *b,
                          double *c, int depth, int *point) {
  // Recurse over the dimensions to visit every grid point
  if (depth < ndim) {
    for (int i = 0; i < dims[depth]; i++) {
      point[depth] = i;
      make_hstalker(ndim, dims, grid, val, a, b, c, depth + 1, point);
    }
    return;
  }

  // What is the index of the point?  (We could do this in the recursion as well).
  R_xlen_t pos = 0, stride = 1;

  for (int i = 0; i < ndim; i++) {
    pos += point[i] * stride;
    stride *= dims[i];
  }

  // Inner loop, we have a grid point in 'point'
  // loop over the dimensions, collecting a, b and c

  double *aa = &a[ndim * pos], *bb = &b[ndim * pos], *cc = &c[ndim * pos];
  stride = 1;
  for (int i = 0; i < ndim; i++) {
    const double *axis = grid[i];
    int idx = point[i];
    aa[i] = bb[i] = cc[i] = 0.0;

    // Check border, we do it linearly there
    if (idx == 0) {
      // Nothing below us, we are linear upwards
      aa[i] = val[pos + stride] - val[pos];
    } else if (idx == dims[i] - 1) {
      // Nothing above us, linear downwards
      aa[i] = val[pos] - val[pos - stride];
    } else {
      // interior grid point
      double v0 = val[pos];
      double vplus = val[pos + stride] - v0;
      double vmin = val[pos - stride] - v0;
      // the signed steps to the neighboring grid points, hmin < 0 < hplus
      double hplus = axis[idx + 1] - axis[idx];
      double hmin = axis[idx - 1] - axis[idx];
      // Work with f / vscale, so that the intermediate products do not depend on the scale of the values. The
      // function is constant zero when vscale is 0.
      const double vscale = fmax(fabs(vplus), fabs(vmin));
      if (vscale > 0) {
        const double p = vplus / vscale;
        const double m = vmin / vscale;
        const double ratio = hmin / hplus;
        // ratio < 0, so no terms cancel in p - m for a monotonic triple, nor in D for a non-monotonic one
        const double D = ratio * p - m;
        if (fabs(p) <= 4 * DBL_EPSILON || fabs(m) <= 4 * DBL_EPSILON) {
          // Flat towards one neighbor. The hyperbola degenerates to zero with its pole on the
          // other neighbor, where evaluating it would give 0 / 0.
        } else if (p * m <= 0) {
          // Monotonic, a hyperbola through the grid point. It is a line when D is 0.
          aa[i] = -p * m * (ratio - 1) / (ratio * (p - m)) * vscale;
          cc[i] = -D / (ratio * (p - m));
        } else {
          // Non-monotonic, a hyperbola with its extremum in the grid point. It is a parabola when D2 is 0.
          const double D2 = ratio * ratio * p - m;
          bb[i] = -p * m * (ratio - 1) / (ratio * D) * vscale;
          cc[i] = -D2 / (ratio * D);
        }
      }
    }
    stride *= dims[i];
  }
}

static double eval_hstalker(const double *x, const int ndim, const int *dims, const double **grid, const double *val,
                            blend_type blend, const double *a, const double *b, const double *c) {
  // loop over the corners of the hypercube surrounding x.
  // For each corner, evaluate the function there.
  // Make weighted sum.

  R_xlen_t stride = 1;
  // the blended weights of the lower and upper end of the interval in each dimension
  double wlo[ndim], whi[ndim];
  // the distance of x from the lower and upper end of the interval, in the units of the function at that grid point
  double ulo[ndim], uhi[ndim];
  R_xlen_t lo_corner = 0;
  // lo_corner is the position of the grid point at the lower end of the interval in every dimension
  for (int i = 0; i < ndim; i++) {
    const double *axis = grid[i];
    int lo = find_interval(axis, dims[i], x[i]);
    const double step = axis[lo + 1] - axis[lo];
    ulo[i] = (x[i] - axis[lo]) / step;
    uhi[i] = (x[i] - axis[lo + 1]) / (lo + 2 < dims[i] ? axis[lo + 2] - axis[lo + 1] : step);
    double weight = 1 - ulo[i];
    // This ensures extrapolation is linear
    if (weight < 0)
      weight = 0;
    if (weight > 1)
      weight = 1;
    wlo[i] = blend_fun(weight, blend);
    whi[i] = blend_fun(1 - weight, blend);
    lo_corner += stride * lo;
    stride *= dims[i];
  }

  double sum = 0.0;
  double u[ndim];
  double wsum = 0.0;
  for (int i = 0; i < (1 << ndim); i++) {
    // i is a corner represented as ndim bits
    // bit j is 1 if above in dimension j, 0 if below
    // Find the position and weight of the corner
    R_xlen_t stride = 1;
    R_xlen_t corner = lo_corner;
    double cw = 1.0;
    for (int j = 0; j < ndim; j++) {
      if (i & (1 << j)) {
        cw *= whi[j];
        corner += stride;
        // zero based in this corner
        u[j] = uhi[j];
      } else {
        u[j] = ulo[j];
        cw *= wlo[j];
      }
      stride *= dims[j];
    }
    if (cw == 0.0)
      continue;
    // Find a, b, and c for the corner. These have stride 'ndim'
    const double *aa = &a[ndim * corner], *bb = &b[ndim * corner], *cc = &c[ndim * corner];
    // These are for a zero-based function, i.e. based on the corner being 0,
    // and f(0)=0
    // Compute the hyperbolic stalker in x
    // The zero-based x is in u
    double fval = val[corner];
    for (int j = 0; j < ndim; j++)
      fval += u[j] * (aa[j] + bb[j] * u[j]) / (1.0 + cc[j] * u[j]);
    wsum += cw;
    sum += cw * fval;
  }
  return sum / wsum;
}

static double eval_oldstalker(const double *x, const int ndim, const int *dims, const double **grid, const double *val,
                              blend_type blend, const double *degree, oldstalker_precomp *pcomp) {

  if (ndim == 0)
    return val[0];
  const int last = ndim - 1;
  const double *axis = grid[last];
  const int n = dims[last];
  const double xx = x[last];
  const double *inv_det = pcomp[last].inv_det, *pmin = pcomp[last].pmin, *pplus = pcomp[last].pplus;
  bool uniform = pcomp[last].uniform;
  R_xlen_t stride = 1;
  for (int i = 0; i < last; i++)
    stride *= dims[i];
  // Find the interval of the last coordinate
  const int lo = find_interval(axis, n, xx);

  // Now, find the function values on the two grid points on each side.
  // i.e. lo, lo-1, and lo+1 and lo+2
  // use these to create the stalker splines across this dimension

  // values of the lower dimensional spline
  double v1 = NA_REAL, v2, v3, v4 = NA_REAL;
  if (last > 0) {
    if (lo > 0)
      v1 = eval_oldstalker(x, last, dims, grid, val + (lo - 1) * stride, blend, degree, pcomp);
    v2 = eval_oldstalker(x, last, dims, grid, val + lo * stride, blend, degree, pcomp);
    v3 = eval_oldstalker(x, last, dims, grid, val + (lo + 1) * stride, blend, degree, pcomp);
    if (lo < n - 2)
      v4 = eval_oldstalker(x, last, dims, grid, val + (lo + 2) * stride, blend, degree, pcomp);
  } else {
    // save a recursion step
    if (lo > 0)
      v1 = val[(lo - 1) * stride];
    v2 = val[lo * stride];
    v3 = val[(lo + 1) * stride];
    if (lo < n - 2)
      v4 = val[(lo + 2) * stride];
  }
  double dmin = NA_REAL;
  if (lo > 0)
    dmin = axis[lo] - axis[lo - 1];
  double dplus = axis[lo + 1] - axis[lo];
  const double vlo =
      oldstalker_basis(xx - axis[lo], v1, v2, v3, dmin, dplus, degree[last], inv_det[lo], pmin[lo], pplus[lo], uniform);
  dmin = dplus;
  if (lo < n - 2)
    dplus = axis[lo + 2] - axis[lo + 1];
  else
    dplus = NA_REAL;
  const double vhi = oldstalker_basis(xx - axis[lo + 1], v2, v3, v4, dmin, dplus, degree[last], inv_det[lo + 1],
                                      pmin[lo + 1], pplus[lo + 1], uniform);

  // combine the basis functions
  // map into normalized coordinates
  const double nx = (xx - axis[lo]) / (axis[lo + 1] - axis[lo]);
  double w = 1 - nx;

  if (w == 0)
    return vhi;
  if (w == 1)
    return vlo;
  w = blend_fun(w, blend);
  return w * vlo + (1 - w) * vhi;
}

SEXP c_make_stalker(SEXP val, SEXP grid) {
  const int ndim = LENGTH(grid);
  int dims[ndim];
  R_xlen_t ngrid = 1;
  for (int i = 0; i < ndim; i++) {
    dims[i] = LENGTH(VECTOR_ELT(grid, i));
    if (dims[i] < 2)
      Rf_error("`grid` dimension %d must have at least two points, not %d.", i + 1, dims[i]);
    ngrid *= dims[i];
  }
  if (ngrid != XLENGTH(val)) {
    Rf_error("`val` must have one value per grid point (%lld), not %lld.", (long long)ngrid, (long long)XLENGTH(val));
  }
  if (ngrid > INT_MAX) {
    Rf_error("`grid` must have at most %d points, not %lld.", INT_MAX, (long long)ngrid);
  }
  const double *valp = REAL_RO(val);
  const double *gridp[ndim];
  for (int i = 0; i < ndim; i++)
    gridp[i] = REAL_RO(VECTOR_ELT(grid, i));
  int point[ndim];
  SEXP b = PROTECT(Rf_allocMatrix(REALSXP, ndim, (int)ngrid));
  SEXP c = PROTECT(Rf_allocMatrix(REALSXP, ndim, (int)ngrid));
  SEXP degree = PROTECT(Rf_allocMatrix(REALSXP, ndim, (int)ngrid));
  const char *names[] = {"b", "c", "degree", "val", "grid", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(out, STALKER_B, b);
  SET_VECTOR_ELT(out, STALKER_C, c);
  SET_VECTOR_ELT(out, STALKER_DEGREE, degree);
  SET_VECTOR_ELT(out, STALKER_VAL, val);
  SET_VECTOR_ELT(out, STALKER_GRID, grid);
#ifdef HAVE_GSL
  gsl_error_handler_t *gslh = gsl_set_error_handler_off();
#else
  // Check if grid is uniform, by the test make_stalker applies at each grid point, and warn once if not
  bool uniform = true;
  for (int i = 0; i < ndim && uniform; i++) {
    const double *axis = gridp[i];
    for (int j = 2; j < dims[i] && uniform; j++) {
      const double hplus = axis[j] - axis[j - 1], hmin = axis[j - 2] - axis[j - 1];
      uniform = fabs(hplus + hmin) < STALKER_EPS * hplus;
    }
  }
  if (!uniform)
    Rf_warning("A non-uniform `grid` needs chebpol built with GSL, using degree 2 instead.");
#endif

  make_stalker(ndim, dims, gridp, valp, REAL(b), REAL(c), REAL(degree), 0, point);

#ifdef HAVE_GSL
  gsl_set_error_handler(gslh);
#endif

  UNPROTECT(4);
  return out;
}

SEXP c_make_hstalker(SEXP val, SEXP grid) {
  const int ndim = LENGTH(grid);
  int dims[ndim];
  R_xlen_t ngrid = 1;
  for (int i = 0; i < ndim; i++) {
    dims[i] = LENGTH(VECTOR_ELT(grid, i));
    if (dims[i] < 2)
      Rf_error("`grid` dimension %d must have at least two points, not %d.", i + 1, dims[i]);
    ngrid *= dims[i];
  }
  if (ngrid != XLENGTH(val)) {
    Rf_error("`val` must have one value per grid point (%lld), not %lld.", (long long)ngrid, (long long)XLENGTH(val));
  }
  if (ngrid > INT_MAX) {
    Rf_error("`grid` must have at most %d points, not %lld.", INT_MAX, (long long)ngrid);
  }
  const double *valp = REAL_RO(val);
  const double *gridp[ndim];
  for (int i = 0; i < ndim; i++)
    gridp[i] = REAL_RO(VECTOR_ELT(grid, i));
  int point[ndim];
  SEXP a = PROTECT(Rf_allocMatrix(REALSXP, ndim, (int)ngrid));
  SEXP b = PROTECT(Rf_allocMatrix(REALSXP, ndim, (int)ngrid));
  SEXP c = PROTECT(Rf_allocMatrix(REALSXP, ndim, (int)ngrid));
  const char *names[] = {"a", "b", "c", "val", "grid", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(out, HSTALKER_A, a);
  SET_VECTOR_ELT(out, HSTALKER_B, b);
  SET_VECTOR_ELT(out, HSTALKER_C, c);
  SET_VECTOR_ELT(out, HSTALKER_VAL, val);
  SET_VECTOR_ELT(out, HSTALKER_GRID, grid);

  make_hstalker(ndim, dims, gridp, valp, REAL(a), REAL(b), REAL(c), 0, point);
  UNPROTECT(4);
  return out;
}

SEXP c_eval_stalker(SEXP x, SEXP stalker, SEXP blend, SEXP threads) {
  const double *xp = REAL_RO(x);
  const int npoints = Rf_ncols(x);
  blend_type btype = (blend_type)Rf_asInteger(blend);
#ifdef _OPENMP
  int nthreads = Rf_asInteger(threads);
#endif
  const double *bp = REAL_RO(VECTOR_ELT(stalker, STALKER_B));
  const double *cp = REAL_RO(VECTOR_ELT(stalker, STALKER_C));
  const double *degreep = REAL_RO(VECTOR_ELT(stalker, STALKER_DEGREE));
  const double *valp = REAL_RO(VECTOR_ELT(stalker, STALKER_VAL));
  SEXP grid = VECTOR_ELT(stalker, STALKER_GRID);
  const int ndim = LENGTH(grid);
  if (Rf_nrows(x) != ndim)
    Rf_error("`x` must have %d rows, one per dimension, not %d.", ndim, Rf_nrows(x));
  const double *gridp[ndim];
  for (int i = 0; i < ndim; i++)
    gridp[i] = REAL_RO(VECTOR_ELT(grid, i));
  int dims[ndim];
  for (int i = 0; i < ndim; i++)
    dims[i] = LENGTH(VECTOR_ELT(grid, i));

  SEXP out = PROTECT(Rf_allocVector(REALSXP, npoints));
  double *outp = REAL(out);

#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(guided) if (npoints > 1 && nthreads > 1)
#endif
  for (R_xlen_t i = 0; i < npoints; i++) {
    outp[i] = eval_stalker(xp + i * ndim, ndim, dims, gridp, valp, btype, bp, cp, degreep);
  }

  UNPROTECT(1);
  return out;
}

SEXP c_eval_hstalker(SEXP x, SEXP stalker, SEXP blend, SEXP threads) {
  const double *xp = REAL_RO(x);
  const int npoints = Rf_ncols(x);
  blend_type btype = (blend_type)Rf_asInteger(blend);
#ifdef _OPENMP
  int nthreads = Rf_asInteger(threads);
#endif
  const double *ap = REAL_RO(VECTOR_ELT(stalker, HSTALKER_A));
  const double *bp = REAL_RO(VECTOR_ELT(stalker, HSTALKER_B));
  const double *cp = REAL_RO(VECTOR_ELT(stalker, HSTALKER_C));
  const double *valp = REAL_RO(VECTOR_ELT(stalker, HSTALKER_VAL));
  SEXP grid = VECTOR_ELT(stalker, HSTALKER_GRID);
  const int ndim = LENGTH(grid);
  if (Rf_nrows(x) != ndim)
    Rf_error("`x` must have %d rows, one per dimension, not %d.", ndim, Rf_nrows(x));
  const double *gridp[ndim];
  for (int i = 0; i < ndim; i++)
    gridp[i] = REAL_RO(VECTOR_ELT(grid, i));
  int dims[ndim];
  for (int i = 0; i < ndim; i++)
    dims[i] = LENGTH(VECTOR_ELT(grid, i));

  SEXP out = PROTECT(Rf_allocVector(REALSXP, npoints));
  double *outp = REAL(out);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(guided) if (npoints > 1 && nthreads > 1)
#endif
  for (R_xlen_t i = 0; i < npoints; i++) {
    outp[i] = eval_hstalker(xp + i * ndim, ndim, dims, gridp, valp, btype, ap, bp, cp);
  }

  UNPROTECT(1);
  return out;
}

SEXP c_eval_oldstalker(SEXP x, SEXP stalker, SEXP degree, SEXP blend, SEXP threads) {
  const double *xp = REAL_RO(x);
  const int nrows = Rf_nrows(x);
  const int npoints = Rf_ncols(x);
#ifdef _OPENMP
  int nthreads = Rf_asInteger(threads);
#endif
  SEXP val = VECTOR_ELT(stalker, OLDSTALKER_VAL);
  const double *valp = REAL_RO(val);
  SEXP grid = VECTOR_ELT(stalker, OLDSTALKER_GRID);
  SEXP inv_det = VECTOR_ELT(stalker, OLDSTALKER_INV_DET);
  SEXP pmin = VECTOR_ELT(stalker, OLDSTALKER_PMIN);
  SEXP pplus = VECTOR_ELT(stalker, OLDSTALKER_PPLUS);
  SEXP uniform = VECTOR_ELT(stalker, OLDSTALKER_UNIFORM);
  blend_type btype = (blend_type)Rf_asInteger(blend);
  const int ndim = LENGTH(grid);
  if (nrows != ndim)
    Rf_error("`x` must have %d rows, one per dimension, not %d.", ndim, nrows);

  int dims[ndim];
  R_xlen_t ngrid = 1;
  for (int i = 0; i < ndim; i++) {
    dims[i] = LENGTH(VECTOR_ELT(grid, i));
    if (dims[i] < 2)
      Rf_error("`grid` dimension %d must have at least two points, not %d.", i + 1, dims[i]);
    ngrid *= dims[i];
  }
  if (ngrid != XLENGTH(val)) {
    Rf_error("`val` must have one value per grid point (%lld), not %lld.", (long long)ngrid, (long long)XLENGTH(val));
  }
  if (LENGTH(degree) != ndim) {
    Rf_error("`degree` must have length %d, one per dimension, not %d.", ndim, LENGTH(degree));
  }
  degree = PROTECT(Rf_coerceVector(degree, REALSXP));
  const double *degreep = REAL_RO(degree);
  const double *gridp[ndim];
  for (int i = 0; i < ndim; i++)
    gridp[i] = REAL_RO(VECTOR_ELT(grid, i));
  oldstalker_precomp pcomp[ndim];
  for (int i = 0; i < ndim; i++) {
    pcomp[i].inv_det = REAL_RO(VECTOR_ELT(inv_det, i));
    pcomp[i].pmin = REAL_RO(VECTOR_ELT(pmin, i));
    pcomp[i].pplus = REAL_RO(VECTOR_ELT(pplus, i));
    pcomp[i].uniform = LOGICAL_RO(uniform)[i];
#ifndef HAVE_GSL
    if (!pcomp[i].uniform && ISNAN(degreep[i]))
      Rf_error("`degree = NA` on a non-uniform grid requires chebpol built with GSL.");
#endif
  }
#ifdef HAVE_GSL
  gsl_error_handler_t *gslh = gsl_set_error_handler_off();
#endif
  SEXP out = PROTECT(Rf_allocVector(REALSXP, npoints));
  double *outp = REAL(out);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(guided) if (npoints > 1 && nthreads > 1)
#endif
  for (R_xlen_t i = 0; i < npoints; i++) {
    outp[i] = eval_oldstalker(xp + i * ndim, ndim, dims, gridp, valp, btype, degreep, pcomp);
  }
#ifdef HAVE_GSL
  gsl_set_error_handler(gslh);
#endif
  UNPROTECT(2);
  return out;
}

SEXP c_has_gsl(void) {
#ifdef HAVE_GSL
  return Rf_ScalarLogical(TRUE);
#else
  return Rf_ScalarLogical(FALSE);
#endif
}
