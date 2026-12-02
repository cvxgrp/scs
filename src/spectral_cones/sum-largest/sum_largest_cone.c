#include "cones.h"
/* #include "scs.h" */
#include "linalg.h"
#include "scs_blas.h"
#include "scs_types.h"
#include "util_spectral_cones.h"
#include <float.h>
#include <stdlib.h> /* qsort */

/* Relative stopping tolerance of the sum-of-largest projection. The main loop
 * runs while S, the sum of the k largest entries, exceeds t by more than
 * TOL_LARGEST_CONE times the size of the terms involved: the larger of
 * |t| + |x_1| + ... + |x_k| of the input and |S| + |t|. Machine epsilon times
 * that size is about the rounding error in S - t, so the loop stops once what
 * is left of the violation is rounding, at any scale of the data. The
 * previous absolute 1e-9 was below that rounding error for entries near 1e8,
 * so the loop could not meet it and read past the end of x; and it left
 * violations up to 1e-9 in place, so data of size 1e-9 or smaller came back
 * outside the cone. Tradeoff: a larger factor stops sooner and leaves points
 * outside the cone by up to that factor times the size; a smaller one cannot
 * be met through rounding, and the loop then ends only at its s == s3 exit,
 * after about n + k steps at most. On random and adversarial inputs (ties,
 * integer data, scales 1e-8 to 1e8) the result matched an exact reference to
 * about 3e-16 relative. */
#ifdef SFLOAT
#define TOL_LARGEST_CONE FLT_EPSILON
#else
#define TOL_LARGEST_CONE DBL_EPSILON
#endif

/*
 * Spectral matrix cone projections, from "Projection onto Spectral Matrix
 * Cones" by Daniel Cederberg and Stephen Boyd, 2024.
 *
 * If you have any questions on the code, please reach out to the code author
 * Daniel Cederberg.
 *
 * This file implements code for projecting onto the sum-of-largest cone.
 * It assumes that the input is sorted. If you need code that does not make
 * this assumption, please reach out.
 *
 * Last modified: 25 August 2024.
 */

#ifdef SPECTRAL_DEBUG
static int cmp_desc(const void *a, const void *b);
static scs_int assert_sorted(scs_float *x, scs_int n);
static void compute_cone_residuals(scs_float t, const scs_float *x,
                                   scs_float t0, const scs_float *x0,
                                   scs_float residuals[3], scs_int n,
                                   scs_int k);

static scs_int assert_sorted(scs_float *x, scs_int n) {
  scs_int i;
  for (i = 0; i < n - 1; ++i) {
    if (x[i] < x[i + 1]) {
      return -1;
    }
  }
  return 0;
}
#endif

scs_int SCS(proj_sum_largest_cone_sorted)(scs_float *t, scs_float *x, scs_int n,
                                          scs_int k) {
  scs_int nu, nt;
  scs_float eta;
  scs_float t0;
  scs_float S;
  scs_float a_u, a_t;
  scs_float ratio, s1, s3, s;
  scs_float val;
  scs_float active_scale;
  scs_int i;

#ifdef SPECTRAL_DEBUG
  scs_float t00 = *t;
  scs_float *x0 = scs_malloc(n * sizeof(*x0));
  scs_int status;
  memcpy(x0, x, n * sizeof(*x0));
  status = assert_sorted(x, n);
  if (status < 0) {
    scs_printf("NOT SORTED! \n");
    scs_free(x0);
    return status;
  }
#endif

  /* -------------------------------
   *    Initialize state variables
   * ------------------------------- */
  if (k <= 0 || k >= n) {
#ifdef SPECTRAL_DEBUG
    scs_free(x0);
#endif
    return -1;
  }

  if (!isfinite(*t) || !isfinite(x[0]) || !isfinite(x[n - 1])) {
#ifdef SPECTRAL_DEBUG
    scs_free(x0);
#endif
    return -1;
  }

  nu = k;
  nt = 0;
  eta = 0.0;
  t0 = *t;
  S = x[0];
  active_scale = ABS(*t) + ABS(x[0]);
  for (i = 1; i < k; ++i) {
    S += x[i];
    active_scale += ABS(x[i]);
  }

  a_u = x[nu - 1];
  a_t = x[nu];

  /* ---------------------------------
   *           main loop
   * --------------------------------- */
  while (S > *t + TOL_LARGEST_CONE * MAX(active_scale, ABS(S) + ABS(*t))) {
    ratio = (nu == k) ? 1.0 : (scs_float)(nt) / (k - nu);

    /* ------------------------------------------------------
     *                 compute step size
     * ------------------------------------------------------ */
    s1 = (nu == k) ? a_u - a_t : (a_u - a_t) / (ratio - 1);
    if (s1 < 0.0) {
      s1 = 0.0;
    }
    s3 = (S - *t) / (ratio * (nu + 1) + (k - nu));
    s = (nu == 0) ? s3 : MIN(s3, s1);

    if (nu + nt < n && nt > 0) {
      val = a_t - x[nu + nt];
      if (val < 0.0) {
        val = 0.0;
      }
      s = MIN(s, val);
    }

    /* --------------------------
     *        update state
     * -------------------------- */
    eta += s * ratio;
    S -= s * (ratio * nu + k - nu);
    *t = t0 + eta;

    if (nt > 0) {
      a_t -= s;
    }

    if (s == s3) {
      break;
    }

    if (nu != 0 && s == s1) {
      nu -= 1;
    }

    if (nu > 0) {
      a_u = x[nu - 1] - eta;
    }

    nt = (nt == 0) ? 2 : nt + 1;
  }

  /* update projection */
  for (i = 0; i < nu; ++i) {
    x[i] -= eta;
  }

  for (i = nu; i < nu + nt; ++i) {
    x[i] = a_t;
  }

#ifdef SPECTRAL_DEBUG
  {
    scs_float residuals[3];
    compute_cone_residuals(*t, x, t00, x0, residuals, n, k);
    scs_free(x0);
    if (residuals[0] > 1e-10 || residuals[1] > 1e-10 ||
        fabs(residuals[2]) > 1e-10) {
      return -1;
    }
  }
#endif

  return 0;
}

#ifdef SPECTRAL_DEBUG
static int cmp_desc(const void *a, const void *b) {
  scs_float da = *(const scs_float *)a;
  scs_float db = *(const scs_float *)b;
  if (da < db)
    return 1;
  if (da > db)
    return -1;
  return 0;
}

/* this function is not used in production so fine to allocate memory */
static scs_float sum_largest_val(const scs_float *x, scs_int n, scs_int k) {
  scs_float *x_temp = scs_malloc(n * sizeof(*x));
  scs_float val = 0.0;
  scs_int i;
  memcpy(x_temp, x, n * sizeof(*x));
  qsort(x_temp, n, sizeof(*x_temp), cmp_desc);

  for (i = 0; i < k; ++i) {
    val += x_temp[i];
  }
  scs_free(x_temp);
  return val;
}

static void compute_cone_residuals(scs_float t, const scs_float *x,
                                   scs_float t0, const scs_float *x0,
                                   scs_float residuals[3], scs_int n,
                                   scs_int k) {
  scs_float lmbda_t = t - t0;
  scs_float *lmbda_x = scs_malloc(n * sizeof(*x));
  scs_float sum_lmbda_x = 0.0;
  scs_int i;
  scs_float comp;
  scs_float pri_res;
  scs_float dual_res;

  for (i = 0; i < n; ++i) {
    lmbda_x[i] = x[i] - x0[i];
    sum_lmbda_x += lmbda_x[i];
  }

  comp = lmbda_t * t + SCS(dot)(lmbda_x, x, n);
  pri_res = sum_largest_val(x, n, k) - t;

  dual_res = fabs(sum_lmbda_x + lmbda_t * k);
  dual_res *= dual_res;

  for (i = 0; i < n; ++i) {
    if (lmbda_x[i] > 0) {
      dual_res += lmbda_x[i] * lmbda_x[i];
    }

    if (lmbda_x[i] + lmbda_t < 0) {
      dual_res += (lmbda_x[i] + lmbda_t) * (lmbda_x[i] + lmbda_t);
    }
  }

  residuals[0] = dual_res;
  residuals[1] = pri_res;
  residuals[2] = comp;

  scs_free(lmbda_x);
}
#endif

