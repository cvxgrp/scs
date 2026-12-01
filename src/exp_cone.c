/*
 * Exponential cone projection via Newton's method.
 * Handles both primal and dual exponential cones using Moreau decomposition.
 */

#include "cones.h"
#include "glbopts.h"
#include "linalg.h"
#include "scs.h"

#define EXP_CONE_INFINITY_VALUE (1E15)

/*
 * Exponential cone projection routines, based on:
 * "Projection onto the exponential cone: a univariate root-finding problem"
 * by Henrik A. Friberg, 2021.
 */

static inline scs_int _isfinite(scs_float x) {
  return ABS(x) < EXP_CONE_INFINITY_VALUE;
}

static inline scs_float _clip(scs_float x, scs_float l, scs_float u) {
  return MAX(l, MIN(u, x));
}

static inline void _copy(scs_float *dest, const scs_float *src) {
  dest[0] = src[0];
  dest[1] = src[1];
  dest[2] = src[2];
}

static inline scs_float norm_diff_sq_3(const scs_float *a, const scs_float *b) {
  scs_float d0 = a[0] - b[0];
  scs_float d1 = a[1] - b[1];
  scs_float d2 = a[2] - b[2];
  return d0 * d0 + d1 * d1 + d2 * d2;
}

/* As defined in Friberg, 2021 (multiplied by positive polynomial). */
static scs_float hfun_f(const scs_float *v0, scs_float rho) {
  scs_float t0 = v0[2], s0 = v0[1], r0 = v0[0];
  scs_float exprho = EXPF(rho);
  scs_float expnegrho = 1.0 / exprho; /* EXPF(-rho) == 1/EXPF(rho) */

  return ((rho - 1) * r0 + s0) * exprho - (r0 - rho * s0) * expnegrho -
         (rho * (rho - 1) + 1) * t0;
}

static void hfun_fd(const scs_float *v0, scs_float rho, scs_float *f,
                    scs_float *df) {
  scs_float t0 = v0[2], s0 = v0[1], r0 = v0[0];
  scs_float exprho = EXPF(rho);
  scs_float expnegrho = 1.0 / exprho; /* EXPF(-rho) == 1/EXPF(rho) */

  *f = ((rho - 1) * r0 + s0) * exprho - (r0 - rho * s0) * expnegrho -
       (rho * (rho - 1) + 1) * t0;

  /* Gradient of function at v0 */
  *df = (rho * r0 + s0) * exprho + (r0 - (rho - 1) * s0) * expnegrho -
        (2 * rho - 1) * t0;
}

/* Binary search for the root of the hfun function */
static scs_float root_search_binary(const scs_float *v0, scs_float xl,
                                    scs_float xu, scs_float x) {
#ifdef SFLOAT
  const scs_float EPS = 1e-6; /* looser tolerance for binary search */
#else
  const scs_float EPS = 1e-12; /* looser tolerance for binary search */
#endif
  const scs_int MAXITER = 40;
  scs_int i;
  scs_float x_plus = x, f;

#if VERBOSITY > 0
  scs_printf("Exp cone: Newton method failed, resorting to binary search.\n");
#endif

  for (i = 0; i < MAXITER; i++) {
    f = hfun_f(v0, x);

    if (f < 0.0) {
      xl = x;
    } else {
      xu = x;
    }

    /* Binary search step */
    x_plus = 0.5 * (xl + xu);

    if (ABS(x_plus - x) <= EPS * MAX(1.0, ABS(x_plus)) || (x_plus == xl) ||
        (x_plus == xu)) {
      break;
    }
    x = x_plus;
  }
  return x_plus;
}

/* Use damped Newton's method to find the root of the hfun function */
static scs_float root_search_newton(const scs_float *v0, scs_float xl,
                                    scs_float xu, scs_float x) {
  /* Parameters taken from Friberg code. */
#ifdef SFLOAT
  const scs_float EPS = 5e-7;
  const scs_float DFTOL = 5e-6; /* ~pow(EPS, 6.0 / 7.0) */
#else
  const scs_float EPS = 1e-15;
  const scs_float DFTOL = 1e-13; /* pow(EPS, 6.0 / 7.0) */
#endif
  const scs_int MAXITER = 20;
  const scs_float LODAMP = 0.05;
  const scs_float HIDAMP = 0.95;

  scs_float x_plus, f, df;
  scs_int i, converged = 0;

  for (i = 0; i < MAXITER; i++) {
    hfun_fd(v0, x, &f, &df);

    if (ABS(f) <= EPS) { /* root found */
      converged = 1;
      break;
    }

    /* Update bounds */
    if (!isnan(f)) {
      if (f < 0.0) {
        xl = x;
      } else {
        xu = x;
      }
    }

    /* If bracket collapsed */
    if (xu <= xl) {
      xu = 0.5 * (xu + xl);
      xl = xu;
      converged = 1;
      break;
    }

    /* Check for flat gradient or infinity */
    if (!_isfinite(f) || df < DFTOL) {
      break;
    }

    /* Newton step */
    x_plus = x - f / df;

    if (ABS(x_plus - x) <= EPS * MAX(1.0, ABS(x_plus))) {
      converged = 1;
      break;
    }

    /* Damped update with projection onto bounds */
    if (x_plus >= xu) {
      x = MIN(LODAMP * x + HIDAMP * xu, xu);
    } else if (x_plus <= xl) {
      x = MAX(LODAMP * x + HIDAMP * xl, xl);
    } else {
      x = x_plus;
    }
  }

  if (converged) { /* Newton's method converged */
#if VERBOSITY > 0
    scs_printf("Exp cone: Newton iters:%i, f:%.4e, df:%.4e\n", (int)i, f, df);
#endif
    return _clip(x, xl, xu);
  }

  /* Fall back to binary search if Newton failed */
  return root_search_binary(v0, xl, xu, x);
}

/* Try heuristic (cheap) projection for primal cone */
static scs_float proj_primal_exp_cone_heuristic(const scs_float *v0,
                                                scs_float *vp) {
  scs_float t0 = v0[2], s0 = v0[1], r0 = v0[0];
  scs_float dist_sq, tp, newdist_sq;

  /* Perspective boundary */
  vp[2] = MAX(t0, 0.0);
  vp[1] = 0.0;
  vp[0] = MIN(r0, 0.0);
  dist_sq = norm_diff_sq_3(v0, vp);

  /* Perspective interior */
  if (s0 > 0.0) {
    tp = MAX(t0, s0 * EXPF(r0 / s0));
    newdist_sq = (tp - t0) * (tp - t0);
    if (newdist_sq < dist_sq) {
      vp[2] = tp;
      vp[1] = s0;
      vp[0] = r0;
      dist_sq = newdist_sq;
    }
  }
  return dist_sq;
}

/* Try heuristic (cheap) projection for polar cone */
static scs_float proj_polar_exp_cone_heuristic(const scs_float *v0,
                                               scs_float *vd) {
  scs_float t0 = v0[2], s0 = v0[1], r0 = v0[0];
  scs_float dist_sq, td, newdist_sq;

  /* Perspective boundary */
  vd[2] = MIN(t0, 0.0);
  vd[1] = MIN(s0, 0.0);
  vd[0] = 0.0;
  dist_sq = norm_diff_sq_3(v0, vd);

  /* Perspective interior */
  if (r0 > 0.0) {
    td = MIN(t0, -r0 * EXPF(s0 / r0 - 1.0));
    newdist_sq = (t0 - td) * (t0 - td);
    if (newdist_sq < dist_sq) {
      vd[2] = td;
      vd[1] = s0;
      vd[0] = r0;
      dist_sq = newdist_sq;
    }
  }
  return dist_sq;
}

static scs_float ppsi(const scs_float *v0) {
  scs_float s0 = v0[1], r0 = v0[0];
  scs_float psi;

  if (r0 > s0) {
    psi = (r0 - s0 + SQRTF(r0 * r0 + s0 * s0 - r0 * s0)) / r0;
  } else {
    psi = -s0 / (r0 - s0 - SQRTF(r0 * r0 + s0 * s0 - r0 * s0));
  }

  return ((psi - 1.0) * r0 + s0) / (psi * (psi - 1.0) + 1.0);
}

static scs_float pomega(scs_float rho) {
  scs_float val = EXPF(rho) / (rho * (rho - 1.0) + 1.0);

  if (rho < 2.0) {
    val = MIN(val, EXPF(2.0) / 3.0);
  }
  return val;
}

static scs_float dpsi(const scs_float *v0) {
  scs_float s0 = v0[1], r0 = v0[0];
  scs_float psi;

  if (s0 > r0) {
    psi = (r0 - SQRTF(r0 * r0 + s0 * s0 - r0 * s0)) / s0;
  } else {
    psi = (r0 - s0) / (r0 + SQRTF(r0 * r0 + s0 * s0 - r0 * s0));
  }

  return (r0 - psi * s0) / (psi * (psi - 1.0) + 1.0);
}

static scs_float domega(scs_float rho) {
  scs_float val = -EXPF(-rho) / (rho * (rho - 1.0) + 1.0);

  if (rho > -1.0) {
    val = MAX(val, -EXPF(1.0) / 3.0);
  }
  return val;
}

/* Generate upper and lower search bounds for root of hfun */
static void exp_search_bracket(const scs_float *v0, scs_float pdist_sq,
                               scs_float ddist_sq, scs_float *low_out,
                               scs_float *upr_out) {
  scs_float t0 = v0[2], s0 = v0[1], r0 = v0[0];
  scs_float baselow = -EXP_CONE_INFINITY_VALUE;
  scs_float baseupr = EXP_CONE_INFINITY_VALUE;
  scs_float low = -EXP_CONE_INFINITY_VALUE;
  scs_float upr = EXP_CONE_INFINITY_VALUE;
  scs_float Dp, Dd, curbnd, fl, fu, tpu, tdl, sgn, val;

  Dp = SQRTF(MAX(pdist_sq - MIN(s0, 0.0) * MIN(s0, 0.0), 0.0));
  Dd = SQRTF(MAX(ddist_sq - MIN(r0, 0.0) * MIN(r0, 0.0), 0.0));

  if (t0 > 0.0) {
    curbnd = LOGF(t0 / ppsi(v0));
    low = MAX(low, curbnd);
  } else if (t0 < 0.0) {
    curbnd = -LOGF(-t0 / dpsi(v0));
    upr = MIN(upr, curbnd);
  }

  if (r0 > 0.0) {
    baselow = 1.0 - s0 / r0;
    low = MAX(low, baselow);
    tpu = MAX(1e-12, MIN(Dd, Dp + t0));
    val = r0 * pomega(low);
    sgn = val < 0 ? -1 : 1;
    curbnd = MAX(low, baselow + SAFEDIV_POS(tpu, ABS(val)) * sgn);
    upr = MIN(upr, curbnd);
  }

  if (s0 > 0.0) {
    baseupr = r0 / s0;
    upr = MIN(upr, baseupr);
    tdl = -MAX(1e-12, MIN(Dp, Dd - t0));
    val = s0 * domega(upr);
    sgn = val < 0 ? -1 : 1;
    curbnd = MIN(upr, baseupr - SAFEDIV_POS(tdl, ABS(val)) * sgn);
    low = MAX(low, curbnd);
  }

  /* Guarantee valid bracket. Floating point errors can push bounds
   * slightly outside base interval or flip low/upr.
   */
  low = _clip(MIN(low, upr), baselow, baseupr);
  upr = _clip(MAX(low, upr), baselow, baseupr);

  if (low != upr) {
    fl = hfun_f(v0, low);
    fu = hfun_f(v0, upr);

    if (fl * fu > 0.0) {
      if (ABS(fl) < ABS(fu)) {
        upr = low;
      } else {
        low = upr;
      }
    }
  }

  *low_out = low;
  *upr_out = upr;
}

/* convert from rho to primal projection */
static scs_float proj_sol_primal_exp_cone(const scs_float *v0, scs_float rho,
                                          scs_float *vp) {
  scs_float linrho = (rho - 1.0) * v0[0] + v0[1];
  scs_float exprho = EXPF(rho);
  scs_float quadrho, dist_sq;

  if (linrho > 0.0 && _isfinite(exprho)) {
    quadrho = rho * (rho - 1.0) + 1.0;
    vp[2] = exprho * linrho / quadrho;
    vp[1] = linrho / quadrho;
    vp[0] = rho * linrho / quadrho;
    dist_sq = norm_diff_sq_3(vp, v0);
  } else {
    vp[2] = EXP_CONE_INFINITY_VALUE;
    vp[1] = 0.0;
    vp[0] = 0.0;
    dist_sq = EXP_CONE_INFINITY_VALUE;
  }
  return dist_sq;
}

/* convert from rho to polar projection */
static scs_float proj_sol_polar_exp_cone(const scs_float *v0, scs_float rho,
                                         scs_float *vd) {
  scs_float linrho = v0[0] - rho * v0[1];
  scs_float exprho = EXPF(-rho);
  scs_float quadrho, dist_sq;

  if (linrho > 0.0 && _isfinite(exprho)) {
    quadrho = rho * (rho - 1.0) + 1.0;
    vd[2] = -exprho * linrho / quadrho;
    vd[1] = (1.0 - rho) * linrho / quadrho;
    vd[0] = linrho / quadrho;
    dist_sq = norm_diff_sq_3(v0, vd);
  } else {
    vd[2] = -EXP_CONE_INFINITY_VALUE;
    vd[1] = 0.0;
    vd[0] = 0.0;
    dist_sq = EXP_CONE_INFINITY_VALUE;
  }
  return dist_sq;
}

/* Project onto primal or dual exponential cone, performed in-place.
 * If `primal=0` then project on the dual cone, otherwise project
 * onto primal. Taken from algorithm in Friberg, 2021.
 */
scs_float SCS(proj_pd_exp_cone)(scs_float *v0, scs_int primal) {
#ifdef SFLOAT
  const scs_float TOL = 1e-6;
#else
  const scs_float TOL = 1e-8; /* pow(1e-10, 2.0 / 3.0); */
#endif
  scs_float scale, xl, xh, pdist_sq, ddist_sq, err, rho, dist_hat_sq;
  scs_float vp[3], vd[3], v_hat[3];
  scs_int opt;

  /* Projection onto a cone is positively homogeneous: scale to unit inf-norm
   * so heuristic tolerances, brackets and Newton checks are scale-invariant. */
  scale = MAX(ABS(v0[0]), MAX(ABS(v0[1]), ABS(v0[2])));
  if (scale == 0.0) {
    return 0.0;
  }
  v0[0] /= scale;
  v0[1] /= scale;
  v0[2] /= scale;

  if (!primal) {
    /* This routine actually projects onto primal and polar cones
     * simultaneously. So to make it project onto dual, use this:
     * Pi_{C^*}(v0) = -Pi_{C^polar}(-v0)
     */
    v0[0] *= -1.0;
    v0[1] *= -1.0;
    v0[2] *= -1.0;
  }

  pdist_sq = proj_primal_exp_cone_heuristic(v0, vp);
  ddist_sq = proj_polar_exp_cone_heuristic(v0, vd);

  err = ABS(vp[0] + vd[0] - v0[0]);
  err = MAX(err, ABS(vp[1] + vd[1] - v0[1]));
  err = MAX(err, ABS(vp[2] + vd[2] - v0[2]));

  /* Skip root search if presolve rules apply
   * or optimality conditions are satisfied
   */
  opt = (v0[1] <= 0.0 && v0[0] <= 0.0);
  opt |= (MIN(pdist_sq, ddist_sq) <= TOL * TOL);
  opt |= (err <= TOL && SCS(dot)(vp, vd, 3) <= TOL);

  if (!opt) {
    exp_search_bracket(v0, pdist_sq, ddist_sq, &xl, &xh);
    rho = root_search_newton(v0, xl, xh, 0.5 * (xl + xh));

    if (primal) {
      /* Primal cone projection. */
      dist_hat_sq = proj_sol_primal_exp_cone(v0, rho, v_hat);
      if (dist_hat_sq <= pdist_sq) {
        _copy(vp, v_hat);
        pdist_sq = dist_hat_sq;
      }
    } else {
      /* Polar cone projection. */
      dist_hat_sq = proj_sol_polar_exp_cone(v0, rho, v_hat);
      if (dist_hat_sq <= ddist_sq) {
        _copy(vd, v_hat);
        ddist_sq = dist_hat_sq;
      }
    }
  }

  if (primal) {
    v0[0] = scale * vp[0];
    v0[1] = scale * vp[1];
    v0[2] = scale * vp[2];
    return scale * SQRTF(pdist_sq);
  }

  /* Polar cone -> dual cone. */
  v0[0] = -scale * vd[0];
  v0[1] = -scale * vd[1];
  v0[2] = -scale * vd[2];
  return scale * SQRTF(ddist_sq);
}
