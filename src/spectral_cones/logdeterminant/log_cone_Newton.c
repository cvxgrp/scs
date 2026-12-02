#include "glbopts.h" /* for scs_printf */
#include "linalg.h"
#include "scs_blas.h"
#include "util_spectral_cones.h"
#include <string.h> /* for memcpy */

/*
 * Spectral matrix cone projections, from "Projection onto Spectral Matrix
 * Cones" by Daniel Cederberg and Stephen Boyd, 2024.
 *
 * If you have any questions on the code, please reach out to the code author
 * Daniel Cederberg.
 *
 * This file implements Newton's method for projecting onto the logarithmic
 * cone.
 *
 * Last modified: 25 August 2024.
 */

#define LINESEARCH_RELATIVE_TOL 1e-14
#define MIN_INIT_LOG_CONE 1
#define MIN_DENOMINATOR 1e-14
#define MIN_X LOG_CONE_MIN_X
#define MIN_FLOAT (MIN_X / 2)
#define MIN_V LOG_CONE_MIN_V

#define MAX_ITER_NEWTON 100
/* Limits on Newton's backtracking line search, which shrinks the step by
 * BETA_NEWTON until the objective is finite and decreases enough (Armijo).
 * MIN_STEP_NEWTON: steps start at most 1; once the step falls below 1e-16
 * (about double machine epsilon) Newton gives up and log_cone_proj_wrapper
 * falls back to the IPM. Before, the search had no floor, and Newton went on
 * with steps that hardly moved the iterate. Tradeoff: a larger floor sends
 * more projections to the IPM, which costs more per projection; a smaller one
 * spends more objective evaluations (O(n) each) before giving up. On 20,000
 * random cold projections the floor sent 5 to the IPM, whose answers agreed
 * with the previous code's to 4e-5 relative. SFLOAT builds use the same
 * floor, far below float rounding, so there a stalled search takes all its
 * reductions before it gives up.
 * MAX_BACKTRACK_NEWTON: a cap on the number of reductions per search, a
 * backstop that does not depend on the step arithmetic. With BETA_NEWTON 0.8
 * the floor ends a search after at most 166 reductions, so this cap does not
 * bind unless BETA_NEWTON or MIN_STEP_NEWTON change. */
#define MAX_BACKTRACK_NEWTON 200
#define MIN_STEP_NEWTON 1e-16
#define ALPHA_NEWTON 0.01
#define BETA_NEWTON 0.8
#define TOL_NEWTON 1e-12
#define MAX_GRAD_STEPS 5

#define TERMINATE_DUE_TO_ZEROS -5
#define MAX_GRAD_STEPS_REACHED -6

/*
 * the CALLER of this function must make sure that the arguments belong to the
 * domain
 */
static scs_float obj_val(const scs_float *u, scs_float t0, scs_float v0,
                         const scs_float *x0, scs_int n) {
  scs_float v = u[0];
  const scs_float *x = u + 1;
  scs_float sx;
  scs_float obj;
  scs_int i;

  if (!(v > 0 && SCS(min_vec)(x, n) > 0)) {
    return NAN;
  }

  sx = -(v * SCS(sum_log)(x, n) - n * v * log(v));
  obj = 0.5 * (sx - t0) * (sx - t0) + 0.5 * (v - v0) * (v - v0);
  for (i = 0; i < n; ++i) {
    obj += 0.5 * (x[i] - x0[i]) * (x[i] - x0[i]);
  }
  return obj;
}

scs_int SCS(log_cone_Newton)(scs_float t0, scs_float v0, const scs_float *x0,
                             scs_float *u, scs_int n, scs_float *workspace,
                             Newton_stats *stats, bool *warm_start) {
  scs_float *t = u;
  scs_float *v = u + 1;
  scs_float *x = u + 2;
  scs_int n_plus_one = n + 1;

  /* check cone membership and special cases with analytic projections */
  bool ix_x0_non_neg = true;
  bool is_x0_pos = true;
  scs_int i = 0;

  scs_float obj_old;
  scs_float *grad;
  scs_float *d;
  scs_float *w;
  scs_float *du;
  scs_float *temp1;
  scs_float *u_new;
  size_t num_grad_steps;
  scs_int iter;
  scs_float newton_decrement;

  while (ix_x0_non_neg || is_x0_pos) {
    if (x0[i] < 0) {
      ix_x0_non_neg = false;
      is_x0_pos = false;
    } else if (x0[i] == 0) {
      is_x0_pos = false;
    }

    if (i == n - 1) {
      break;
    }
    ++i;
  }

  /* if (t0, v0, x0) belongs to cone */
  if ((v0 > 0 && is_x0_pos &&
       -v0 * (SCS(sum_log)(x0, n) - n * log(v0)) <= t0) ||
      (v0 == 0 && ix_x0_non_neg && t0 >= 0)) {
    *t = t0;
    *v = v0;
    memcpy(x, x0, sizeof(*x0) * n);
    stats->iter = IN_CONE;
    *warm_start = (*v > MIN_V && SCS(min_vec)(x, n) > MIN_X);
    return 0;
  }

  /* if (t0, v0, x0) belongs to negative dual cone */
  if (t0 < 0 && SCS(is_negative)(x0, n)) {
    scs_float sum = -n;
    for (i = 0; i < n; ++i) {
      sum -= log(x0[i] / t0);
    }
    sum *= t0;

    if (v0 <= sum) {
      memset(u, 0, (n + 2) * sizeof(*x0));
      stats->iter = IN_NEGATIVE_DUAL_CONE;
      /*
       * if 0 is the solution we should not use it to warmstart the next
       * iteration
       */
      *warm_start = false;
      return 0;
    }
  }

  /* special case with analytic solution */
  if (v0 <= 0 && t0 >= 0) {
    *t = t0;
    *v = 0;
    SCS(non_neg_proj)(x0, x, n);
    stats->iter = ANALYTICAL_SOL;
    *warm_start = false;
    return 0;
  }

  /*
   * if 'warm_start' is false we initialize in the point
   * (v, x) = (max(v0, MIN_INIT_LOG_CONE), max(x0, MIN_INIT_LOG_CONE)),
   * otherwise it is assumed that 'proj' has already been
   * initialized / warmstarted.
   */
  if (!(*warm_start) || !(*v > MIN_V && SCS(min_vec)(x, n) > MIN_X)) {
    *v = (v0 > MIN_INIT_LOG_CONE) ? v0 : MIN_INIT_LOG_CONE;

    for (i = 0; i < n; ++i) {
      x[i] = (x0[i] > MIN_INIT_LOG_CONE) ? x0[i] : MIN_INIT_LOG_CONE;
    }
  }

  obj_old = obj_val(u + 1, t0, v0, x0, n);
  if (!isfinite(obj_old)) {
    return -1;
  }

  /* parse workspace */
  grad = workspace;
  d = grad + n_plus_one;
  w = d + n_plus_one;
  du = w + n_plus_one;
  temp1 = du + n_plus_one;
  u_new = temp1 + n_plus_one;

  num_grad_steps = 0;
  iter = 0;
  newton_decrement = 0;
  for (iter = 1; iter <= MAX_ITER_NEWTON; ++iter) {
    scs_float temp0;
    scs_float a;
    scs_float c;
    scs_float v_inv;
    scs_float av;
    scs_float nominator;
    scs_float denominator;
    scs_float ratio;
    scs_float dirDer;
    scs_float step_size;
    scs_float new_obj;

    /*
     * A small value on v indicates that Newton's method converges to the
     * origin. In this case we should abort and apply an IPM.
     */
    if (*v < MIN_V) {
      stats->iter = TERMINATE_DUE_TO_ZEROS;
      return -1;
    }

    /*
     * To avoid pathological cases where some components of
     * x approach 0 we use a minimum threshold.
     */
    for (i = 0; i < n; i++) {
      x[i] = MAX(x[i], MIN_X);
    }

    /* compute gradient and Hessian */
    if (!(*v > MIN_FLOAT && SCS(min_vec)(x, n) > MIN_FLOAT)) {
      stats->iter = TERMINATE_DUE_TO_ZEROS;
      return -1;
    }
    temp0 = -SCS(sum_log)(x, n) + n * log(*v);
    a = (*v) * temp0 - t0;
    c = temp0 + n;

    grad[0] = a * c + (*v) - v0;
    v_inv = 1 / (*v);
    d[0] = 1 + a * (-a * (v_inv * v_inv) + n * v_inv - 2 * c * v_inv);
    w[0] = -(a + (*v) * c) * v_inv;
    av = a * (*v);

    for (i = 1; i < n + 1; ++i) {
      scs_float x_inv;
      if (!(x[i - 1] > 0)) {
        stats->iter = TERMINATE_DUE_TO_ZEROS;
        return -1;
      }
      x_inv = 1 / x[i - 1];
      grad[i] = -av * x_inv + x[i - 1] - x0[i - 1];
      d[i] = 1 + av * (x_inv * x_inv);
      w[i] = (*v) * x_inv;
    }

    /*
     * Solve for Newton step. I have seen a scenario when the variable
     * 'denominator' becomes 0. This occurred when Newton's method
     * converged to the origin and the IPM was necessary
     * to converge to the correct point. We therefore abort when the
     * denominator becomes very close to 0, since this may indicate
     * that Newton's method is converging to the wrong point and in this
     * case it is necessary to apply an IPM.
     */
    nominator = 0;
    denominator = 1;
    for (i = 0; i < n + 1; ++i) {
      if (!(fabs(d[i]) > MIN_FLOAT)) {
        stats->iter = TERMINATE_DUE_TO_ZEROS;
        return -1;
      }
      du[i] = -grad[i] / d[i];
      nominator += w[i] * du[i];
      temp1[i] = w[i] / d[i];
      denominator += w[i] * temp1[i];
    }

    if (!(fabs(denominator) >= MIN_DENOMINATOR)) {
      stats->iter = TERMINATE_DUE_TO_ZEROS;
      return -1;
    }

    ratio = -nominator / denominator;
    SCS(add_scaled_array)(du, temp1, n_plus_one, ratio);

    /*
     * if the Newton direction is not descent we use the negative gradient
     * as the search direction, provided that it hasn't been used many times
     * before.
     */
    dirDer = SCS(dot)(grad, du, n_plus_one);
    if (dirDer > 0) {
      if (num_grad_steps >= MAX_GRAD_STEPS) {
        stats->iter = MAX_GRAD_STEPS_REACHED;
        return -1;
      }

      num_grad_steps += 1;
      dirDer = 0;

      for (i = 0; i < n + 1; ++i) {
        du[i] = -grad[i];
        dirDer -= grad[i] * grad[i];
      }
    }
    if (!isfinite(dirDer)) {
      return -1;
    }

    /* compute Newton decrement and check termination criteria */
    newton_decrement = -dirDer;
    if (newton_decrement <= 2 * TOL_NEWTON) {
      break;
    }

    /* find largest step size with respect to the domain */
    step_size = 1;
    for (i = 0; i < n + 1; i++) {
      if (du[i] < 0) {
        scs_float max_step = -0.99 * u[i + 1] / du[i];
        step_size = MIN(step_size, max_step);
      }
    }

    /*
     * backtracking line search. First two lines do
     * u_new = u + t * du;
     */
    {
      scs_int bt_iter = 0;
      memcpy(u_new + 1, u + 1, n_plus_one * sizeof(*u));
      SCS(add_scaled_array)(u_new + 1, du, n_plus_one, step_size);
      new_obj = obj_val(u_new + 1, t0, v0, x0, n);
      while (!isfinite(new_obj) ||
             (1 - LINESEARCH_RELATIVE_TOL) * new_obj >
                 obj_old + ALPHA_NEWTON * step_size * dirDer) {
        step_size *= BETA_NEWTON;
        ++bt_iter;
        if (bt_iter >= MAX_BACKTRACK_NEWTON ||
            !(step_size >= MIN_STEP_NEWTON)) {
          return -1;
        }
        memcpy(u_new + 1, u + 1, n_plus_one * sizeof(*u));
        SCS(add_scaled_array)(u_new + 1, du, n_plus_one, step_size);
        new_obj = obj_val(u_new + 1, t0, v0, x0, n);
      }
    }

    obj_old = new_obj;
    memcpy(u + 1, u_new + 1, n_plus_one * sizeof(*u));
  }

  if (!(SCS(min_vec)(x, n) > MIN_FLOAT && *v > MIN_FLOAT)) {
    stats->iter = TERMINATE_DUE_TO_ZEROS;
    return -1;
  }
  *t = -(*v) * (SCS(sum_log)(x, n) - n * log(*v));
  if (!isfinite(*t)) {
    return -1;
  }

  *warm_start = (*v > MIN_V && SCS(min_vec)(x, n) > MIN_X);
  stats->iter = (int)iter;
  return 0;
}
