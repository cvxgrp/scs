#ifndef UTILSPECTRALCONES_H
#define UTILSPECTRALCONES_H

#ifdef __cplusplus
extern "C" {
#endif

#include "glbopts.h"
#include "scs_blas.h"
#include "scs_types.h"
#include <assert.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>

#define IN_CONE -1
#define IN_NEGATIVE_DUAL_CONE -2
#define ANALYTICAL_SOL -3

/* Lower bounds on x and v for Newton's method in the log-cone projection
 * (log_cone_Newton.c calls them MIN_X and MIN_V, with the same values as
 * before; they sit here because log_cone_wrapper.c uses them too).
 * - Before each Newton step every x_i below LOG_CONE_MIN_X is raised to it,
 *   so sum(log x) and 1/x_i stay finite.
 * - Once v falls below LOG_CONE_MIN_V, Newton is abandoned for the IPM: a v
 *   that small means Newton is heading for the origin, where its log terms
 *   blow up.
 * - A previous projection is used as Newton's warm start only if its v and
 *   every x_i are above these bounds; otherwise Newton starts cold. A start
 *   with v = 0 (the analytic branch) lies outside the objective's domain, and
 *   before this rule such a start aborted on an assert, or in NDEBUG builds
 *   pushed the projection to the IPM.
 * Tradeoff: larger bounds send more projections near the cone boundary to the
 * IPM, which costs more per projection, and cold start Newton more often;
 * smaller bounds let Newton run where log x_i and 1/x_i are badly scaled. */
#define LOG_CONE_MIN_X 1e-17
#define LOG_CONE_MIN_V 1e-14

/* used for sorting in ell1-norm cone and sum of largest cone. */
typedef struct {
  scs_float value;
  scs_int index;
} Value_index;

typedef struct {
  int iter;

  /* if plain Newton computed the projection or if an IPM was used */
  int newton_success;

  /* dual_res, pri_res, complementarity for the projection problem */
  scs_float residuals[3];
} Newton_stats;

bool SCS(is_pos)(const scs_float *x, scs_int n);
bool SCS(is_negative)(const scs_float *x, scs_int n);
void SCS(non_neg_proj)(const scs_float *src, scs_float *dst, scs_int n);
void SCS(print_vector)(const scs_float *x, scs_int n);
scs_float SCS(sum_log)(const scs_float *x, scs_int n);
scs_float SCS(min_vec)(const scs_float *vec, scs_int n);

scs_int SCS(proj_sum_largest_cone_sorted)(scs_float *t, scs_float *x, scs_int n,
                                          scs_int k);
scs_int SCS(ell1_cone_proj_sorted)(scs_float t0, const scs_float *x0,
                                   scs_float *proj, scs_int n);
scs_int SCS(log_cone_Newton)(scs_float t0, scs_float v0, const scs_float *x0,
                             scs_float *proj, scs_int n, scs_float *workspace,
                             Newton_stats *stats, bool *warm_start);
scs_int SCS(log_cone_IPM)(scs_float t0, scs_float v0, scs_float *x0,
                          scs_float *u1, scs_int n, scs_float *workspace,
                          Newton_stats *stats, scs_int variant);
scs_int SCS(log_cone_proj_wrapper)(scs_float t0, scs_float v0, scs_float *x0,
                                   scs_float *proj, scs_int n,
                                   scs_float *workspace, Newton_stats *stats,
                                   bool *warm_start);

#ifdef __cplusplus
}
#endif
#endif
