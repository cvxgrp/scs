#include "cones.h"
#include "glbopts.h"
#include "linalg.h"
#include "minunit.h"
#include "scs.h"
#include "util.h"

/* Tests for the PSD diagonal-congruence (rank-one svec-diagonal) metric.
 *
 * 1. enforce_cone_boundaries on a PSD block must return exactly
 *    rank-one weights w_ij = delta_i * delta_j within clamp bounds.
 * 2. proj_dual_cone under such a metric must produce a Moreau split
 *    x = out - R^{-1} p with out in K, p in K*, and <out, p> = 0.
 *    Memberships are verified with metric-free Euclidean projections.
 */

#define PSD_N (7)
#define PSD_M ((PSD_N * (PSD_N + 1)) / 2)

static scs_int psd_svec_idx(scs_int i, scs_int j, scs_int n) {
  return j * n - (j * (j - 1)) / 2 + (i - j);
}

/* deterministic LCG so the test has no platform variance */
static scs_float psd_rand(scs_int *state) {
  *state = (scs_int)((1103515245u * (unsigned long)*state + 12345u) &
                     0x7fffffffu);
  return 2.0 * ((scs_float)*state / (scs_float)0x7fffffff) - 1.0;
}

static const char *test_psd_metric(void) {
  ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
  ScsConeWork *cw, *eucl;
  scs_int s_dims[1] = {PSD_N};
  scs_float r_y[PSD_M], prof[PSD_M], delta[PSD_N];
  scs_float x[PSD_M], out[PSD_M], p[PSD_M], chk[PSD_M];
  scs_float dot, nrm, dist;
  scs_int i, j, seed = 12345;

  k->ssize = 1;
  k->s = s_dims;
  cw = SCS(init_cone)(k, PSD_M);
  eucl = SCS(init_cone)(k, PSD_M);
  mu_assert("psd_metric: cone init failed", cw && eucl);

  /* --- 1. rank-one fit --- */
  for (i = 0; i < PSD_M; ++i) {
    prof[i] = exp(1.5 * psd_rand(&seed)); /* arbitrary positive profile */
  }
  SCS(enforce_cone_boundaries)(cw, prof, &SCS(mean), 1);
  for (i = 0; i < PSD_N; ++i) {
    delta[i] = SQRTF(prof[psd_svec_idx(i, i, PSD_N)]);
  }
  for (j = 0; j < PSD_N; ++j) {
    for (i = j; i < PSD_N; ++i) {
      scs_float w = prof[psd_svec_idx(i, j, PSD_N)];
      mu_assert("psd_metric: fit not rank-one",
                ABS(w - delta[i] * delta[j]) <=
                    VERIFY_TOL(1e-12, 1e-5) * (1. + ABS(w)));
      mu_assert("psd_metric: fit outside clamp bounds",
                w >= DIAG_SCALE_MULT_MIN * (1. - VERIFY_TOL(1e-12, 1e-5)) &&
                    w <= DIAG_SCALE_MULT_MAX * (1. + VERIFY_TOL(1e-12, 1e-5)));
    }
  }

  /* --- 2. Moreau split under the fitted metric --- */
  memcpy(r_y, prof, PSD_M * sizeof(scs_float));
  for (i = 0; i < PSD_M; ++i) {
    x[i] = 2.0 * psd_rand(&seed);
  }
  memcpy(out, x, PSD_M * sizeof(scs_float));
  mu_assert("psd_metric: projection failed",
            SCS(proj_dual_cone)(out, cw, SCS_NULL, r_y) == 0);

  /* p = R (out - x) must lie in K* (= K); out must lie in K. */
  for (i = 0; i < PSD_M; ++i) {
    p[i] = r_y[i] * (out[i] - x[i]);
  }
  memcpy(chk, out, PSD_M * sizeof(scs_float));
  SCS(proj_dual_cone)(chk, eucl, SCS_NULL, SCS_NULL);
  dist = SCS(norm_inf_diff)(chk, out, PSD_M);
  nrm = SCS(norm_inf)(out, PSD_M);
  mu_assert("psd_metric: primal part not in cone",
            dist <= VERIFY_TOL(1e-9, 1e-4) * (1. + nrm));

  memcpy(chk, p, PSD_M * sizeof(scs_float));
  SCS(proj_dual_cone)(chk, eucl, SCS_NULL, SCS_NULL);
  dist = SCS(norm_inf_diff)(chk, p, PSD_M);
  nrm = SCS(norm_inf)(p, PSD_M);
  mu_assert("psd_metric: dual part not in cone",
            dist <= VERIFY_TOL(1e-9, 1e-4) * (1. + nrm));

  dot = SCS(dot)(out, p, PSD_M);
  mu_assert("psd_metric: Moreau parts not orthogonal",
            ABS(dot) <=
                VERIFY_TOL(1e-9, 1e-4) * (1. + SCS(norm_inf)(x, PSD_M)));

  /* uniform metric must reproduce the Euclidean projection exactly */
  for (i = 0; i < PSD_M; ++i) {
    r_y[i] = 0.25;
    out[i] = x[i];
    chk[i] = x[i];
  }
  SCS(proj_dual_cone)(out, cw, SCS_NULL, r_y);
  SCS(proj_dual_cone)(chk, eucl, SCS_NULL, SCS_NULL);
  mu_assert("psd_metric: uniform metric deviates from Euclidean",
            SCS(norm_inf_diff)(chk, out, PSD_M) <= VERIFY_TOL(1e-13, 1e-5));

  SCS(finish_cone)(cw);
  SCS(finish_cone)(eucl);
  scs_free(k);
  return 0;
}

/* Verify c->psd_tw[0].gamma is large enough for the largest real PSD block even
 * when a complex PSD block on thread 0 has higher cost under USE_PARALLEL_PSD,
 * that reusing gamma across multiple blocks/updates gives exact rank-one fits,
 * and that ell == NULL cleanly falls back to scalar averaging f(vec, sz). */
static const char *test_psd_metric_parallel_gamma_and_fallback(void) {
  ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
  ScsConeWork *cw, *eucl;
  scs_int s_dims[2] = {50, 10};
  scs_int cs_dims[1] = {40};
  scs_int m = (50 * 51) / 2 + (10 * 11) / 2 + 40 * 40;
  scs_float *prof = (scs_float *)scs_calloc(m, sizeof(scs_float));
  scs_float *r_y = (scs_float *)scs_calloc(m, sizeof(scs_float));
  scs_float *x = (scs_float *)scs_calloc(m, sizeof(scs_float));
  scs_float *out = (scs_float *)scs_calloc(m, sizeof(scs_float));
  scs_float *p = (scs_float *)scs_calloc(m, sizeof(scs_float));
  scs_float *chk = (scs_float *)scs_calloc(m, sizeof(scs_float));
  scs_float delta[50];
  scs_int i, j, b, off, seed = 67890;
  scs_float dot, nrm, dist;

  k->ssize = 2;
  k->s = s_dims;
  k->cssize = 1;
  k->cs = cs_dims;
  cw = SCS(init_cone)(k, m);
  eucl = SCS(init_cone)(k, m);
  mu_assert("psd_gamma_fallback: cone init failed",
            cw && eucl && prof && r_y && x && out && p && chk);

  /* Run rank-one fit twice to confirm scratch buffer zeroing between calls
   * and across both real blocks (n=50 and n=10). */
  for (j = 0; j < 2; ++j) {
    for (i = 0; i < m; ++i) {
      prof[i] = exp(1.5 * psd_rand(&seed));
    }
    SCS(enforce_cone_boundaries)(cw, prof, &SCS(mean), 1);
    off = 0;
    for (b = 0; b < 2; ++b) {
      scs_int n = s_dims[b];
      for (i = 0; i < n; ++i) {
        delta[i] = SQRTF(prof[off + psd_svec_idx(i, i, n)]);
      }
      for (int c = 0; c < n; ++c) {
        for (i = c; i < n; ++i) {
          scs_float w = prof[off + psd_svec_idx(i, c, n)];
          mu_assert("psd_gamma_fallback: fit not rank-one",
                    ABS(w - delta[i] * delta[c]) <=
                        VERIFY_TOL(1e-12, 1e-5) * (1. + ABS(w)));
        }
      }
      off += (n * (n + 1)) / 2;
    }
  }

  /* Verify Moreau split under the fitted rank-one metric */
  memcpy(r_y, prof, m * sizeof(scs_float));
  for (i = 0; i < m; ++i) {
    x[i] = 2.0 * psd_rand(&seed);
  }
  memcpy(out, x, m * sizeof(scs_float));
  mu_assert("psd_gamma_fallback: projection failed",
            SCS(proj_dual_cone)(out, cw, SCS_NULL, r_y) == 0);
  for (i = 0; i < m; ++i) {
    p[i] = r_y[i] * (out[i] - x[i]);
  }
  memcpy(chk, out, m * sizeof(scs_float));
  SCS(proj_dual_cone)(chk, eucl, SCS_NULL, SCS_NULL);
  dist = SCS(norm_inf_diff)(chk, out, m);
  nrm = SCS(norm_inf)(out, m);
  mu_assert("psd_gamma_fallback: primal part not in cone",
            dist <= VERIFY_TOL(1e-9, 1e-4) * (1. + nrm));
  memcpy(chk, p, m * sizeof(scs_float));
  SCS(proj_dual_cone)(chk, eucl, SCS_NULL, SCS_NULL);
  dist = SCS(norm_inf_diff)(chk, p, m);
  nrm = SCS(norm_inf)(p, m);
  mu_assert("psd_gamma_fallback: dual part not in cone",
            dist <= VERIFY_TOL(1e-9, 1e-4) * (1. + nrm));
  dot = SCS(dot)(out, p, m);
  mu_assert("psd_gamma_fallback: Moreau parts not orthogonal",
            ABS(dot) <= VERIFY_TOL(1e-8, 1e-3) * (1. + SCS(norm_inf)(x, m)));

  /* Verify ell == NULL fallback collapses to scalar mean instead of leaving
   * non-rank-one weights. */
  {
    ScsPsdWork *saved_tw = cw->psd_tw;
    scs_int sz0 = (s_dims[0] * (s_dims[0] + 1)) / 2;
    scs_float expected_mean;
    for (i = 0; i < m; ++i) {
      prof[i] = exp(1.5 * psd_rand(&seed));
    }
    expected_mean = SCS(mean)(prof, sz0);
    cw->psd_tw = SCS_NULL;
    SCS(enforce_cone_boundaries)(cw, prof, &SCS(mean), 1);
    cw->psd_tw = saved_tw;
    for (i = 0; i < sz0; ++i) {
      mu_assert("psd_gamma_fallback: scalar fallback failed",
                ABS(prof[i] - expected_mean) <=
                    VERIFY_TOL(1e-12, 1e-5) * (1. + ABS(expected_mean)));
    }
  }

  SCS(finish_cone)(cw);
  SCS(finish_cone)(eucl);
  scs_free(prof);
  scs_free(r_y);
  scs_free(x);
  scs_free(out);
  scs_free(p);
  scs_free(chk);
  scs_free(k);
  return 0;
}
