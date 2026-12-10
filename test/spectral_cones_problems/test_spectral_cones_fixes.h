#include "cones.h"
#include "glbopts.h"
#include "linalg.h"
#include "linsys.h"
#include "minunit.h"
#include "problem_utils.h"
#include "scs.h"
#include "util.h"
#include "util_spectral_cones.h"

#include <math.h>
#include <string.h>

/* Regression tests for spectral cone projection bugs:
 * 1. sum_largest_cone.c OOB read on large/scaled inputs and s == s3 == s1 ties.
 * 2. log_cone_Newton.c / logdet_cone.c warm-start crash after analytic branch
 *    and IN_NEGATIVE_DUAL_CONE fast path.
 * 3. log_cone_IPM.c div-by-zero + infinite hang on (t0 < 0, v0 < 0, x0 == 0).
 * 4. ell1_cone Value_index with scs_int indices.
 */

static const char *test_sum_largest_large_scale(void) {
  scs_int n = 3, k = 2;
  scs_float t;
  scs_float *x = (scs_float *)scs_calloc(n, sizeof(scs_float));
  scs_int status;

  /* Exact old ASan heap-buffer-overflow reproducer: [1e8, 1e8, -1e8] */
  t = 0.0;
  x[0] = 1e8;
  x[1] = 1e8;
  x[2] = -1e8;
  status = SCS(proj_sum_largest_cone_sorted)(&t, x, n, k);
  mu_assert("sum_largest_large_scale: large input returned error", status == 0);
  mu_assert("sum_largest_large_scale: large input t mismatch",
            ABS(t - 2e8 / 3.0) < 1e-4);
  mu_assert("sum_largest_large_scale: large input x[0] mismatch",
            ABS(x[0] - 1e8 / 3.0) < 1e-4);
  mu_assert("sum_largest_large_scale: large input x[1] mismatch",
            ABS(x[1] - 1e8 / 3.0) < 1e-4);
  mu_assert("sum_largest_large_scale: large input x[2] mismatch",
            ABS(x[2] - (-1e8)) < 1e-4);

  /* Tiny scale: ensures relative stopping tolerance / scaling works */
  t = 0.0;
  x[0] = 1e-12;
  x[1] = 1e-12;
  x[2] = -1e-12;
  status = SCS(proj_sum_largest_cone_sorted)(&t, x, n, k);
  mu_assert("sum_largest_large_scale: tiny input returned error", status == 0);
  mu_assert("sum_largest_large_scale: tiny input t mismatch",
            ABS(t - 2e-12 / 3.0) < 1e-18);
  mu_assert("sum_largest_large_scale: tiny input x[0] mismatch",
            ABS(x[0] - 1e-12 / 3.0) < 1e-18);
  mu_assert("sum_largest_large_scale: tiny input x[1] mismatch",
            ABS(x[1] - 1e-12 / 3.0) < 1e-18);
  mu_assert("sum_largest_large_scale: tiny input x[2] mismatch",
            ABS(x[2] - (-1e-12)) < 1e-18);
  scs_free(x);

  /* Simultaneous s == s3 == s1 == val tie at iter 2 */
  {
    scs_float *x4 = (scs_float *)scs_calloc(4, sizeof(scs_float));
    t = -10.0;
    x4[0] = 10.0;
    x4[1] = 6.0;
    x4[2] = 4.0;
    x4[3] = 0.0;
    status = SCS(proj_sum_largest_cone_sorted)(&t, x4, 4, 2);
    mu_assert("sum_largest_large_scale: tie case returned error", status == 0);
    mu_assert("sum_largest_large_scale: tie case t != 0", ABS(t) < 1e-10);
    mu_assert("sum_largest_large_scale: tie case x[0] != 0", ABS(x4[0]) < 1e-10);
    mu_assert("sum_largest_large_scale: tie case x[1] != 0", ABS(x4[1]) < 1e-10);
    mu_assert("sum_largest_large_scale: tie case x[2] != 0", ABS(x4[2]) < 1e-10);
    mu_assert("sum_largest_large_scale: tie case x[3] != 0", ABS(x4[3]) < 1e-10);
    scs_free(x4);
  }

  /* End-to-end via SCS(proj_dual_cone) on 3x3 sum-of-2-largest cone */
  {
    ScsCone *cone = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    scs_int sl_n[] = {3};
    scs_int sl_k[] = {2};
    scs_int m = 7; /* 1 + 3*(3+1)/2 */
    scs_float v[7] = {0.0, -1e8, 0.0, 0.0, -1e8, 0.0, 1e8};
    scs_float v_orig[7];
    ScsConeWork *cw;

    cone->sl_n = sl_n;
    cone->sl_k = sl_k;
    cone->sl_size = 1;
    cw = SCS(init_cone)(cone, m);
    mu_assert("sum_largest_large_scale: init_cone failed", cw != SCS_NULL);

    memcpy(v_orig, v, sizeof(v));
    status = SCS(proj_dual_cone)(v, cw, SCS_NULL, SCS_NULL);
    mu_assert("sum_largest_large_scale: proj_dual_cone failed", status == 0);
    /* P_K(-v_orig) = v - v_orig: t = 2e8/3, diag = [1e8/3, 1e8/3, -1e8] */
    mu_assert("sum_largest_large_scale: cone proj t mismatch",
              ABS((v[0] - v_orig[0]) - 2e8 / 3.0) < 1e-3);
    mu_assert("sum_largest_large_scale: cone proj X[0] mismatch",
              ABS((v[1] - v_orig[1]) - 1e8 / 3.0) < 1e-3);
    mu_assert("sum_largest_large_scale: cone proj X[3] mismatch",
              ABS((v[4] - v_orig[4]) - 1e8 / 3.0) < 1e-3);
    mu_assert("sum_largest_large_scale: cone proj X[5] mismatch",
              ABS((v[6] - v_orig[6]) - (-1e8)) < 1e-3);

    SCS(finish_cone)(cw);
    scs_free(cone);
  }

  /* Inactive large negative eigenvalue must not hide an active violation:
   * project (t=0, X=diag(1, -1e10)) onto 2x2 sum-of-1-largest cone. */
  {
    ScsCone *cone = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    scs_int sl_n[] = {2};
    scs_int sl_k[] = {1};
    scs_int m = 4; /* 1 + 2*(2+1)/2 */
    scs_float v[4] = {0.0, -1.0, 0.0, 1e10};
    scs_float v_orig[4];
    ScsConeWork *cw;

    cone->sl_n = sl_n;
    cone->sl_k = sl_k;
    cone->sl_size = 1;
    cw = SCS(init_cone)(cone, m);
    mu_assert("sum_largest_inactive_neg: init_cone failed", cw != SCS_NULL);

    memcpy(v_orig, v, sizeof(v));
    status = SCS(proj_dual_cone)(v, cw, SCS_NULL, SCS_NULL);
    mu_assert("sum_largest_inactive_neg: proj_dual_cone failed", status == 0);
    /* P_K(0, diag(1, -1e10)) = v - v_orig = (0.5, diag(0.5, -1e10)) */
    mu_assert("sum_largest_inactive_neg: t mismatch",
              ABS((v[0] - v_orig[0]) - 0.5) < 1e-6);
    mu_assert("sum_largest_inactive_neg: X[0,0] mismatch",
              ABS((v[1] - v_orig[1]) - 0.5) < 1e-6);
    mu_assert("sum_largest_inactive_neg: X[1,1] mismatch",
              ABS((v[3] - v_orig[3]) - (-1e10)) < 1e-4);

    SCS(finish_cone)(cw);
    scs_free(cone);
  }

  /* Full solve with normalize=0: min 0.1 t s.t. t >= lambda_max(diag(1, -1e10)) */
  {
    ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
    ScsCone *cone = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
    ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
    ScsInfo info = {0};
    scs_int sl_n[] = {2};
    scs_int sl_k[] = {1};
    /* A * t + s = b -> (-t, 0, 0, 0) + s = (0, 1, 0, -1e10) => s = (t, 1, 0, -1e10) */
    scs_int Ap[] = {0, 1};
    scs_int Ai[] = {0};
    scs_float Ax[] = {-1.0};
    scs_float b[] = {0.0, 1.0, 0.0, -1e10};
    scs_float c[] = {0.1};
    scs_int exitflag;

    d->m = 4;
    d->n = 1;
    d->A = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
    d->A->m = 4;
    d->A->n = 1;
    d->A->p = Ap;
    d->A->i = Ai;
    d->A->x = Ax;
    d->b = b;
    d->c = c;
    cone->sl_n = sl_n;
    cone->sl_k = sl_k;
    cone->sl_size = 1;

    scs_set_default_settings(stgs);
    stgs->verbose = 0;
    stgs->normalize = 0;
    exitflag = scs(d, cone, stgs, sol, &info);
    mu_assert("sum_largest_inactive_neg: solve did not return SCS_SOLVED",
              exitflag == SCS_SOLVED);
    mu_assert("sum_largest_inactive_neg: wrong optimal t",
              ABS(sol->x[0] - 1.0) < 5e-3);

    SCS(free_sol)(sol);
    scs_free(d->A);
    scs_free(d);
    scs_free(cone);
    scs_free(stgs);
  }

#ifndef SFLOAT
  /* Mixed-sign active eigenvalues that cancel in S:
   * M = 5.25e11, X = diag(M + 1, -M, -2M), k = 2 => S = 1 while active_scale ~ 1e12. */
  {
    scs_float M = 5.25e11;
    scs_float t = 0.0;
    scs_float x[3];
    x[0] = M + 1.0;
    x[1] = -M;
    x[2] = -2.0 * M;
    status = SCS(proj_sum_largest_cone_sorted)(&t, x, 3, 2);
    mu_assert("sum_largest_mixed_sign_k2: proj returned error", status == 0);
    mu_assert("sum_largest_mixed_sign_k2: t mismatch",
              ABS(t - 1.0 / 3.0) < 1e-3);
    mu_assert("sum_largest_mixed_sign_k2: x[0] mismatch",
              ABS((x[0] - M) - 2.0 / 3.0) < 1e-3);
    mu_assert("sum_largest_mixed_sign_k2: x[1] mismatch",
              ABS((x[1] + M) - (-1.0 / 3.0)) < 1e-3);
    mu_assert("sum_largest_mixed_sign_k2: x[2] mismatch",
              ABS(x[2] - (-2.0 * M)) < 1e-3);
  }

  if (strstr(scs_get_lin_sys_method(), "indirect") == SCS_NULL) {
    scs_float M = 5.25e11;
    ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
    ScsCone *cone = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
    ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
    ScsInfo info = {0};
    scs_int sl_n[] = {3};
    scs_int sl_k[] = {2};
    scs_int Ap[] = {0, 1};
    scs_int Ai[] = {0};
    scs_float Ax[] = {-1.0};
    scs_float b[7];
    scs_float c[] = {0.03};
    scs_int exitflag;

    b[0] = 0.0;
    b[1] = M + 1.0;
    b[2] = 0.0;
    b[3] = 0.0;
    b[4] = -M;
    b[5] = 0.0;
    b[6] = -2.0 * M;

    d->m = 7;
    d->n = 1;
    d->A = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
    d->A->m = 7;
    d->A->n = 1;
    d->A->p = Ap;
    d->A->i = Ai;
    d->A->x = Ax;
    d->b = b;
    d->c = c;
    cone->sl_n = sl_n;
    cone->sl_k = sl_k;
    cone->sl_size = 1;

    scs_set_default_settings(stgs);
    stgs->verbose = 0;
    stgs->normalize = 0;
    exitflag = scs(d, cone, stgs, sol, &info);
    mu_assert("sum_largest_mixed_sign_k2: solve did not return SCS_SOLVED",
              exitflag == SCS_SOLVED);
    mu_assert("sum_largest_mixed_sign_k2: wrong optimal t",
              ABS(sol->x[0] - 1.0) < 1e-2);

    SCS(free_sol)(sol);
    scs_free(d->A);
    scs_free(d);
    scs_free(cone);
    scs_free(stgs);
  }
#endif

  return 0;
}

static const char *test_logdet_warmstart_after_analytic(void) {
  ScsCone *cone = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
  scs_int d_arr[] = {2};
  scs_int m = 5; /* 2 + 2*(2+1)/2 */
  ScsConeWork *cw;
  scs_float v[5];
  scs_int status;
  scs_int i;

  cone->d = d_arr;
  cone->dsize = 1;
  cw = SCS(init_cone)(cone, m);
  mu_assert("logdet_warmstart: init_cone failed", cw != SCS_NULL);

  /* Case A: Call 1 hits analytic v0 <= 0 && t0 >= 0 branch via -v */
  v[0] = -1.0;
  v[1] = 1.0;
  v[2] = -1.0;
  v[3] = 0.0;
  v[4] = -1.0;
  status = SCS(proj_dual_cone)(v, cw, SCS_NULL, SCS_NULL);
  mu_assert("logdet_warmstart: call 1 (analytic) failed", status == 0);

  /* Call 2 enters Newton interior path (previously crashed on assert(v > 0)) */
  v[0] = 1.0;
  v[1] = -1.0;
  v[2] = -1.0;
  v[3] = 0.0;
  v[4] = -1.0;
  status = SCS(proj_dual_cone)(v, cw, SCS_NULL, SCS_NULL);
  mu_assert("logdet_warmstart: call 2 after analytic failed", status == 0);
  for (i = 0; i < m; ++i) {
    mu_assert("logdet_warmstart: call 2 non-finite", isfinite(v[i]));
  }

  /* Case B: Call 1 hits v0 == 0 boundary IN_CONE branch via -v */
  SCS(reset_cone_cache)(cw);
  v[0] = -1.0;
  v[1] = 0.0;
  v[2] = -1.0;
  v[3] = 0.0;
  v[4] = -1.0;
  status = SCS(proj_dual_cone)(v, cw, SCS_NULL, SCS_NULL);
  mu_assert("logdet_warmstart: call 1 (v0 == 0 in-cone) failed", status == 0);

  v[0] = 1.0;
  v[1] = -1.0;
  v[2] = -1.0;
  v[3] = 0.0;
  v[4] = -1.0;
  status = SCS(proj_dual_cone)(v, cw, SCS_NULL, SCS_NULL);
  mu_assert("logdet_warmstart: call 2 after v0 == 0 in-cone failed",
            status == 0);
  for (i = 0; i < m; ++i) {
    mu_assert("logdet_warmstart: call 2 (v0 == 0) non-finite", isfinite(v[i]));
  }

  /* Case C: IN_NEGATIVE_DUAL_CONE fast path sets P_K(-v) = 0 so dual proj is v */
  SCS(reset_cone_cache)(cw);
  v[0] = 1.0;
  v[1] = 10.0;
  v[2] = 1.0;
  v[3] = 0.0;
  v[4] = 1.0;
  status = SCS(proj_dual_cone)(v, cw, SCS_NULL, SCS_NULL);
  mu_assert("logdet_warmstart: neg dual cone call failed", status == 0);
  mu_assert("logdet_warmstart: expected IN_NEGATIVE_DUAL_CONE",
            cw->newton_stats.iter == IN_NEGATIVE_DUAL_CONE);
  mu_assert("logdet_warmstart: neg dual cone v[0] changed",
            ABS(v[0] - 1.0) < 1e-12);
  mu_assert("logdet_warmstart: neg dual cone v[1] changed",
            ABS(v[1] - 10.0) < 1e-12);
  mu_assert("logdet_warmstart: neg dual cone v[2] changed",
            ABS(v[2] - 1.0) < 1e-12);
  mu_assert("logdet_warmstart: neg dual cone v[4] changed",
            ABS(v[4] - 1.0) < 1e-12);

  /* Subsequent call after IN_NEGATIVE_DUAL_CONE */
  v[0] = 1.0;
  v[1] = -1.0;
  v[2] = -1.0;
  v[3] = 0.0;
  v[4] = -1.0;
  status = SCS(proj_dual_cone)(v, cw, SCS_NULL, SCS_NULL);
  mu_assert("logdet_warmstart: call after neg dual cone failed", status == 0);

  SCS(finish_cone)(cw);
  scs_free(cone);
  return 0;
}

static const char *test_log_cone_ipm_neg_zero(void) {
  scs_int n = 2;
  scs_float *workspace =
      (scs_float *)scs_calloc(22 * n + 122, sizeof(scs_float));
  scs_float x0[2] = {0.0, 0.0};
  scs_float u1[4] = {0.0, 0.0, 0.0, 0.0};
  Newton_stats stats = {0};
  bool warm_start = false;
  scs_int status;
  scs_int i;

  /* Previously divided by zero in scale1, produced NaN, and hung forever */
  status = SCS(log_cone_IPM)(-10.0, -10.0, x0, u1, n, workspace, &stats, 0);
  mu_assert("log_cone_ipm_neg_zero: IPM returned error", status == 0);
  mu_assert("log_cone_ipm_neg_zero: x0 was corrupted",
            ABS(x0[0]) < 1e-12 && ABS(x0[1]) < 1e-12);
  for (i = 0; i < 4; ++i) {
    mu_assert("log_cone_ipm_neg_zero: non-finite output", isfinite(u1[i]));
  }
  mu_assert("log_cone_ipm_neg_zero: expected positive v and x",
            u1[1] > 0.0 && u1[2] > 0.0 && u1[3] > 0.0);
  {
    scs_float pri_res =
        -u1[1] * (log(u1[2] / u1[1]) + log(u1[3] / u1[1])) - u1[0];
    scs_float dualt = u1[0] - (-10.0);
    scs_float dualv = u1[1] - (-10.0);
    scs_float dual_res =
        dualt * (2.0 * log(dualt) - 2.0 - log(u1[2]) - log(u1[3])) - dualv;
    scs_float comp = u1[0] * dualt + u1[1] * dualv +
                     u1[2] * u1[2] + u1[3] * u1[3];
    mu_assert("log_cone_ipm_neg_zero: primal residual too large",
              ABS(pri_res) < 1e-5);
    mu_assert("log_cone_ipm_neg_zero: dual residual too large",
              ABS(dual_res) < 1e-5);
    mu_assert("log_cone_ipm_neg_zero: complementarity too large",
              ABS(comp) < 1e-5);
  }

  /* Also verify wrapper with (-10, -10, [0, 0]) and (0, 0, [0, 0]) */
  status = SCS(log_cone_proj_wrapper)(-10.0, -10.0, x0, u1, n, workspace,
                                      &stats, &warm_start);
  mu_assert("log_cone_ipm_neg_zero: wrapper (-10,-10,0) failed", status == 0);
  for (i = 0; i < 4; ++i) {
    mu_assert("log_cone_ipm_neg_zero: wrapper non-finite", isfinite(u1[i]));
  }
  mu_assert("log_cone_ipm_neg_zero: wrapper residuals too large",
            stats.residuals[0] < 1e-4 && stats.residuals[1] < 1e-4 &&
                ABS(stats.residuals[2]) < 1e-4);

  status = SCS(log_cone_proj_wrapper)(0.0, 0.0, x0, u1, n, workspace, &stats,
                                      &warm_start);
  mu_assert("log_cone_ipm_neg_zero: wrapper (0,0,0) failed", status == 0);
  for (i = 0; i < 4; ++i) {
    mu_assert("log_cone_ipm_neg_zero: wrapper (0,0,0) non-zero",
              ABS(u1[i]) < 1e-12);
  }

  scs_free(workspace);

  /* Regression for log_cone_IPM scale selection with z=(-10, -1000, 0, 0, 10)
   * on a 2x2 log-det cone QP: P=I, A=-I, b=0, c=-z. */
  {
    ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
    ScsCone *cone = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
    ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
    ScsInfo info = {0};
    scs_int d_arr[] = {2};
    scs_int Ap[] = {0, 1, 2, 3, 4, 5};
    scs_int Ai[] = {0, 1, 2, 3, 4};
    scs_float Ax[] = {-1.0, -1.0, -1.0, -1.0, -1.0};
    scs_int Pp[] = {0, 1, 2, 3, 4, 5};
    scs_int Pi[] = {0, 1, 2, 3, 4};
    scs_float Px[] = {1.0, 1.0, 1.0, 1.0, 1.0};
    scs_float b[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    scs_float c[5] = {10.0, 1000.0, 0.0, 0.0, -10.0};
    scs_int exitflag;

    d->m = 5;
    d->n = 5;
    d->A = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
    d->A->m = 5;
    d->A->n = 5;
    d->A->p = Ap;
    d->A->i = Ai;
    d->A->x = Ax;
    d->P = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
    d->P->m = 5;
    d->P->n = 5;
    d->P->p = Pp;
    d->P->i = Pi;
    d->P->x = Px;
    d->b = b;
    d->c = c;
    cone->d = d_arr;
    cone->dsize = 1;

    scs_set_default_settings(stgs);
    stgs->verbose = 0;
    exitflag = scs(d, cone, stgs, sol, &info);
    mu_assert("log_cone_ipm_qp: expected SCS_SOLVED", exitflag == SCS_SOLVED);

    SCS(free_sol)(sol);
    scs_free(d->A);
    scs_free(d->P);
    scs_free(d);
    scs_free(cone);
    scs_free(stgs);
  }
  return 0;
}

static const char *test_ell1_cone_proj_direct(void) {
  ScsCone *cone = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
  scs_int ell1[] = {4};
  scs_int m = 5;
  /* Project (-v) = (1.0, [-3.0, 1.0, -2.0, 0.5]) onto ell1 cone:
   * sorted abs: [3, 2, 1, 0.5], k=2 => theta = (3+2-1)/3 = 4/3,
   * P_K(-v) = (7/3, [-5/3, 0, -2/3, 0]). */
  scs_float v[5] = {-1.0, 3.0, -1.0, 2.0, -0.5};
  scs_float v_orig[5];
  ScsConeWork *cw;
  scs_int status;

  cone->ell1 = ell1;
  cone->ell1_size = 1;
  cw = SCS(init_cone)(cone, m);
  mu_assert("ell1_cone_proj_direct: init_cone failed", cw != SCS_NULL);

  memcpy(v_orig, v, sizeof(v));
  status = SCS(proj_dual_cone)(v, cw, SCS_NULL, SCS_NULL);
  mu_assert("ell1_cone_proj_direct: proj_dual_cone failed", status == 0);

  mu_assert("ell1_cone_proj_direct: t mismatch",
            ABS((v[0] - v_orig[0]) - 7.0 / 3.0) < 1e-12);
  mu_assert("ell1_cone_proj_direct: x[0] mismatch",
            ABS((v[1] - v_orig[1]) - (-5.0 / 3.0)) < 1e-12);
  mu_assert("ell1_cone_proj_direct: x[1] mismatch",
            ABS((v[2] - v_orig[2]) - 0.0) < 1e-12);
  mu_assert("ell1_cone_proj_direct: x[2] mismatch",
            ABS((v[3] - v_orig[3]) - (-2.0 / 3.0)) < 1e-12);
  mu_assert("ell1_cone_proj_direct: x[3] mismatch",
            ABS((v[4] - v_orig[4]) - 0.0) < 1e-12);

  SCS(finish_cone)(cw);
  scs_free(cone);
  return 0;
}
