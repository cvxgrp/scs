#include <math.h>
#include <string.h>

#include "aa.h"
#include "glbopts.h"
#include "linalg.h"
#include "minunit.h"
#include "scs.h"
#include "scs_work.h"
#include "util.h"

/*
 * Tests for SCS(norm_inf) and SCS(norm_inf_diff) NaN propagation across both
 * short (<= 16) and long (> 16) vectors, plus edge cases.
 */
static const char *test_norm_inf_nan(void) {
  scs_float a[32], b[32];
  scs_int i;
  for (i = 0; i < 32; ++i) {
    a[i] = (scs_float)(i - 10);
    b[i] = (scs_float)(i - 10);
  }
  b[20] += (scs_float)4.5;

  mu_assert("norm_inf: empty vector should return 0",
            SCS(norm_inf)(a, 0) == 0.0);
  mu_assert("norm_inf_diff: empty vector should return 0",
            SCS(norm_inf_diff)(a, b, 0) == 0.0);
  mu_assert("norm_inf: short finite mismatch",
            ABS(SCS(norm_inf)(a, 4) - (scs_float)10.0) < 1e-6);
  mu_assert("norm_inf: long finite mismatch",
            ABS(SCS(norm_inf)(a, 32) - (scs_float)21.0) < 1e-6);
  mu_assert("norm_inf_diff: long finite mismatch",
            ABS(SCS(norm_inf_diff)(a, b, 32) - (scs_float)4.5) < 1e-6);

  /* NaN at start, middle (> 16), end, and all-NaN */
  a[0] = NAN;
  mu_assert("norm_inf: short leading NaN dropped",
            isnan(SCS(norm_inf)(a, 4)));
  mu_assert("norm_inf: long leading NaN dropped",
            isnan(SCS(norm_inf)(a, 32)));
  mu_assert("norm_inf_diff: leading NaN in a dropped",
            isnan(SCS(norm_inf_diff)(a, b, 32)));

  a[0] = -10.0;
  a[18] = NAN;
  mu_assert("norm_inf: middle NaN (>16) dropped",
            isnan(SCS(norm_inf)(a, 32)));
  mu_assert("norm_inf_diff: middle NaN in a dropped",
            isnan(SCS(norm_inf_diff)(a, b, 32)));

  a[18] = 8.0;
  a[31] = NAN;
  mu_assert("norm_inf: trailing NaN dropped",
            isnan(SCS(norm_inf)(a, 32)));

  b[19] = NAN;
  a[31] = 21.0;
  mu_assert("norm_inf_diff: middle NaN in b dropped",
            isnan(SCS(norm_inf_diff)(a, b, 32)));

  for (i = 0; i < 32; ++i) {
    a[i] = NAN;
  }
  mu_assert("norm_inf: all-NaN vector should return NaN",
            isnan(SCS(norm_inf)(a, 32)));

  return 0;
}

/*
 * Tests Type-I AA reject attribution when gesv fails on singular S'Y, and
 * verifies that update_work resets AA history across scs_solve / scs_update.
 */
static const char *test_aa_reject_and_reset(void) {
#ifdef USE_LAPACK
  {
    /* Degenerate Type-I step: s = [1, 0], y = [0, 0], r = 0 -> rank = 1 from
     * geqp3(S), W = [0] -> gesv returns info = 1 -> n_reject_lapack == 1. */
    AaWork *a = aa_init(2, 2, 1, 1, 0.0, 1.0, 1e6, 1e6, 5, 0);
    AaStats stats;
    aa_float x0[2] = {0.0, 0.0}, f0[2] = {0.0, 0.0};
    aa_float x1[2] = {1.0, 0.0}, f1[2] = {1.0, 0.0};
    aa_float ret;
    mu_assert("aa_reject: aa_init failed", a != SCS_NULL);
    aa_apply(f0, x0, a);
    ret = aa_apply(f1, x1, a);
    stats = aa_get_stats(a);
    mu_assert("aa_reject: expected negative return on failed gesv", ret < 0);
    mu_assert("aa_reject: expected n_reject_lapack == 1",
              stats.n_reject_lapack == 1);
    mu_assert("aa_reject: expected n_reject_weight_cap == 0",
              stats.n_reject_weight_cap == 0);
    aa_finish(a);
  }
#endif

  /* Verify update_work calls aa_reset between solves on the same workspace. */
  {
    ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
    ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
    ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
    ScsInfo info = {0};
    ScsWork *w;
    scs_float Ax[] = {-1.0, 0.0, 0.0, -1.0};
    scs_int Ai[] = {0, 1, 0, 1};
    scs_int Ap[] = {0, 2, 4};
    scs_float b[] = {-2.0, -3.0};
    scs_float c[] = {1.0, 2.0};
    scs_float b2[] = {-4.0, -5.0};
    const char *fail = 0;

    d->m = 2;
    d->n = 2;
    d->b = b;
    d->c = c;
    d->A = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
    d->A->m = 2;
    d->A->n = 2;
    d->A->x = Ax;
    d->A->i = Ai;
    d->A->p = Ap;
    k->l = 2;

    scs_set_default_settings(stgs);
    stgs->verbose = 0;
    stgs->eps_abs = 1e-12;
    stgs->eps_rel = 1e-12;
    stgs->acceleration_lookback = 5;
    stgs->acceleration_interval = 1;
    stgs->max_iters = 10;

    w = scs_init(d, k, stgs);
    mu_assert("aa_reset: scs_init failed", w != SCS_NULL);
    scs_solve(w, sol, &info, 0);

    stgs->max_iters = 3;
    if (scs_update_settings(w, stgs) != 0) {
      fail = "aa_reset: scs_update_settings failed";
    } else {
      scs_update(w, b2, SCS_NULL);
      scs_solve(w, sol, &info, 0);
      if (info.accepted_accel_steps != 0 || info.rejected_accel_steps != 0) {
        fail = "aa_reset: AA fired before min_len on second solve";
      }
#ifdef USE_LAPACK
      if (!fail && w->accel && aa_get_stats(w->accel).iter != 1) {
        fail = "aa_reset: AA iter counter was not reset by update_work";
      }
#endif
    }

    scs_finish(w);
    SCS(free_sol)(sol);
    scs_free(d->A);
    scs_free(k);
    scs_free(stgs);
    scs_free(d);
    if (fail) {
      return fail;
    }
  }
  return 0;
}

/*
 * Tests certificate tightening guards:
 * 1) A == 0 unbounded LP must still certify SCS_UNBOUNDED (no /_DIV_EPS_TOL).
 * 2) Strictly convex QP with tiny P and large c must NOT falsely certify
 *    SCS_UNBOUNDED.
 */
static const char *test_cert_zero_a_and_large_c(void) {
  /* 1) Empty A (nm_a_orig == 0), unbounded LP: min -x */
  {
    ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
    ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
    ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
    ScsInfo info = {0};
    scs_float Ax[] = {0.0};
    scs_int Ai[] = {0};
    scs_int Ap[] = {0, 0};
    scs_float b[] = {0.0};
    scs_float c[] = {-1.0};
    scs_int exitflag;

    d->m = 1;
    d->n = 1;
    d->b = b;
    d->c = c;
    d->A = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
    d->A->m = 1;
    d->A->n = 1;
    d->A->x = Ax;
    d->A->i = Ai;
    d->A->p = Ap;
    k->l = 1;

    scs_set_default_settings(stgs);
    stgs->verbose = 0;
    exitflag = scs(d, k, stgs, sol, &info);

    SCS(free_sol)(sol);
    scs_free(d->A);
    scs_free(k);
    scs_free(stgs);
    scs_free(d);
    mu_assert("cert_zero_a: expected SCS_UNBOUNDED for A=0, c=-1",
              exitflag == SCS_UNBOUNDED);
  }

  /* 2) Bounded strictly convex QP with tiny P=1e-12 and large c=-1e4:
   * min 0.5 * 1e-12 * x^2 - 1e4 * x s.t. x >= 0.
   * res_unbdd_p = ||Px|| / (-c'x) = 1e-16 < eps_infeas, which falsely
   * triggered SCS_UNBOUNDED before tightening res_unbdd_p by ||c||/||P||. */
  {
    ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
    ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
    ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
    ScsInfo info = {0};
    scs_float Ax[] = {-1.0};
    scs_int Ai[] = {0};
    scs_int Ap[] = {0, 1};
    scs_float Px[] = {1e-12};
    scs_int Pi[] = {0};
    scs_int Pp[] = {0, 1};
    scs_float b[] = {0.0};
    scs_float c[] = {-1e4};
    scs_int exitflag;

    d->m = 1;
    d->n = 1;
    d->b = b;
    d->c = c;
    d->A = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
    d->A->m = 1;
    d->A->n = 1;
    d->A->x = Ax;
    d->A->i = Ai;
    d->A->p = Ap;
    d->P = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
    d->P->m = 1;
    d->P->n = 1;
    d->P->x = Px;
    d->P->i = Pi;
    d->P->p = Pp;
    k->l = 1;

    scs_set_default_settings(stgs);
    stgs->verbose = 0;
    stgs->max_iters = 50;
    exitflag = scs(d, k, stgs, sol, &info);

    SCS(free_sol)(sol);
    scs_free(d->A);
    scs_free(d->P);
    scs_free(k);
    scs_free(stgs);
    scs_free(d);
    mu_assert("cert_large_c: bounded QP falsely certified SCS_UNBOUNDED",
              exitflag != SCS_UNBOUNDED);
  }

#ifndef SFLOAT
  /* 3) Bounded QP with A = 0, fixed slack s = b = (1, 1), P = diag(1, 1e-8),
   * c = (0, -1): unique minimizer is (0, 1e8). Even with A = 0, res_unbdd_a
   * measures Ax + s, so slack still matters and tighten_unbdd keeps the
   * double-precision direct solver from misclassifying as SCS_UNBOUNDED. */
  if (strstr(scs_get_lin_sys_method(), "indirect") == SCS_NULL) {
    ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
    ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
    ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
    ScsInfo info = {0};
    scs_float Ax[] = {0.0};
    scs_int Ai[] = {0};
    scs_int Ap[] = {0, 0, 0};
    scs_float Px[] = {1.0, (scs_float)1e-8};
    scs_int Pi[] = {0, 1};
    scs_int Pp[] = {0, 1, 2};
    scs_float b[] = {1.0, 1.0};
    scs_float c[] = {0.0, -1.0};
    scs_int exitflag;

    d->m = 2;
    d->n = 2;
    d->b = b;
    d->c = c;
    d->A = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
    d->A->m = 2;
    d->A->n = 2;
    d->A->x = Ax;
    d->A->i = Ai;
    d->A->p = Ap;
    d->P = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
    d->P->m = 2;
    d->P->n = 2;
    d->P->x = Px;
    d->P->i = Pi;
    d->P->p = Pp;
    k->l = 2;

    scs_set_default_settings(stgs);
    stgs->verbose = 0;
    exitflag = scs(d, k, stgs, sol, &info);

    mu_assert("cert_zero_a_bounded_qp: expected SCS_SOLVED",
              exitflag == SCS_SOLVED);
    mu_assert("cert_zero_a_bounded_qp: wrong x[0]", ABS(sol->x[0]) < 1e-3);
    mu_assert("cert_zero_a_bounded_qp: wrong x[1]",
              ABS(sol->x[1] - 1e8) < 1e4);

    SCS(free_sol)(sol);
    scs_free(d->A);
    scs_free(d->P);
    scs_free(k);
    scs_free(stgs);
    scs_free(d);
  }
#endif
  return 0;
}

/*
 * Tests root_plus_from_coeffs overflow guard on a large unnormalized LP where
 * b*b overflows without coefficient scaling (1e20^2 > FLT_MAX in SFLOAT,
 * 1e160^2 > DBL_MAX in double).
 */
static const char *test_root_plus_large_unnormalized(void) {
  ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
  ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
  ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
  ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
  ScsInfo info = {0};
  scs_float Ax[] = {-1.0};
  scs_int Ai[] = {0};
  scs_int Ap[] = {0, 1};
#ifdef SFLOAT
  scs_float big_rhs = 1e10f;
#else
  scs_float big_rhs = 1e80;
#endif
  scs_float b[] = {-big_rhs};
  scs_float c[] = {big_rhs};
  scs_int exitflag;

  d->m = 1;
  d->n = 1;
  d->b = b;
  d->c = c;
  d->A = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
  d->A->m = 1;
  d->A->n = 1;
  d->A->x = Ax;
  d->A->i = Ai;
  d->A->p = Ap;
  k->l = 1;

  scs_set_default_settings(stgs);
  stgs->normalize = 0;
  stgs->max_iters = 5;
  stgs->verbose = 0;

  exitflag = scs(d, k, stgs, sol, &info);

  SCS(free_sol)(sol);
  scs_free(d->A);
  scs_free(k);
  scs_free(stgs);
  scs_free(d);
  mu_assert("root_plus_large: expected non-failed exit on large unnormalized LP",
            exitflag != SCS_FAILED);
  return 0;
}

/*
 * Tests scs_update(NULL) guard and comp_slack consistency with returned
 * (tau-scaled) sol->s and sol->y across solved, solved_inaccurate, infeasible,
 * and unbounded outcomes.
 */
static const char *test_api_guards_and_comp_slack(void) {
  mu_assert("scs_update(NULL) should return -1",
            scs_update(SCS_NULL, SCS_NULL, SCS_NULL) == -1);

  /* Solved & solved_inaccurate: comp_slack must equal |s'y| of returned sol */
  {
    ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
    ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
    ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
    ScsInfo info = {0};
    scs_float Ax[] = {-1.0};
    scs_int Ai[] = {0};
    scs_int Ap[] = {0, 1};
    scs_float b[] = {-100.0};
    scs_float c[] = {1.0};
    scs_int exitflag;
    scs_float sty;

    d->m = 1;
    d->n = 1;
    d->b = b;
    d->c = c;
    d->A = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
    d->A->m = 1;
    d->A->n = 1;
    d->A->x = Ax;
    d->A->i = Ai;
    d->A->p = Ap;
    k->l = 1;

    scs_set_default_settings(stgs);
    stgs->verbose = 0;
    stgs->max_iters = 2;
    exitflag = scs(d, k, stgs, sol, &info);
    mu_assert("comp_slack: expected SCS_SOLVED_INACCURATE",
              exitflag == SCS_SOLVED_INACCURATE);
    sty = ABS(SCS(dot)(sol->s, sol->y, d->m));
    mu_assert("comp_slack: inaccurate mismatch with returned |s'y|",
              ABS(info.comp_slack - sty) <=
                  VERIFY_TOL(1e-12, 1e-5) * MAX((scs_float)1.0, info.comp_slack));

    stgs->max_iters = MAX_ITERS;
    exitflag = scs(d, k, stgs, sol, &info);
    mu_assert("comp_slack: expected SCS_SOLVED", exitflag == SCS_SOLVED);
    sty = ABS(SCS(dot)(sol->s, sol->y, d->m));
    mu_assert("comp_slack: solved mismatch with returned |s'y|",
              ABS(info.comp_slack - sty) <=
                  VERIFY_TOL(1e-12, 1e-5) * MAX((scs_float)1.0, info.comp_slack));

    SCS(free_sol)(sol);
    scs_free(d->A);
    scs_free(k);
    scs_free(stgs);
    scs_free(d);
  }

  /* Infeasible & unbounded: comp_slack must be NaN */
  {
    ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
    ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
    ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
    ScsInfo info = {0};
    scs_float Ax[] = {-1.0, 1.0};
    scs_int Ai[] = {0, 1};
    scs_int Ap[] = {0, 2};
    scs_float b[] = {-1.0, 0.0};
    scs_float c[] = {1.0};
    scs_int exitflag;

    d->m = 2;
    d->n = 1;
    d->b = b;
    d->c = c;
    d->A = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
    d->A->m = 2;
    d->A->n = 1;
    d->A->x = Ax;
    d->A->i = Ai;
    d->A->p = Ap;
    k->l = 2;

    scs_set_default_settings(stgs);
    stgs->verbose = 0;
    exitflag = scs(d, k, stgs, sol, &info);
    mu_assert("comp_slack: expected SCS_INFEASIBLE",
              exitflag == SCS_INFEASIBLE);
    mu_assert("comp_slack: expected NaN for SCS_INFEASIBLE",
              isnan(info.comp_slack));

    SCS(free_sol)(sol);
    scs_free(d->A);
    scs_free(k);
    scs_free(stgs);
    scs_free(d);
  }

  {
    ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
    ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
    ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
    ScsInfo info = {0};
    scs_float Ax[] = {-1.0};
    scs_int Ai[] = {0};
    scs_int Ap[] = {0, 1};
    scs_float b[] = {0.0};
    scs_float c[] = {-1.0};
    scs_int exitflag;

    d->m = 1;
    d->n = 1;
    d->b = b;
    d->c = c;
    d->A = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
    d->A->m = 1;
    d->A->n = 1;
    d->A->x = Ax;
    d->A->i = Ai;
    d->A->p = Ap;
    k->l = 1;

    scs_set_default_settings(stgs);
    stgs->verbose = 0;
    exitflag = scs(d, k, stgs, sol, &info);
    mu_assert("comp_slack: expected SCS_UNBOUNDED",
              exitflag == SCS_UNBOUNDED);
    mu_assert("comp_slack: expected NaN for SCS_UNBOUNDED",
              isnan(info.comp_slack));

    SCS(free_sol)(sol);
    scs_free(d->A);
    scs_free(k);
    scs_free(stgs);
    scs_free(d);
  }

  return 0;
}
