#include <math.h>
#include <signal.h>

#include "aa.h"
#include "ctrlc.h"
#include "glbopts.h"
#include "linalg.h"
#include "minunit.h"
#include "problem_utils.h"
#include "scs.h"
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
 * Type-I AA reject attribution: a failed LAPACK solve after geqp3 (here gesv
 * on a singular S'Y) is counted in n_reject_lapack, not n_reject_weight_cap.
 */
static const char *test_aa_reject_lapack(void) {
#ifdef USE_LAPACK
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
  aa_finish(a);
  mu_assert("aa_reject: expected negative return on failed gesv", ret < 0);
  mu_assert("aa_reject: expected n_reject_lapack == 1",
            stats.n_reject_lapack == 1);
  mu_assert("aa_reject: expected n_reject_weight_cap == 0",
            stats.n_reject_weight_cap == 0);
#endif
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

/*
 * scs() and scs_solve() given a NULL sol, info or work: they return SCS_FAILED
 * and report the failure in whichever of sol and info they did get. scs() used
 * to read the status from info, so it crashed on a NULL info, and with a NULL
 * sol it returned whatever status info held before the call (here SCS_SOLVED).
 */
static const char *test_api_null_outputs(void) {
  ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
  ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
  ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
  ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
  ScsInfo info = {0};
  ScsMatrix A = {0};
  scs_float Ax[] = {-1.0};
  scs_int Ai[] = {0};
  scs_int Ap[] = {0, 1};
  scs_float b[] = {-1.0};
  scs_float c[] = {1.0};

  A.m = 1;
  A.n = 1;
  A.x = Ax;
  A.i = Ai;
  A.p = Ap;
  d->m = 1;
  d->n = 1;
  d->A = &A;
  d->b = b;
  d->c = c;
  k->l = 1;
  scs_set_default_settings(stgs);
  stgs->verbose = 0;

  mu_assert("api_null_outputs: the problem itself should solve",
            scs(d, k, stgs, sol, &info) == SCS_SOLVED);

  mu_assert("api_null_outputs: scs with NULL info should fail",
            scs(d, k, stgs, sol, SCS_NULL) == SCS_FAILED);
  mu_assert("api_null_outputs: sol is not NaN after NULL info",
            isnan(sol->x[0]) && isnan(sol->y[0]) && isnan(sol->s[0]));

  info.status_val = SCS_SOLVED;
  mu_assert("api_null_outputs: scs with NULL sol should fail",
            scs(d, k, stgs, SCS_NULL, &info) == SCS_FAILED);
  mu_assert("api_null_outputs: info does not report the NULL sol",
            info.status_val == SCS_FAILED);

  mu_assert("api_null_outputs: scs with NULL sol and info should fail",
            scs(d, k, stgs, SCS_NULL, SCS_NULL) == SCS_FAILED);

  info.status_val = SCS_SOLVED;
  mu_assert("api_null_outputs: scs_solve with NULL work should fail",
            scs_solve(SCS_NULL, sol, &info, 0) == SCS_FAILED);
  mu_assert("api_null_outputs: info does not report the NULL work",
            info.status_val == SCS_FAILED);

  SCS(free_sol)(sol);
  scs_free(k);
  scs_free(d);
  scs_free(stgs);
  return 0;
}

/*
 * A call to scs() that fails at setup leaves the ctrl-c handler of a solve
 * running in another thread in place. The handler is shared by the process and
 * counted (ctrlc.c): the failing call used to end a listener it had never
 * started, which removed the other solve's, and ctrl-c then killed the process
 * instead of stopping that solve. The running solve is played by a listener
 * started here. SIGINT is ignored underneath, so that without the handler the
 * test fails rather than being killed. (Not on Windows, where SCS does not
 * use signals, nor without ctrl-c support.)
 */
static const char *test_failed_setup_keeps_listener(void) {
#if CTRLC > 0 && !defined(_WIN32)
  ScsInfo info = {0};
  ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
  scs_int exitflag, before, after;
  void (*old_handler)(int) = signal(SIGINT, SIG_IGN);

  scs_start_interrupt_listener();
  before = scs_is_interrupted();
  /* fails in every build, also those without validation */
  exitflag = scs(SCS_NULL, SCS_NULL, SCS_NULL, sol, &info);
  raise(SIGINT);
  after = scs_is_interrupted();
  scs_end_interrupt_listener();
  signal(SIGINT, old_handler);
  SCS(free_sol)(sol);

  mu_assert("failed_setup_keeps_listener: scs with NULL data should fail",
            exitflag == SCS_FAILED && info.status_val == SCS_FAILED);
  mu_assert("failed_setup_keeps_listener: interrupted before ctrl-c", !before);
  mu_assert("failed_setup_keeps_listener: the failed call removed the "
            "handler of the running solve",
            after);
  return 0;
#else
  return mu_skipped;
#endif
}
