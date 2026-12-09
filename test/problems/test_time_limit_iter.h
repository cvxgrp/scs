#include <stdio.h>
#include <string.h>

#include "glbopts.h"
#include "minunit.h"
#include "problem_utils.h"
#include "scs.h"
#include "util.h"

/*
 * SCS tests time_limit_secs after every iteration (past_time_limit in
 * src/scs.c), not only at its convergence checks every CONVERGED_INTERVAL
 * iterations, so a solve stops within about an iteration of its limit. Before
 * the change a time-limited solve could run up to 25 more iterations past
 * its limit (26 after a rejected AA step); on the large problems of the
 * benchmark that was up to minutes.
 *
 * test_time_limit_between_checks times an unlimited solve that cannot
 * converge (all tolerances 0), then solves it again under limits spread
 * across that time and records the iteration each stopped at. Only the
 * test after every iteration can stop a solve away from a check: with the
 * test only in the check, every stop is at a multiple of CONVERGED_INTERVAL,
 * or one iteration later when the AA safeguard rejected that iteration's
 * step. The test fails only if at least TLI_MIN_INSIDE stops fell inside the
 * run and none of them was away from a check. With the change, a stop lands
 * on a check's iteration or the one after it (which tli_at_check counts as
 * at a check) in proportion to their time: two iterations of every 25, plus
 * the check's residuals and any scale update's refactorization, which come
 * after the cone timer's reading and so stop the solve at the next
 * iteration. On an Apple M4 that was 17 to 23% of stops (QDLDL and CG, idle
 * and under heavy load); even at 30%, the chance that TLI_MIN_INSIDE (12)
 * stops all land there is below 1e-6, and with the usual 20 or more below
 * 1e-10. The limits aim between checks (limit j at (j - 1/2) / TLI_LIMITS of
 * the run, about iterations 4, 12 and 21 modulo 25 in turn), so a steady runner
 * does not favour the checks either. Too few stops inside (a runner so slow
 * or so noisy that the limits fall outside the run) skips the test with a
 * message rather than failing it, and so does a build with NO_TIMER (no
 * clock) or with CONVERGED_INTERVAL 1 (VERBOSITY > 0: every iteration is a
 * check).
 *
 * test_time_limit_csv_rows: at a stop away from a check, the CSV log
 * (log_csv_filename) has one row per iteration, iterations 0 to info.iter,
 * as at a check or max_iters: the stop comes before the in-loop log, and the
 * final log writes the stop's iteration once.
 *
 * test_time_limit_unreached_same_iterates: a limit that is set but not
 * reached changes nothing: the solve gives the same iterations, status and
 * x, y, s, bit for bit, as with no limit. Two workspaces are compared, so,
 * as in test_csv_log, only in builds without USE_LAPACK (whose BLAS rounding
 * SCS does not control) and with QDLDL or SCS's own CPU CG; skipped
 * otherwise with the reason printed.
 */

#define TLI_N (20)           /* variables; the problem has 4n rows */
#define TLI_ITERS (5000)     /* iterations of each solve */
#define TLI_LIMITS (24)      /* limits swept across the unlimited solve */
#define TLI_MIN_INSIDE (12)  /* stops inside the run needed to judge */
#define TLI_CSV_ITERS (1500) /* iterations of each logged solve */
#define TLI_CSV_LIMITS (12)  /* limits swept across the logged solve */
#define TLI_CSV_FILE "test_time_limit_csv_rows.csv"

/* A fixed random SOCP that is primal and dual feasible (zero, linear and
 * second-order cone rows), as in test/random_socp_prob.c. */
static void tli_problem(ScsData **d, ScsCone **k, ScsSolution **opt) {
  scs_int n = TLI_N, m = 4 * n, col_nnz = 5, q_rows, j;
  *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
  *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
  *opt = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
  (*k)->z = m / 10;
  (*k)->l = 3 * m / 10;
  q_rows = m - (*k)->z - (*k)->l;
  (*k)->qsize = q_rows / 6;
  (*k)->q = (scs_int *)scs_calloc((*k)->qsize, sizeof(scs_int));
  for (j = 0; j < (*k)->qsize; ++j) {
    (*k)->q[j] = 6;
  }
  (*k)->q[(*k)->qsize - 1] += q_rows - 6 * (*k)->qsize;
  (*d)->m = m;
  (*d)->n = n;
  gen_random_prob_data(n * col_nnz, col_nnz, *d, *k, *opt, 1234);
}

/* frees a solution's arrays (the struct is the caller's) */
static void tli_free_arrays(ScsSolution *sol) {
  scs_free(sol->x);
  scs_free(sol->y);
  scs_free(sol->s);
  sol->x = sol->y = sol->s = SCS_NULL;
}

static void tli_free(ScsData *d, ScsCone *k, ScsSolution *opt) {
  SCS(free_data)(d);
  SCS(free_cone)(k);
  SCS(free_sol)(opt);
}

/* settings for a solve of iters iterations that cannot stop sooner, except
 * at its time limit */
static void tli_settings(ScsSettings *stgs, scs_int iters, scs_float limit) {
  scs_set_default_settings(stgs);
  stgs->eps_abs = 0.;
  stgs->eps_rel = 0.;
  stgs->eps_infeas = 0.;
  stgs->max_iters = iters;
  stgs->time_limit_secs = limit;
  stgs->verbose = 0;
}

/* whether a solve stopped at its time limit before its last iteration */
static scs_int tli_stopped_inside(const ScsInfo *info, scs_int iters) {
  return strstr(info->status, "time_limit_secs") != SCS_NULL &&
         info->iter < iters - 1;
}

/* whether a stop at iteration iter could have come without the test between
 * checks: a multiple of CONVERGED_INTERVAL, or one later (the check waited
 * for the safeguard, or the limit passed during the check's own work) */
static scs_int tli_at_check(scs_int iter) {
  return iter % CONVERGED_INTERVAL <= 1;
}

static const char *test_time_limit_between_checks(void) {
  ScsData *d;
  ScsCone *k;
  ScsSolution *opt, sol = {0};
  ScsSettings stgs;
  ScsInfo info = {0};
  scs_float run_ms;
  scs_int j, inside = 0, between = 0;

  if (CONVERGED_INTERVAL <= 2) {
    scs_printf("test_time_limit_between_checks: skipped, every iteration "
               "is a check (CONVERGED_INTERVAL %li)\n",
               (long)CONVERGED_INTERVAL);
    return mu_skipped;
  }
  tli_problem(&d, &k, &opt);
  tli_settings(&stgs, TLI_ITERS, 0.);
  scs(d, k, &stgs, &sol, &info);
  run_ms = info.solve_time;
  if (!(run_ms > 0) || info.iter != TLI_ITERS) {
    scs_printf("test_time_limit_between_checks: skipped, the unlimited "
               "solve took %g ms for %li iterations (no clock?)\n",
               (double)run_ms, (long)info.iter);
    tli_free_arrays(&sol);
    tli_free(d, k, opt);
    return mu_skipped;
  }
  for (j = 1; j <= TLI_LIMITS; ++j) {
    tli_settings(&stgs, TLI_ITERS, run_ms * (j - 0.5) / TLI_LIMITS / 1e3);
    scs(d, k, &stgs, &sol, &info);
    if (tli_stopped_inside(&info, TLI_ITERS)) {
      inside++;
      between += !tli_at_check(info.iter);
    }
  }
  tli_free_arrays(&sol);
  tli_free(d, k, opt);
  scs_printf("test_time_limit_between_checks: unlimited solve %.3g ms; %li "
             "of %li limits stopped inside it, %li of them away from a "
             "check\n",
             (double)run_ms, (long)inside, (long)TLI_LIMITS, (long)between);
  if (inside < TLI_MIN_INSIDE) {
    scs_printf("test_time_limit_between_checks: skipped, too few stops "
               "inside the run to judge (need %li)\n",
               (long)TLI_MIN_INSIDE);
    return mu_skipped;
  }
  mu_assert("test_time_limit_between_checks: every time-limited stop was at "
            "a convergence check",
            between > 0);
  return 0;
}

static const char *test_time_limit_csv_rows(void) {
#if NO_READ_WRITE > 0
  return mu_skipped; /* logging is compiled out */
#else
  ScsData *d;
  ScsCone *k;
  ScsSolution *opt, sol = {0};
  ScsSettings stgs;
  ScsInfo info = {0};
  scs_float run_ms;
  scs_int j, between = 0;
  long rows;
  int ch;
  FILE *f;
  const char *fail = 0;

  if (CONVERGED_INTERVAL <= 2) {
    scs_printf("test_time_limit_csv_rows: skipped, every iteration is a "
               "check (CONVERGED_INTERVAL %li)\n",
               (long)CONVERGED_INTERVAL);
    return mu_skipped;
  }
  tli_problem(&d, &k, &opt);
  tli_settings(&stgs, TLI_CSV_ITERS, 0.);
  stgs.log_csv_filename = TLI_CSV_FILE;
  scs(d, k, &stgs, &sol, &info);
  run_ms = info.solve_time;
  for (j = 1; run_ms > 0 && j <= TLI_CSV_LIMITS && !fail; ++j) {
    tli_settings(&stgs, TLI_CSV_ITERS,
                 run_ms * j / (TLI_CSV_LIMITS + 1.) / 1e3);
    stgs.log_csv_filename = TLI_CSV_FILE;
    scs(d, k, &stgs, &sol, &info);
    if (!tli_stopped_inside(&info, TLI_CSV_ITERS) || tli_at_check(info.iter)) {
      continue;
    }
    between++;
    /* lines after the header */
    f = fopen(TLI_CSV_FILE, "r");
    if (!f) {
      fail = "test_time_limit_csv_rows: could not read the CSV log";
      break;
    }
    rows = -1;
    while ((ch = fgetc(f)) != EOF) {
      rows += (ch == '\n');
    }
    fclose(f);
    if (rows != info.iter + 1) {
      scs_printf("test_time_limit_csv_rows: stop at iteration %li, %li "
                 "rows in the log (expected %li)\n",
                 (long)info.iter, rows, (long)info.iter + 1);
      fail = "test_time_limit_csv_rows: wrong number of rows in the CSV "
             "log at a stop away from a check";
    }
  }
  remove(TLI_CSV_FILE);
  tli_free_arrays(&sol);
  tli_free(d, k, opt);
  if (fail) {
    return fail;
  }
  if (!between) {
    scs_printf("test_time_limit_csv_rows: skipped, no stop fell away from a "
               "check (logged solve %g ms)\n",
               (double)run_ms);
    return mu_skipped;
  }
  scs_printf("test_time_limit_csv_rows: %li stops away from a check, rows "
             "as expected\n",
             (long)between);
  return 0;
#endif
}

static const char *test_time_limit_unreached_same_iterates(void) {
  ScsData *d;
  ScsCone *k;
  ScsSolution *opt, sol0 = {0}, sol1 = {0};
  ScsSettings stgs;
  ScsInfo info0 = {0}, info1 = {0};
  scs_int status0, status1, i, same;
  const char *method = scs_get_lin_sys_method();
#ifdef USE_LAPACK
  scs_printf("test_time_limit_unreached_same_iterates: skipped with "
             "USE_LAPACK, whose BLAS rounding SCS does not control (see "
             "test_csv_log)\n");
  return mu_skipped;
#endif
  if (!strstr(method, "sparse-indirect-scs") && !strstr(method, "qdldl")) {
    scs_printf("test_time_limit_unreached_same_iterates: skipped with %s, "
               "whose library does not promise the same bits from one solve "
               "to the next\n",
               method);
    return mu_skipped;
  }
  tli_problem(&d, &k, &opt);
  tli_settings(&stgs, 600, 0.);
  status0 = scs(d, k, &stgs, &sol0, &info0);
  tli_settings(&stgs, 600, 1e6);
  status1 = scs(d, k, &stgs, &sol1, &info1);
  same = status0 == status1 && info0.iter == info1.iter &&
         info0.scale_updates == info1.scale_updates;
  for (i = 0; same && i < d->n; ++i) {
    same = memcmp(&sol0.x[i], &sol1.x[i], sizeof(scs_float)) == 0;
  }
  for (i = 0; same && i < d->m; ++i) {
    same = memcmp(&sol0.y[i], &sol1.y[i], sizeof(scs_float)) == 0 &&
           memcmp(&sol0.s[i], &sol1.s[i], sizeof(scs_float)) == 0;
  }
  tli_free_arrays(&sol0);
  tli_free_arrays(&sol1);
  tli_free(d, k, opt);
  mu_assert("test_time_limit_unreached_same_iterates: a time limit that was "
            "not reached changed the solve",
            same);
  return 0;
}
