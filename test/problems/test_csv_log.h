#include "glbopts.h"
#include "minunit.h"
#include "problem_utils.h"
#include "scs.h"
#include "util.h"
#include <stdio.h>
#include <string.h>

/*
 * Logging to CSV (log_csv_filename) recomputes SCS's residuals every
 * iteration, to log them, and must not change the iterates: the algorithm
 * reads only the residuals computed at its convergence checks and at the end
 * of a solve. Before #563 SCS set each iteration's CG tolerance
 * (project_lin_sys in src/scs.c) from the residuals as they stood, so with
 * logging from the previous iteration's instead of the last check's. On the
 * instance below, with CG on Apple silicon, both logged solves ended at other
 * x, y and s than the unlogged ones (at the time, in single precision, after
 * 250 and 25 iterations instead of 325 and 150). Now the check saves the size
 * the tolerance is set from (set_cg_tol_res), as it saves the tol of the
 * per-iteration refinement (set_refine_tol).
 *
 * test_csv_log solves a random SOCP (zero, linear and second-order cone
 * rows), with Anderson acceleration and adaptive scale on (the defaults),
 * with and without logging, twice on each workspace: a cold solve, then
 * another cold solve after scs_update changes b, whose first iteration runs
 * before that solve's first check (its CG tolerance comes from the residuals
 * the first solve ended with). It requires the same iterations, status, scale
 * updates and solution, bit for bit. On a difference it prints, for each
 * solve that differs, both workspaces' counts and the first entry of x, y or
 * s whose bits differ, with both values (csv_log_differs).
 *
 * Bit for bit needs solves that give the same bits whenever they compute with
 * the same values, in whichever workspace, and the two workspaces' arrays sit
 * at different addresses (logging copies the file name, one more
 * allocation). So the test runs only where SCS does all of that arithmetic
 * itself: without USE_LAPACK, with SCS's own linear solvers, CG and QDLDL.
 * There every operation on the iterates is SCS's own loops, which give the
 * same bits for the same values by C's rules for floating point (no
 * reordering of sums without -ffast-math; the compiled code was not checked),
 * and there is no Anderson acceleration (aa.c is compiled to stubs) and no
 * eigCG deflation. With the CG tolerance of before #563 put back, the test
 * fails there with CG, in double and single precision.
 *
 * With USE_LAPACK, the default with make and with CMake, the test is skipped
 * (when this was written, only build.yml's USE_LAPACK=0 jobs ran it in CI; no
 * CMake job turned LAPACK off). There Anderson acceleration runs in the BLAS
 * and LAPACK in every precision, and in double precision so do SCS's vector
 * operations (src/linalg.c) and CG's eigCG deflation, and SCS does not
 * control how those libraries round. MKL's BLAS rounds by alignment (it did
 * in CI, see test_solve_refine_csv). On GitHub's macOS runners, with Apple's
 * Accelerate in double precision, the logged and unlogged solves came out
 * with different bits twice: CMake run 46701452130 with QDLDL (275 and 200
 * iterations on both workspaces), and Build and Test run 47550453258 with CG
 * (375 iterations on both, then 101 without logging and 100 with, where
 * Build and Test's other double-precision macOS runs with Accelerate of the
 * same code took 100 on both). A probe of the BLAS's dot products, 2-norms
 * and axpy at 16 addresses had passed in both; it did not cover dsyev or
 * dgemv. When this was written, macos-latest jobs ran on Apple M1 and M2 Pro
 * runners. In experiment run 47686694474, Accelerate on an M2 Pro gave other
 * bits for the same input at other addresses (not on a repeat at one address)
 * in dsyev at n = 71, 89 and 90 and in dgemv at 501 by 10, sizes at which
 * eigCG and Anderson acceleration call them in this test on M1 runners, where
 * none of this test's calls did. Both failing jobs ran on the less common
 * kind of runner (other tests print other numbers there), very probably the
 * M2 Pro. One differing bit moves this instance as much as the #563 bug
 * did (on an Apple M4, a 1-ulp change in b and c moved x, y and s by 1e-4 to
 * 1e-1, relative, and changed the iteration counts, while the bug moved them
 * by 3e-5 to 2e-2), so no tolerance or iteration count can stand in for bit
 * equality. In those builds, that logging does not change the iterates rests
 * on the code, not on this test: log_data_to_csv (src/rw.c) takes a const
 * ScsWork * and only writes the file; has_converged and update_scale run only
 * right after a check has recomputed the residuals; the CG tolerance reads
 * the size saved at the last check or at the end of the previous solve
 * (cg_tol_res), as the refinement reads refine_tol; and Anderson acceleration
 * reads only v, v_prev and its own work, never the residuals.
 *
 * The other linear solvers' libraries do not promise the same bits from one
 * call to the next (GPU kernels, MKL Pardiso, threaded factorizations:
 * Apple's Accelerate solver gave different results from one run of this
 * suite to the next), so the test is skipped with them too; the code it
 * checks, in src/scs.c, is the same for every linear solver.
 */

/* the instance: n variables, m = 4 n rows (10% zero cone, 30% linear, the
 * rest in second-order cones of sizes drawn below), 10 entries per column of
 * A, primal and dual feasible (gen_random_prob_data) */
#define CSV_LOG_N (100)
#define CSV_LOG_SEED (2)
#define CSV_LOG_FILE "test_csv_log.csv"

static void csv_log_data(ScsData **dp, ScsCone **kp) {
  ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
  ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
  ScsSolution *opt = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
  scs_int n = CSV_LOG_N, m = 4 * CSV_LOG_N, col_nnz = 10, rows, size;
  scs_int max_q = 67; /* ceil(m / log(m)) */
  d->n = n;
  d->m = m;
  k->z = m / 10;
  k->l = (3 * m) / 10;
  rows = m - k->z - k->l;
  k->q = (scs_int *)scs_calloc(rows, sizeof(scs_int));
  ran_start(CSV_LOG_SEED + 1000);
  while (rows > max_q) {
    size = (scs_int)(ran_arr_next() % max_q) + 1;
    k->q[k->qsize++] = size;
    rows -= size;
  }
  if (rows > 0) {
    k->q[k->qsize++] = rows;
  }
  gen_random_prob_data(n * col_nnz, col_nnz, d, k, opt, CSV_LOG_SEED);
  SCS(free_sol)(opt);
  *dp = d;
  *kp = k;
}

/* solves the instance twice on one workspace (see above), logging to csv
 * unless it is SCS_NULL: status, info and solution of each solve in
 * status[i], info[i], sol[i]. Returns 0, or -1 if the setup failed. */
static scs_int csv_log_run(const char *csv, scs_int *status, ScsInfo *info,
                           ScsSolution *sol) {
  ScsData *d;
  ScsCone *k;
  ScsSettings stgs;
  ScsWork *w;
  scs_float *b2;
  scs_int i;
  csv_log_data(&d, &k);
  scs_set_default_settings(&stgs);
  stgs.verbose = 0;
  /* the defaults, but the test is about them: update_scale reads the
   * residuals, and Anderson acceleration mixes in every earlier iterate */
  stgs.adaptive_scale = 1;
  stgs.acceleration_lookback = ACCELERATION_LOOKBACK;
  stgs.log_csv_filename = csv;
  w = scs_init(d, k, &stgs);
  b2 = (scs_float *)scs_calloc(d->m, sizeof(scs_float));
  if (!w || !b2) {
    scs_finish(w);
    scs_free(b2);
    SCS(free_data)(d);
    SCS(free_cone)(k);
    return -1;
  }
  status[0] = scs_solve(w, &sol[0], &info[0], 0);
  for (i = 0; i < d->m; ++i) {
    b2[i] = 1.01 * d->b[i];
  }
  scs_update(w, b2, SCS_NULL);
  status[1] = scs_solve(w, &sol[1], &info[1], 0);
  scs_finish(w);
  scs_free(b2);
  SCS(free_data)(d);
  SCS(free_cone)(k);
  return 0;
}

/* the first index at which a and b (len entries each) differ in their bits,
 * or -1 if none does */
static scs_int csv_log_first_diff(const scs_float *a, const scs_float *b,
                                  scs_int len) {
  scs_int i;
  for (i = 0; i < len; ++i) {
    if (memcmp(&a[i], &b[i], sizeof(scs_float)) != 0) {
      return i;
    }
  }
  return -1;
}

/* Compares solve j (0 or 1) without logging (status0, info0, sol0) and with
 * it (status1, info1, sol1): status, iterations, scale updates and x, y and
 * s, bit for bit. Returns 0 if all are the same. Otherwise prints both
 * workspaces' status, iterations and scale updates, and the first of x, y and
 * s whose bits differ, with the index and both values in %a (hexadecimal, so
 * a difference in the last bit shows), and returns 1. */
static scs_int csv_log_differs(scs_int j, scs_int status0, scs_int status1,
                               const ScsInfo *info0, const ScsInfo *info1,
                               const ScsSolution *sol0,
                               const ScsSolution *sol1) {
  const scs_float *a[3], *b[3];
  scs_int len[3], v, i = -1;
  a[0] = sol0->x;
  a[1] = sol0->y;
  a[2] = sol0->s;
  b[0] = sol1->x;
  b[1] = sol1->y;
  b[2] = sol1->s;
  len[0] = CSV_LOG_N;
  len[1] = len[2] = 4 * CSV_LOG_N;
  for (v = 0; v < 3; ++v) {
    if (!a[v] || !b[v]) {
      break; /* a failed solve without its arrays */
    }
    if ((i = csv_log_first_diff(a[v], b[v], len[v])) >= 0) {
      break;
    }
  }
  if (v == 3 && status1 == status0 && info1->iter == info0->iter &&
      info1->scale_updates == info0->scale_updates) {
    return 0;
  }
  scs_printf("test_csv_log: solve %li differs: without logging status %li, "
             "iterations %li, scale updates %li; with logging status %li, "
             "iterations %li, scale updates %li\n",
             (long)j + 1, (long)status0, (long)info0->iter,
             (long)info0->scale_updates, (long)status1, (long)info1->iter,
             (long)info1->scale_updates);
  if (v == 3) {
    scs_printf("test_csv_log: solve %li: x, y and s have the same bits\n",
               (long)j + 1);
  } else if (i < 0) {
    scs_printf("test_csv_log: solve %li: %c missing\n", (long)j + 1,
               "xys"[v]);
  } else {
    scs_printf("test_csv_log: solve %li: first entry whose bits differ: "
               "%c[%li], %a without logging, %a with logging\n",
               (long)j + 1, "xys"[v], (long)i, (double)a[v][i],
               (double)b[v][i]);
  }
  return 1;
}

static const char *test_csv_log(void) {
#if NO_READ_WRITE > 0
  return mu_skipped; /* logging is compiled out */
#else
  const char *method = scs_get_lin_sys_method(), *fail = SCS_NULL;
  scs_int status0[2], status1[2], differs[2], j;
  ScsInfo info0[2], info1[2];
  ScsSolution sol0[2], sol1[2];
  FILE *f;
  long size = 0;
#ifdef USE_LAPACK
  /* see the comment at the top of this file */
  scs_printf("test_csv_log: skipped with USE_LAPACK, where Anderson "
             "acceleration (and in double precision the vector operations "
             "and eigCG) run in a BLAS and LAPACK whose rounding SCS does not "
             "control\n");
  return mu_skipped;
#endif
  if (!strstr(method, "sparse-indirect-scs") && !strstr(method, "qdldl")) {
    scs_printf("test_csv_log: skipped with %s, whose library does not promise "
               "the same bits from one solve to the next\n",
               method);
    return mu_skipped;
  }
  memset(sol0, 0, sizeof(sol0));
  memset(sol1, 0, sizeof(sol1));
  remove(CSV_LOG_FILE);
  if (csv_log_run(SCS_NULL, status0, info0, sol0) != 0 ||
      csv_log_run(CSV_LOG_FILE, status1, info1, sol1) != 0) {
    fail = "test_csv_log: setup failed";
    goto out;
  }
  f = fopen(CSV_LOG_FILE, "r");
  if (f) {
    fseek(f, 0, SEEK_END);
    size = ftell(f);
    fclose(f);
  }
  remove(CSV_LOG_FILE);
  for (j = 0; j < 2; ++j) {
    scs_printf("test_csv_log: %s, solve %li: without logging %li iterations "
               "(%s), with logging %li iterations (%s)\n",
               method, (long)j + 1, (long)info0[j].iter, info0[j].status,
               (long)info1[j].iter, info1[j].status);
  }
  if (size <= 0) {
    fail = "test_csv_log: nothing was logged";
  } else if (status0[0] != SCS_SOLVED || status0[1] != SCS_SOLVED) {
    fail = "test_csv_log: not solved";
  } else if (info0[0].iter <= CONVERGED_INTERVAL) {
    /* nothing would run between two checks */
    fail = "test_csv_log: solved at the first check";
  }
  if (!fail) {
    /* both solves, so that a failure prints what differed in each */
    for (j = 0; j < 2; ++j) {
      differs[j] = csv_log_differs(j, status0[j], status1[j], &info0[j],
                                   &info1[j], &sol0[j], &sol1[j]);
    }
    if (differs[0]) {
      fail = "test_csv_log: logging changed the first solve";
    } else if (differs[1]) {
      fail = "test_csv_log: logging changed the second solve";
    }
  }
out:
  for (j = 0; j < 2; ++j) {
    scs_free(sol0[j].x);
    scs_free(sol0[j].y);
    scs_free(sol0[j].s);
    scs_free(sol1[j].x);
    scs_free(sol1[j].y);
    scs_free(sol1[j].s);
  }
  return fail;
#endif
}

static scs_int count_commas_in_line(const char *line) {
  scs_int count = 0;
  for (; *line != '\0'; ++line) {
    if (*line == ',') {
      ++count;
    }
  }
  return count;
}

static const char *test_csv_header_columns(void) {
#if NO_READ_WRITE > 0
  return mu_skipped;
#else
  scs_float Ax[1] = {-1.0};
  scs_int Ai[1] = {0};
  scs_int Ap[2] = {0, 1};
  scs_float b[1] = {-1.0};
  scs_float c[1] = {1.0};
  ScsMatrix A = {Ax, Ai, Ap, 1, 1};
  ScsData d = {0};
  ScsCone k = {0};
  ScsSettings stgs = {0};
  ScsSolution sol = {0};
  ScsInfo info = {0};
  const char *fname = "test_csv_header_cols.csv";
  const char *fail = SCS_NULL;
  FILE *f;
  char line[4096];
  scs_int header_commas = 0;
  scs_int data_rows = 0;
  scs_int expected_cols;
  scs_int exitflag;

#ifdef USE_SPECTRAL_CONES
  expected_cols = 67;
#else
  expected_cols = 62;
#endif

  d.m = 1;
  d.n = 1;
  d.A = &A;
  d.b = b;
  d.c = c;
  k.l = 1;

  scs_set_default_settings(&stgs);
  stgs.verbose = 0;
  stgs.log_csv_filename = fname;

  remove(fname);
  exitflag = scs(&d, &k, &stgs, &sol, &info);
  mu_assert("test_csv_header_columns: solve failed", exitflag == SCS_SOLVED);

  f = fopen(fname, "r");
  mu_assert("test_csv_header_columns: failed to open CSV file", f != SCS_NULL);
  if (!fgets(line, sizeof(line), f)) {
    fail = "test_csv_header_columns: empty CSV file";
  } else if (!strchr(line, '\n')) {
    fail = "test_csv_header_columns: header line truncated";
  } else {
    header_commas = count_commas_in_line(line);
    if (header_commas != expected_cols) {
      fail = "test_csv_header_columns: unexpected header column count";
    }
  }
  while (!fail && fgets(line, sizeof(line), f)) {
    if (!strchr(line, '\n')) {
      fail = "test_csv_header_columns: data line truncated";
      break;
    }
    if (count_commas_in_line(line) != header_commas) {
      fail = "test_csv_header_columns: header/data column count mismatch";
      break;
    }
    ++data_rows;
  }
  fclose(f);
  remove(fname);
  scs_free(sol.x);
  scs_free(sol.y);
  scs_free(sol.s);
  if (!fail && data_rows == 0) {
    fail = "test_csv_header_columns: no data rows logged";
  }
  return fail;
#endif
}
