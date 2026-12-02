#include "csparse.h"
#include "glbopts.h"
#include "linsys.h"
#include "minunit.h"
#include "scs.h"
#include <string.h>

/* Verify form_kkt never emits duplicate (j, j) diagonal entries even if P's
 * rows are unsorted, and emits missing diagonals cleanly after the column
 * loop for both upper=1 and upper=0. */
static const char *test_form_kkt_unsorted_p(void) {
  scs_int Ap[] = {0, 1, 2, 3};
  scs_int Ai[] = {0, 1, 2};
  scs_float Ax[] = {1.0, 2.0, 3.0};
  ScsMatrix A = {Ax, Ai, Ap, 3, 3};

  /* P (3x3):
   * col 0: empty (missing diagonal)
   * col 1: unsorted {row 1, row 0} (diagonal before off-diagonal)
   * col 2: {row 0} (missing diagonal) */
  scs_int Pp[] = {0, 0, 2, 3};
  scs_int Pi[] = {1, 0, 0};
  scs_float Px[] = {4.0, 0.5, -0.25};
  ScsMatrix P = {Px, Pi, Pp, 3, 3};

  scs_float diag_r[] = {1.5, 2.5, 3.5, 0.5, 1.5, 2.5};
  scs_float diag_p[3];
  scs_int diag_r_idxs[6];
  scs_int upper, j, h;

  for (upper = 0; upper <= 1; ++upper) {
    ScsMatrix *K = SCS(form_kkt)(&A, &P, diag_p, diag_r, diag_r_idxs, upper);
    mu_assert("form_kkt: allocation failed", K != SCS_NULL);
    /* 3 P entries + 2 missing P diagonals + 3 A entries + 3 R_y diagonals = 11 */
    mu_assert("form_kkt: unexpected K nnz (duplicate diagonal?)",
              K->p[6] == 11);
    mu_assert("form_kkt: diag_p[0] should be 0", diag_p[0] == 0.0);
    mu_assert("form_kkt: diag_p[1] should be 4", diag_p[1] == 4.0);
    mu_assert("form_kkt: diag_p[2] should be 0", diag_p[2] == 0.0);

    for (j = 0; j < 6; ++j) {
      scs_int idx = diag_r_idxs[j];
      scs_float expected = j < 3 ? diag_p[j] + diag_r[j] : -diag_r[j];
      mu_assert("form_kkt: diag_r_idxs out of column range",
                idx >= K->p[j] && idx < K->p[j + 1]);
      mu_assert("form_kkt: diag_r_idxs does not point to diagonal",
                K->i[idx] == j);
      mu_assert("form_kkt: diagonal value mismatch", K->x[idx] == expected);
      /* Ensure no duplicate diagonal in column j */
      {
        scs_int diag_count = 0;
        for (h = K->p[j]; h < K->p[j + 1]; ++h) {
          if (K->i[h] == j) {
            diag_count++;
          }
        }
        mu_assert("form_kkt: duplicate diagonal in column", diag_count == 1);
      }
    }
    SCS(cs_spfree)(K);
  }
  /* Ensure unsorted distinct columns in A (and P) work seamlessly via scs()
   * (docs/src/examples/qp.c with swapped col 0 pairs in A and swapped col 1
   * pairs in P), returning (0.3, -0.7) across all linear solver backends. */
  {
    scs_float Px[] = {3., 2., -1.};
    scs_int Pi[] = {0, 1, 0};
    scs_int Pp[] = {0, 1, 3};
    scs_float Ax[] = {1., -1., 1., 1.};
    scs_int Ai[] = {1, 0, 0, 2};
    scs_int Ap[] = {0, 2, 4};
    scs_float b[] = {-1., 0.3, -0.5};
    scs_float c[] = {-1., -1.};
    ScsMatrix A = {Ax, Ai, Ap, 3, 2};
    ScsMatrix P = {Px, Pi, Pp, 2, 2};
    ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
    ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
    ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
    ScsInfo info = {0};
    scs_int exitflag;

    d->m = 3;
    d->n = 2;
    d->A = &A;
    d->P = &P;
    d->b = b;
    d->c = c;
    k->z = 1;
    k->l = 2;

    scs_set_default_settings(stgs);
    stgs->verbose = 0;
    exitflag = scs(d, k, stgs, sol, &info);
    mu_assert("unsorted_qp: expected SCS_SOLVED", exitflag == SCS_SOLVED);
    /* 1e-3: far above the accuracy of a default solve, far below what a
     * misread column gives (see test_csc_duplicates_summed) */
    mu_assert("unsorted_qp: wrong x[0]",
              ABS(sol->x[0] - (scs_float)0.3) < 1e-3);
    mu_assert("unsorted_qp: wrong x[1]",
              ABS(sol->x[1] - (scs_float)(-0.7)) < 1e-3);

    SCS(free_sol)(sol);
    scs_free(stgs);
    scs_free(k);
    scs_free(d);
  }
  return 0;
}

/* Verify pcg in the indirect solver guards against p' G p <= 0 breakdown and
 * NaN residuals without dividing by zero or falsely claiming convergence. */
static const char *test_pcg_breakdown(void) {
  if (strstr(scs_get_lin_sys_method(), "indirect") == SCS_NULL) {
    return 0;
  }

  /* Construct (R_x + P + A' R_y^{-1} A) = [[2, -2], [-2, 2]], singular along
   * p = [0.5, 0.5] so ptGp = 0 on iteration 0. */
  {
    scs_int Ap[] = {0, 1, 2};
    scs_int Ai[] = {0, 0};
    scs_float Ax[] = {1.0, 1.0};
    ScsMatrix A = {Ax, Ai, Ap, 1, 2};

    scs_int Pp[] = {0, 0, 1};
    scs_int Pi[] = {0};
    scs_float Px[] = {-3.0};
    ScsMatrix P = {Px, Pi, Pp, 2, 2};

    scs_float diag_r[] = {1.0, 1.0, 1.0};
    scs_float b[] = {1.0, 1.0, 0.0};
    scs_float res = 0.0;
    scs_int i;
    ScsLinSysWork *w = scs_init_lin_sys_work(&A, &P, diag_r);
    mu_assert("pcg_breakdown: init failed", w != SCS_NULL);
    scs_solve_lin_sys(w, b, SCS_NULL, 1e-6, 0, &res);
    for (i = 0; i < 3; ++i) {
      mu_assert("pcg_breakdown: solution contains non-finite value",
                isfinite(b[i]));
    }
    mu_assert("pcg_breakdown: residual is non-finite", isfinite(res));
    scs_free_lin_sys_work(w);
  }

  /* Construct a warm start containing NaN in one coordinate while the other
   * coordinate has residual > tol; pcg must exit cleanly without UB/looping. */
  {
    scs_int Ap[] = {0, 1, 2};
    scs_int Ai[] = {0, 1};
    scs_float Ax[] = {1.0, 1.0};
    ScsMatrix A = {Ax, Ai, Ap, 2, 2};

    scs_float diag_r[] = {1.0, 1.0, 1.0, 1.0};
    scs_float b[] = {0.0, 1.0, 0.0, 0.0};
    scs_float s[] = {NAN, 0.0, 0.0, 0.0};
    scs_int status;
    ScsLinSysWork *w = scs_init_lin_sys_work(&A, SCS_NULL, diag_r);
    mu_assert("pcg_nan: init failed", w != SCS_NULL);
    status = scs_solve_lin_sys(w, b, s, 1e-6, 0, SCS_NULL);
    mu_assert("pcg_nan: solve failed unexpectedly", status == 0);
    scs_free_lin_sys_work(w);
  }
  return 0;
}

/* A row repeated within a column of A or P means the sum of its entries (the
 * usual CSC meaning): SCS sorts each column of its own copy and sums repeats,
 * and leaves the caller's arrays alone. First checks copy_matrix's output
 * exactly; then solves docs/src/examples/qp.c (x = (0.3, -0.7)) given with
 * unsorted columns and repeated entries, more entries than m * n, on whichever
 * backend this binary uses (direct, indirect, dense, ...). With the first or
 * the last part of each repeat in place of the sum, the direct solver either
 * fails to factor or moves x by 0.47 or more, far outside the 1e-3
 * tolerance; validation that rejects repeats, or bounds nnz by m * n, fails
 * the solve outright. */
static const char *test_csc_duplicates_summed(void) {
  /* copy_matrix on a 4 x 3 matrix: column 0 empty, column 1 row 3 three
   * times, column 2 rows {2, 0, 2, 1, 0}. All sums are exact. */
  {
    scs_float x[] = {1., 2., 4., 0.5, 8., 0.25, -3., 16.};
    scs_int i[] = {3, 3, 3, 2, 0, 2, 1, 0};
    scs_int p[] = {0, 0, 3, 8};
    scs_float x0[8];
    scs_int i0[8], p0[4];
    ScsMatrix src = {x, i, p, 4, 3};
    ScsMatrix *dst = SCS_NULL;
    const scs_int p_want[] = {0, 0, 1, 4};
    const scs_int i_want[] = {3, 0, 1, 2};
    const scs_float x_want[] = {7., 24., -3., 0.75};
    scs_int t;
    memcpy(x0, x, sizeof(x));
    memcpy(i0, i, sizeof(i));
    memcpy(p0, p, sizeof(p));
    mu_assert("csc_dup: copy_matrix failed", SCS(copy_matrix)(&dst, &src));
    mu_assert("csc_dup: copy dims changed", dst->m == 4 && dst->n == 3);
    for (t = 0; t < 4; ++t) {
      mu_assert("csc_dup: wrong column pointers", dst->p[t] == p_want[t]);
    }
    for (t = 0; t < 4; ++t) {
      mu_assert("csc_dup: wrong row index", dst->i[t] == i_want[t]);
      mu_assert("csc_dup: wrong summed value", dst->x[t] == x_want[t]);
    }
    mu_assert("csc_dup: caller's matrix changed",
              memcmp(x, x0, sizeof(x)) == 0 && memcmp(i, i0, sizeof(i)) == 0 &&
                  memcmp(p, p0, sizeof(p)) == 0);
    SCS(free_scs_matrix)(dst);
  }

  /* qp.c, canonical (as in the docs) and with repeats. A = [-1 1; 1 0; 0 1],
   * upper(P) = [3 -1; . 2]. */
  {
    /* canonical */
    scs_float Px_c[] = {3., -1., 2.};
    scs_int Pi_c[] = {0, 0, 1};
    scs_int Pp_c[] = {0, 1, 3};
    scs_float Ax_c[] = {-1., 1., 1., 1.};
    scs_int Ai_c[] = {0, 1, 0, 2};
    scs_int Ap_c[] = {0, 2, 4};
    /* repeats, unsorted, 8 > m * n = 6 entries in A and 5 > 4 in P:
     * A col 0: row 1 0.25 + 0.75, row 0 -3 + 2; col 1: row 2 0.5 + 0.5,
     * row 0 1.5 - 0.5; P col 0: row 0 1 + 2; col 1: row 1 0.5 + 1.5, row 0
     * -1. */
    scs_float Px_d[] = {1., 2., 0.5, -1., 1.5};
    scs_int Pi_d[] = {0, 0, 1, 0, 1};
    scs_int Pp_d[] = {0, 2, 5};
    scs_float Ax_d[] = {0.25, -3., 2., 0.75, 0.5, 1.5, 0.5, -0.5};
    scs_int Ai_d[] = {1, 0, 0, 1, 2, 0, 2, 0};
    scs_int Ap_d[] = {0, 4, 8};
    scs_float Ax_d0[8], Px_d0[5];
    scs_int Ai_d0[8], Pi_d0[5];
    scs_float b[] = {-1., 0.3, -0.5};
    scs_float c[] = {-1., -1.};
    ScsMatrix A_c = {Ax_c, Ai_c, Ap_c, 3, 2};
    ScsMatrix P_c = {Px_c, Pi_c, Pp_c, 2, 2};
    ScsMatrix A_d = {Ax_d, Ai_d, Ap_d, 3, 2};
    ScsMatrix P_d = {Px_d, Pi_d, Pp_d, 2, 2};
    ScsData d = {0};
    ScsCone k = {0};
    ScsSettings stgs;
    ScsSolution sol_c = {0}, sol_d = {0};
    ScsInfo info = {0};
    scs_int exitflag, t;
    const scs_float tol = 1e-3;

    memcpy(Ax_d0, Ax_d, sizeof(Ax_d));
    memcpy(Ai_d0, Ai_d, sizeof(Ai_d));
    memcpy(Px_d0, Px_d, sizeof(Px_d));
    memcpy(Pi_d0, Pi_d, sizeof(Pi_d));
    d.m = 3;
    d.n = 2;
    d.b = b;
    d.c = c;
    k.z = 1;
    k.l = 2;
    scs_set_default_settings(&stgs);
    stgs.verbose = 0;

    d.A = &A_c;
    d.P = &P_c;
    exitflag = scs(&d, &k, &stgs, &sol_c, &info);
    mu_assert("csc_dup: canonical qp not solved", exitflag == SCS_SOLVED);

    d.A = &A_d;
    d.P = &P_d;
    exitflag = scs(&d, &k, &stgs, &sol_d, &info);
    mu_assert("csc_dup: qp with repeated entries not solved",
              exitflag == SCS_SOLVED);
    mu_assert("csc_dup: wrong x[0]", ABS(sol_d.x[0] - (scs_float)0.3) < tol);
    mu_assert("csc_dup: wrong x[1]", ABS(sol_d.x[1] - (scs_float)(-0.7)) < tol);
    for (t = 0; t < 2; ++t) {
      mu_assert("csc_dup: x differs from the canonical solve",
                ABS(sol_d.x[t] - sol_c.x[t]) < tol);
    }
    for (t = 0; t < 3; ++t) {
      mu_assert("csc_dup: y differs from the canonical solve",
                ABS(sol_d.y[t] - sol_c.y[t]) < tol);
    }
    mu_assert("csc_dup: caller's A or P changed",
              memcmp(Ax_d, Ax_d0, sizeof(Ax_d)) == 0 &&
                  memcmp(Ai_d, Ai_d0, sizeof(Ai_d)) == 0 &&
                  memcmp(Px_d, Px_d0, sizeof(Px_d)) == 0 &&
                  memcmp(Pi_d, Pi_d0, sizeof(Pi_d)) == 0);

    scs_free(sol_c.x);
    scs_free(sol_c.y);
    scs_free(sol_c.s);
    scs_free(sol_d.x);
    scs_free(sol_d.y);
    scs_free(sol_d.s);
  }
  return 0;
}
