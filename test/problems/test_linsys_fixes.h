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
#ifdef SFLOAT
    stgs->eps_abs = 1e-5;
    stgs->eps_rel = 1e-5;
#else
    stgs->eps_abs = 1e-9;
    stgs->eps_rel = 1e-9;
#endif
    exitflag = scs(d, k, stgs, sol, &info);
    mu_assert("unsorted_qp: expected SCS_SOLVED", exitflag == SCS_SOLVED);
#ifdef SFLOAT
    mu_assert("unsorted_qp: wrong x[0]", ABS(sol->x[0] - 0.3) < 1e-4);
    mu_assert("unsorted_qp: wrong x[1]", ABS(sol->x[1] - (-0.7)) < 1e-4);
#else
    mu_assert("unsorted_qp: wrong x[0]", ABS(sol->x[0] - 0.3) < 1e-7);
    mu_assert("unsorted_qp: wrong x[1]", ABS(sol->x[1] - (-0.7)) < 1e-7);
#endif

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
