#include "glbopts.h"
#include "minunit.h"
#include "scs.h"
#include "scs_matrix.h"
#include <stdlib.h>
#include <string.h>

/* Regression tests for SCS(accum_by_atrans):
 *   1. Empty matrix (n == 0) and all-empty columns preserve initial y.
 *   2. Exact integer/dyadic verification for every column length 0..17 plus
 *      33 and 64 (catches any dropped lane, wrong offset, reduction bug, or
 *      tail off-by-one across both 4-way scalar and 8-wide AVX2/FMA paths).
 *   3. Large mixed-sign sparse matrix bounded-accuracy check against scalar
 *      reference accumulation (compatible with both double and SFLOAT).
 *   4. End-to-end solver convergence on a sparse QP with column lengths >= 16.
 */
static const char *test_accum_by_atrans(void) {
  /* 1. n == 0 and all-empty columns */
  {
    scs_int Ap0[] = {0};
    scs_int Ai0[] = {0};
    scs_float Ax0[] = {1.0};
    scs_float x0[] = {2.0};
    scs_float y0[] = {7.5};
    ScsMatrix A0 = {Ax0, Ai0, Ap0, 1, 0};
    SCS(accum_by_atrans)(&A0, x0, y0);
    mu_assert("accum_by_atrans: n==0 modified y[0]", y0[0] == (scs_float)7.5);
  }
  {
    scs_int Ap_e[] = {0, 0, 0, 0, 0};
    scs_int Ai_e[] = {0};
    scs_float Ax_e[] = {9.0};
    scs_float x_e[] = {1.0, 2.0, 3.0};
    scs_float y_e[] = {-1.25, 0.0, 3.5, 4.75};
    ScsMatrix A_e = {Ax_e, Ai_e, Ap_e, 3, 4};
    SCS(accum_by_atrans)(&A_e, x_e, y_e);
    mu_assert("accum_by_atrans: empty col 0", y_e[0] == (scs_float)(-1.25));
    mu_assert("accum_by_atrans: empty col 1", y_e[1] == (scs_float)0.0);
    mu_assert("accum_by_atrans: empty col 2", y_e[2] == (scs_float)3.5);
    mu_assert("accum_by_atrans: empty col 3", y_e[3] == (scs_float)4.75);
  }

  /* 2. Exact dyadic/integer check across column lengths 0..17, 33, 64 */
  {
    static const scs_int lens[] = {0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
                                   10, 11, 12, 13, 14, 15, 16, 17, 33, 64};
    const scs_int n = (scs_int)(sizeof(lens) / sizeof(lens[0]));
    const scs_int m = 64;
    scs_int Ap[21];
    scs_int nnz = 0;
    scs_int j, k;
    for (j = 0; j < n; ++j) {
      Ap[j] = nnz;
      nnz += lens[j];
    }
    Ap[n] = nnz;

    scs_int *Ai = (scs_int *)scs_calloc((size_t)nnz, sizeof(scs_int));
    scs_float *Ax = (scs_float *)scs_calloc((size_t)nnz, sizeof(scs_float));
    scs_float x[64];
    scs_float y[20];
    scs_float y_ref[20];
    mu_assert("accum_by_atrans: alloc failed", Ai && Ax);

    /* Small integer values so every product and partial sum is exact in both
     * IEEE-754 binary32 (SFLOAT) and binary64 (double). */
    for (k = 0; k < m; ++k) {
      x[k] = (scs_float)((k % 7) - 3);
    }
    for (j = 0; j < n; ++j) {
      scs_int c1 = Ap[j];
      scs_int len = lens[j];
      y[j] = (scs_float)(j - 5);
      y_ref[j] = y[j];
      for (k = 0; k < len; ++k) {
        scs_int row = (j * 5 + k * 3) % m;
        scs_float val = (scs_float)(((k + j) % 5) - 2);
        if (val == 0) {
          val = (scs_float)3;
        }
        Ai[c1 + k] = row;
        Ax[c1 + k] = val;
        y_ref[j] += val * x[row];
      }
    }

    {
      ScsMatrix A = {Ax, Ai, Ap, m, n};
      SCS(accum_by_atrans)(&A, x, y);
    }
    for (j = 0; j < n; ++j) {
      mu_assert("accum_by_atrans: exact integer mismatch", y[j] == y_ref[j]);
    }
    scs_free(Ai);
    scs_free(Ax);
  }

  /* 3. Large sparse matrix with non-dyadic values & varying column lengths */
  {
    const scs_int m = 257;
    const scs_int n = 131;
    scs_int *Ap = (scs_int *)scs_calloc((size_t)(n + 1), sizeof(scs_int));
    scs_int j, k;
    scs_int nnz = 0;
    mu_assert("accum_by_atrans: Ap alloc failed", Ap != SCS_NULL);
    for (j = 0; j < n; ++j) {
      scs_int cl = (j * 17) % 66; /* covers 0..65 including empty and long */
      Ap[j] = nnz;
      nnz += cl;
    }
    Ap[n] = nnz;

    scs_int *Ai = (scs_int *)scs_calloc((size_t)nnz, sizeof(scs_int));
    scs_float *Ax = (scs_float *)scs_calloc((size_t)nnz, sizeof(scs_float));
    scs_float *x = (scs_float *)scs_calloc((size_t)m, sizeof(scs_float));
    scs_float *y = (scs_float *)scs_calloc((size_t)n, sizeof(scs_float));
    scs_float *y_ref = (scs_float *)scs_calloc((size_t)n, sizeof(scs_float));
    mu_assert("accum_by_atrans: large alloc failed",
              Ai && Ax && x && y && y_ref);

    for (k = 0; k < m; ++k) {
      x[k] = (scs_float)(0.37 * (double)((k % 19) - 9) + 0.11);
    }
    for (j = 0; j < n; ++j) {
      scs_int c1 = Ap[j], c2 = Ap[j + 1];
      y[j] = (scs_float)(0.13 * (double)(j % 11) - 0.5);
      y_ref[j] = y[j];
      for (k = c1; k < c2; ++k) {
        scs_int row = ((k - c1) * 7 + j * 13) % m;
        scs_float val = (scs_float)(0.29 * (double)(((k * 3 + j) % 13) - 6) + 0.07);
        Ai[k] = row;
        Ax[k] = val;
        y_ref[j] += val * x[row];
      }
    }

    {
      ScsMatrix A = {Ax, Ai, Ap, m, n};
      SCS(accum_by_atrans)(&A, x, y);
    }
    {
#ifdef SFLOAT
      const scs_float tol = (scs_float)1e-4;
#else
      const scs_float tol = (scs_float)1e-11;
#endif
      for (j = 0; j < n; ++j) {
        scs_float scale = ABS(y_ref[j]) + (scs_float)1.0;
        mu_assert("accum_by_atrans: non-finite output", isfinite(y[j]));
        mu_assert("accum_by_atrans: large sparse accuracy exceeded",
                  ABS(y[j] - y_ref[j]) <= tol * scale);
      }
    }

    scs_free(Ap);
    scs_free(Ai);
    scs_free(Ax);
    scs_free(x);
    scs_free(y);
    scs_free(y_ref);
  }

  /* 4. End-to-end SCS solve with column lengths >= 16 */
  {
    const scs_int n = 16;
    const scs_int m = 32;
    const scs_int col_nnz = 16;
    const scs_int nnz = n * col_nnz;
    scs_int *Ap = (scs_int *)scs_calloc((size_t)(n + 1), sizeof(scs_int));
    scs_int *Ai = (scs_int *)scs_calloc((size_t)nnz, sizeof(scs_int));
    scs_float *Ax = (scs_float *)scs_calloc((size_t)nnz, sizeof(scs_float));
    scs_int *Pp = (scs_int *)scs_calloc((size_t)(n + 1), sizeof(scs_int));
    scs_int *Pi = (scs_int *)scs_calloc((size_t)n, sizeof(scs_int));
    scs_float *Px = (scs_float *)scs_calloc((size_t)n, sizeof(scs_float));
    scs_float *b = (scs_float *)scs_calloc((size_t)m, sizeof(scs_float));
    scs_float *c = (scs_float *)scs_calloc((size_t)n, sizeof(scs_float));
    ScsMatrix A, P;
    ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
    ScsCone *cone = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
    ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
    ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
    ScsInfo info;
    scs_int j, k, exitflag;
    memset(&info, 0, sizeof(info));
    mu_assert("accum_by_atrans: qp alloc failed",
              Ap && Ai && Ax && Pp && Pi && Px && b && c && d && cone && stgs &&
                  sol);

    /* Minimize 0.5 * ||x||^2 + c' x s.t. A x + s = b, s >= 0
     * with well-conditioned A having 16 nonzeros per column and feasible x=0. */
    for (j = 0; j < n; ++j) {
      Pp[j] = j;
      Pi[j] = j;
      Px[j] = (scs_float)2.0;
      c[j] = (scs_float)(-0.5 - 0.05 * (double)j);
      Ap[j] = j * col_nnz;
      for (k = 0; k < col_nnz; ++k) {
        Ai[j * col_nnz + k] = (j + k * 2) % m;
        Ax[j * col_nnz + k] = (k == 0) ? (scs_float)1.0
                                       : (scs_float)(0.05 * (double)((k % 3) - 1));
      }
    }
    Pp[n] = n;
    Ap[n] = nnz;
    for (k = 0; k < m; ++k) {
      b[k] = (scs_float)2.0;
    }

    A.x = Ax;
    A.i = Ai;
    A.p = Ap;
    A.m = m;
    A.n = n;
    P.x = Px;
    P.i = Pi;
    P.p = Pp;
    P.m = n;
    P.n = n;

    d->m = m;
    d->n = n;
    d->A = &A;
    d->P = &P;
    d->b = b;
    d->c = c;
    cone->l = m;

    scs_set_default_settings(stgs);
    stgs->verbose = 0;
    exitflag = scs(d, cone, stgs, sol, &info);
    mu_assert("accum_by_atrans: sparse QP failed to solve",
              exitflag == SCS_SOLVED);
    mu_assert("accum_by_atrans: sparse QP primal residual too large",
              info.res_pri < (scs_float)1e-3);
    mu_assert("accum_by_atrans: sparse QP dual residual too large",
              info.res_dual < (scs_float)1e-3);

    SCS(free_sol)(sol);
    scs_free(stgs);
    scs_free(cone);
    scs_free(d);
    scs_free(Ap);
    scs_free(Ai);
    scs_free(Ax);
    scs_free(Pp);
    scs_free(Pi);
    scs_free(Px);
    scs_free(b);
    scs_free(c);
  }

  return 0;
}
