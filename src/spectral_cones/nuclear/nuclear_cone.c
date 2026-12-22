#include "cones.h"
/* #include "scs.h" */
#include "linalg.h"
#include "scs_blas.h"
#include "scs_types.h"
#include "util.h" /* just for timer */
#include "util_spectral_cones.h"

#include <string.h>

/*
 * Spectral matrix cone projections, from "Projection onto Spectral Matrix
 * Cones" by Daniel Cederberg and Stephen Boyd, 2024.
 *
 * If you have any questions on the code, please reach out to the code author
 * Daniel Cederberg.
 *
 * This file implements code for projecting onto the nuclear norm cone.
 *
 * Last modified: 25 August 2024.
 */

#ifdef __cplusplus
extern "C" {
#endif

void BLAS(gemm)(const char *transa, const char *transb, blas_int *m,
                blas_int *n, blas_int *k, scs_float *alpha, scs_float *a,
                blas_int *lda, scs_float *b, blas_int *ldb, scs_float *beta,
                scs_float *c, blas_int *ldc);

void BLAS(scal)(const blas_int *n, const scs_float *sa, scs_float *sx,
                const blas_int *incx);

void BLAS(gesdd)(const char *jobz, const blas_int *m, const blas_int *n,
                 scs_float *a, const blas_int *lda, scs_float *s, scs_float *u,
                 const blas_int *ldu, scs_float *vt, const blas_int *ldvt,
                 scs_float *work, const blas_int *lwork, blas_int *iwork,
                 blas_int *info);

/* fallback for when gesdd reports no convergence */
void BLAS(gesvd)(const char *jobu, const char *jobvt, const blas_int *m,
                 const blas_int *n, scs_float *a, const blas_int *lda,
                 scs_float *s, scs_float *u, const blas_int *ldu, scs_float *vt,
                 const blas_int *ldvt, scs_float *work, const blas_int *lwork,
                 blas_int *info);

#ifdef __cplusplus
}
#endif

/* X is of size m x n, stored column major. It is assumed that m >= n.
 *
 * The SVD is LAPACK's divide and conquer routine gesdd, where gesvd (QR
 * iteration) was used before: with Accelerate on an Apple M4, solves with one
 * cone of n = 100 and 150 took 0.56-0.62x as long, in the same iterations. It
 * needs more memory, a work array of about 4n^2 entries. */
scs_int SCS(proj_nuclear_cone)(scs_float *tX, scs_int m, scs_int n,
                               ScsConeWork *c) {
  scs_float *X;
  blas_int bm;
  blas_int bn;
  scs_float *s;
  scs_float *u;
  scs_float *vt;
  scs_float *work;
  blas_int lwork;
  blas_int info;
  scs_int status;
  blas_int one;
  scs_int i;
  char trans;
  scs_float alpha;
  scs_float beta;

  assert(m >= n);
  X = c->x_nuc;
  bm = m;
  bn = n;

  /* Compute SVD */
  s = c->s_nuc;
  u = c->u_nuc;
  vt = c->vt_nuc;

  work = c->work_nuc;
  lwork = c->lwork_nuc;
  info = 0;

  /* gesdd overwrites the matrix, so work on a copy: the fallback starts from
   * tX again */
  memcpy(X, tX + 1, (size_t)m * n * sizeof(*X));
  BLAS(gesdd)("S", &bm, &bn, X, &bm, s, u, &bm, vt, &bn, work, &lwork,
              c->iwork_nuc, &info);
  if (SCS(lapack_fall_back)(info)) {
    /* The work array is large enough for gesvd: see where lwork_nuc is set in
     * cones.c */
    memcpy(X, tX + 1, (size_t)m * n * sizeof(*X));
    BLAS(gesvd)("S", "A", &bm, &bn, X, &bm, s, u, &bm, vt, &bn, work, &lwork,
                &info);
  }
  if (info != 0) {
    scs_printf("WARN: LAPACK SVD error in nuclear cone, info = %li\n",
               (long)info);
    return -1;
  }

  /* Project onto spectral *vector* cone */
  SPECTRAL_TIMING(SCS(timer) _timer; SCS(tic)(&_timer);)
  status = SCS(ell1_cone_proj_sorted)(tX[0], s, tX, n);
  SPECTRAL_TIMING(c->tot_time_vec_cone_proj += SCS(tocq)(&_timer);)

  if (status < 0) {
    return status;
  }

  /* Recover projection onto spectral *matrix* cone */
  one = 1;
  for (i = 0; i < n; ++i) {
    BLAS(scal)(&bm, &tX[i + 1], &u[i * m], &one);
  }

  trans = 'N';
  alpha = 1.0;
  beta = 0.0;
  BLAS(gemm)(&trans, &trans, &bm, &bn, &bn, &alpha, u, &bm, vt, &bn, &beta,
             tX + 1, &bm);

  return 0;
}
