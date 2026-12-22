#include "cones.h"
#include "glbopts.h"
#include "linalg.h"
#include "minunit.h"
#include "scs.h"
#include "util.h"
#include "util_spectral_cones.h"

#include <math.h>
#include <string.h>

/*
 * The LAPACK calls of the spectral matrix cones: syevd for the logdet and
 * sum-of-largest-eigenvalues cones and gesdd for the nuclear norm cone, with
 * syev and gesvd as fallbacks.
 *
 * test_spectral_known_spectrum projects matrices built from known eigenvalues
 * (singular values) and compares with the projection of those values onto the
 * vector cone. A build with the test-only flag SCS_FORCE_PSD_FALLBACK sends
 * each of them through its fallback, and the test then checks that all did.
 *
 * test_spectral_lapack_int_overflow checks that a cone too large for 32-bit
 * LAPACK integers fails at setup instead of overflowing inside LAPACK.
 */

/* A = (I - 2uu') diag(d) (I - 2ww'), m x n and column-major, m >= n, with the
 * unit vectors u ~ (1, 2, .., m) and w ~ (1, 2, .., n): the singular values of
 * A are |d|, and for m = n its eigenvalues are d */
static void known_spectrum(scs_float *A, scs_int m, scs_int n,
                           const scs_float *d) {
  scs_int i, j;
  /* squared norms of (1, .., m) and (1, .., n) */
  scs_float um = m * (m + 1.) * (2. * m + 1.) / 6.;
  scs_float wn = n * (n + 1.) * (2. * n + 1.) / 6.;
  scs_float udw = 0.; /* (1, .., n) diag(d) (1, .., n)' */
  for (i = 0; i < n; ++i)
    udw += (i + 1.) * (i + 1.) * d[i];
  for (j = 0; j < n; ++j) {
    for (i = 0; i < m; ++i) {
      scs_float ui = i + 1., wj = j + 1.;
      A[i + j * m] = (i == j ? d[i] : 0.) - 2. * ui * wj * d[j] / um -
                     (i < n ? 2. * ui * wj * d[i] / wn : 0.) +
                     4. * ui * wj * udw / (um * wn);
    }
  }
}

/* svec of the symmetric n x n matrix A: lower triangle by columns, the
 * off-diagonal entries scaled by sqrt(2). Returns its length. */
static scs_int sym_to_svec(const scs_float *A, scs_int n, scs_float *x) {
  scs_int i, j, idx = 0;
  for (j = 0; j < n; ++j) {
    for (i = j; i < n; ++i)
      x[idx++] = (i == j ? 1. : SQRTF(2.)) * A[i + j * n];
  }
  return idx;
}

/* The i-th of n values, with exact multiples: v[0] for the first third, v[1]
 * for the second and v[2] for the rest */
static scs_float three_values(const scs_float *v, scs_int i, scs_int n) {
  return v[3 * i / n];
}

static const char *test_spectral_known_spectrum(void) {
  /* two cones of each kind, above and below LAPACK's crossover to divide and
   * conquer (25), in the order of the cones in SCS: logdet, nuclear,
   * sum-of-largest. The large ones have repeated values, which divide and
   * conquer treats separately (deflation). */
  scs_int d[] = {60, 7}, nuc_m[] = {70, 9}, nuc_n[] = {45, 9};
  scs_int sl_n[] = {50, 6}, sl_k[] = {20, 2};
  /* ascending for logdet, descending for the others, as the projections of
   * the vectors expect them */
  const scs_float ev_d[] = {-1., 0.5, 2.}, sv[] = {3., 1., 0.};
  const scs_float ev_sl[] = {3., 1., -2.};
  scs_float val[70], work[22 * 60 + 122], pr[72], t;
  scs_float *A = (scs_float *)scs_calloc(70 * 70, sizeof(scs_float));
  ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
  ScsConeWork *cw;
  Newton_stats stats;
  scs_float *x, *x0, *p, err;
  scs_int c, i, n, m = 0, off = 0, status = 0;
#ifdef SCS_FORCE_PSD_FALLBACK
  scs_int fallbacks = SCS(psd_fallbacks);
#endif
  for (c = 0; c < 2; ++c) {
    m += 2 + d[c] * (d[c] + 1) / 2 + 1 + nuc_m[c] * nuc_n[c] + 1 +
         sl_n[c] * (sl_n[c] + 1) / 2;
  }
  x = (scs_float *)scs_calloc(m, sizeof(scs_float));
  x0 = (scs_float *)scs_calloc(m, sizeof(scs_float));
  p = (scs_float *)scs_calloc(m, sizeof(scs_float));

  /* the points to project in x, their projections in p */
  for (c = 0; c < 2; ++c) {
    bool warm = false;
    n = d[c];
    for (i = 0; i < n; ++i)
      val[i] = three_values(ev_d, i, n);
    x[off] = -1.;
    x[off + 1] = 1.;
    known_spectrum(A, n, n, val);
    sym_to_svec(A, n, &x[off + 2]);
    status |= SCS(log_cone_proj_wrapper)(-1., 1., val, pr, n, work, &stats,
                                         &warm);
    p[off] = pr[0];
    p[off + 1] = pr[1];
    known_spectrum(A, n, n, &pr[2]);
    off += 2 + sym_to_svec(A, n, &p[off + 2]);
  }
  for (c = 0; c < 2; ++c) {
    n = nuc_n[c];
    for (i = 0; i < n; ++i)
      val[i] = three_values(sv, i, n);
    x[off] = 1.;
    known_spectrum(&x[off + 1], nuc_m[c], n, val);
    status |= SCS(ell1_cone_proj_sorted)(1., val, pr, n);
    p[off] = pr[0];
    known_spectrum(&p[off + 1], nuc_m[c], n, &pr[1]);
    off += 1 + nuc_m[c] * n;
  }
  for (c = 0; c < 2; ++c) {
    n = sl_n[c];
    for (i = 0; i < n; ++i)
      val[i] = three_values(ev_sl, i, n);
    t = x[off] = 1.;
    known_spectrum(A, n, n, val);
    sym_to_svec(A, n, &x[off + 1]);
    status |= SCS(proj_sum_largest_cone_sorted)(&t, val, n, sl_k[c]);
    p[off] = t;
    known_spectrum(A, n, n, val);
    off += 1 + sym_to_svec(A, n, &p[off + 1]);
  }
  mu_assert("spectral_known_spectrum: vector projection failed", status == 0);
  mu_assert("spectral_known_spectrum: wrong length", off == m);
  mu_assert("spectral_known_spectrum: the points should be outside the cones",
            SCS(norm_inf_diff)(x, p, m) > 0.1);

  k->dsize = 2;
  k->d = d;
  k->nucsize = 2;
  k->nuc_m = nuc_m;
  k->nuc_n = nuc_n;
  k->sl_size = 2;
  k->sl_n = sl_n;
  k->sl_k = sl_k;
  cw = SCS(init_cone)(k, m);
  mu_assert("spectral_known_spectrum: cone init failed", cw);
  /* proj_dual_cone(y) is y + P(-y), so P(x) is proj_dual_cone(-x) + x */
  for (i = 0; i < m; ++i)
    x0[i] = -x[i];
  status = SCS(proj_dual_cone)(x0, cw, SCS_NULL, SCS_NULL);
  SCS(finish_cone)(cw);
  mu_assert("spectral_known_spectrum: projection failed", status == 0);
  for (i = 0; i < m; ++i)
    x0[i] += x[i];
  err = SCS(norm_inf_diff)(x0, p, m);
  scs_printf("test_spectral_known_spectrum: largest error %.2e\n", err);
  scs_free(A);
  scs_free(k);
  scs_free(x);
  scs_free(x0);
  scs_free(p);
  /* The entries are up to 3, and a wrong decomposition is off by about that
   * much. The nuclear and sum-of-largest projections agree to about 1e-15, the
   * logdet ones to about 1e-6: their inner Newton solve stops there. */
  mu_assert_less("spectral_known_spectrum: projection off", err, 1e-4);
#ifdef SCS_FORCE_PSD_FALLBACK
  mu_assert("spectral_known_spectrum: SCS_FORCE_PSD_FALLBACK set, but not "
            "every cone fell back",
            SCS(psd_fallbacks) == fallbacks + 6);
#endif
  return 0;
}

/* syevd needs a work array of 1 + 6n + 2n^2 entries and gesdd one of about
 * 4n^2, which overflow a 32-bit LAPACK integer for n = 32767: setup must fail
 * then, before LAPACK is called and before the matrices are allocated */
static const char *test_spectral_lapack_int_overflow(void) {
  scs_int n[] = {32767}, one[] = {1};
  ScsCone *k;
  ScsConeWork *cw;
  if (SCS_BLAS_INT_MAX > 2147483647.) {
    scs_printf("skipping: LAPACK integers of more than 32 bits\n");
    return mu_skipped;
  }
  /* m only sizes a buffer that a failed setup never uses, as in
   * test_psd_lapack_int_overflow */
  k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
  k->dsize = 1;
  k->d = n;
  cw = SCS(init_cone)(k, 1);
  mu_assert("spectral_lapack_int_overflow: logdet cone set up", !cw);
  memset(k, 0, sizeof(ScsCone));
  k->sl_size = 1;
  k->sl_n = n;
  k->sl_k = one;
  cw = SCS(init_cone)(k, 1);
  mu_assert("spectral_lapack_int_overflow: sum-of-largest cone set up", !cw);
  memset(k, 0, sizeof(ScsCone));
  k->nucsize = 1;
  k->nuc_m = n;
  k->nuc_n = n;
  cw = SCS(init_cone)(k, 1);
  mu_assert("spectral_lapack_int_overflow: nuclear norm cone set up", !cw);
  scs_free(k);
  return 0;
}
