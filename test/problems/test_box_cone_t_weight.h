#include "glbopts.h"
#include "minunit.h"
#include "problem_utils.h"
#include "scs.h"
#include "util.h"

/*
 * The box cone's first entry t is weighted nearly like an equality row: its
 * R_y entry is 1 / (BOX_T_RY_FACTOR * scale), with BOX_T_RY_FACTOR 300 against
 * the zero cone's ZERO_CONE_RY_FACTOR of 1000, where every other row outside
 * the zero cone gets 1 / scale (SCS(set_r_y), glbopts.h). With
 * adaptive_diag_scale each row's entry is further divided by its own
 * multiplier.
 *
 * In the box cone's usual form, l <= a'x <= u written as (1, b - A x) in
 * {(t, s) : t l <= s <= t u}, the row of A for t is zero and its entry of b
 * is 1 (and b - A x = a'x on the other rows), so the row says t = 1.
 * Weighted like an inequality row, t could stop off 1 by about SCS's primal
 * tolerance, eps (1 + ||A x||), and every bound is then met only up to
 * |t - 1| times the bound. The t row's own stopping test
 * (box_t_row_converged in src/scs.c) now holds |t - 1| to
 * eps_abs + eps_rel max(1, t) at a solved stop whatever the weight; the
 * weight decides how much closer to 1 t is by then.
 *
 * The problems are built from HS76 (Hock and Schittkowski, test problem 76),
 * a convex QP in 4 variables:
 *
 *   minimize    x1^2 + x2^2 / 2 + x3^2 + x4^2 / 2 - x1 x3 + x3 x4
 *               - x1 - 3 x2 + x3 - x4
 *   subject to  x1 + 2 x2 + x3 + x4 <= 5
 *               3 x1 + x2 + 2 x3 - x4 <= 4
 *               x2 + 4 x3 >= 1.5
 *               x >= 0,
 *
 * with optimal value -103 / 22 = -4.6818... at x = (3, 23, 0, 6) / 11, where
 * the first constraint and x3 >= 0 are the active ones.
 */

#define HS76_OPT ((scs_float)(-103. / 22.))

/* the three forms of HS76 below, m = 8 rows each */
enum hs76_form {
  /* as a QP benchmark harness poses it: every row in one box cone,
   * bsize = 8. Row 0 is t (A row zero, b = 1), rows 1 to 7 hold a'x for the
   * seven constraints, with their bounds in bl, bu. */
  HS76_BOX,
  /* the first constraint, active at the optimum, as an equality (row 0, a
   * zero-cone row), then a box cone of size 7: t is row 1, rows 2 to 7 hold
   * the other six constraints. */
  HS76_ZERO_BOX,
  /* no box cone with bounds: the first constraint as an equality, the other
   * six as nonnegative rows, and row 7 a box cone of size 1 (t >= 0 alone,
   * A row zero, b = 1), which has no bounds and is weighted like a
   * nonnegative row. */
  HS76_NO_BOX
};

/* P (upper triangle) and c of HS76 */
static scs_float hs76_Px[] = {2., 1., -1., 2., 1., 1.};
static scs_int hs76_Pi[] = {0, 1, 0, 2, 2, 3};
static scs_int hs76_Pp[] = {0, 1, 2, 4, 6};
static scs_float hs76_c[] = {-1., -3., 1., -1.};
/* A has 14 nonzeros in every form, 3, 4, 4 and 3 per column */
static scs_int hs76_Ap[] = {0, 3, 7, 11, 14};

/* A x + s = b, s in K. In the box forms a box row reads s_j = a_j'x (row of A
 * -a_j, b_j = 0) and the equality row a_1'x = 5 (row of A a_1, b = 5). */
static scs_float hs76_box_Ax[] = {-1., -3., -1., -2., -1., -1., -1.,
                                  -1., -2., -4., -1., -1., 1.,  -1.};
static scs_int hs76_box_Ai[] = {1, 2, 4, 1, 2, 3, 5, 1, 2, 3, 6, 1, 2, 7};
static scs_float hs76_box_b[] = {1., 0., 0., 0., 0., 0., 0., 0.};
static scs_float hs76_box_bl[] = {-INFINITY, -INFINITY, 1.5, 0., 0., 0., 0.};
static scs_float hs76_box_bu[] = {5.,       4.,       INFINITY, INFINITY,
                                  INFINITY, INFINITY, INFINITY};

static scs_float hs76_zero_box_Ax[] = {1., -3., -1., 2., -1., -1., -1.,
                                       1., -2., -4., -1., 1., 1.,  -1.};
static scs_int hs76_zero_box_Ai[] = {0, 2, 4, 0, 2, 3, 5, 0, 2, 3, 6, 0, 2, 7};
static scs_float hs76_zero_box_b[] = {5., 1., 0., 0., 0., 0., 0., 0.};
static scs_float hs76_zero_box_bl[] = {-INFINITY, 1.5, 0., 0., 0., 0.};
static scs_float hs76_zero_box_bu[] = {4.,       INFINITY, INFINITY,
                                       INFINITY, INFINITY, INFINITY};

/* nonnegative rows s = b - A x >= 0: 4 - (3 x1 + x2 + 2 x3 - x4),
 * x2 + 4 x3 - 1.5 and x itself; row 7 is s = 1 */
static scs_float hs76_no_box_Ax[] = {1., 3., -1., 2., 1., -1., -1.,
                                     1., 2., -4., -1., 1., -1., -1.};
static scs_int hs76_no_box_Ai[] = {0, 1, 3, 0, 1, 2, 4, 0, 1, 2, 5, 0, 1, 6};
static scs_float hs76_no_box_b[] = {5., 4., -1.5, 0., 0., 0., 0., 1.};

/* Point d and k at HS76 in the given form; d->A comes from scs_calloc and the
 * caller frees it, everything else is static. */
static void hs76_set(ScsData *d, ScsCone *k, enum hs76_form form) {
  ScsMatrix *A = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
  ScsMatrix *P = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
  memset(k, 0, sizeof(*k));
  A->m = 8;
  A->n = 4;
  A->p = hs76_Ap;
  P->m = 4;
  P->n = 4;
  P->x = hs76_Px;
  P->i = hs76_Pi;
  P->p = hs76_Pp;
  d->m = 8;
  d->n = 4;
  d->A = A;
  d->P = P;
  d->c = hs76_c;
  switch (form) {
  case HS76_BOX:
    A->x = hs76_box_Ax;
    A->i = hs76_box_Ai;
    d->b = hs76_box_b;
    k->bsize = 8;
    k->bl = hs76_box_bl;
    k->bu = hs76_box_bu;
    break;
  case HS76_ZERO_BOX:
    A->x = hs76_zero_box_Ax;
    A->i = hs76_zero_box_Ai;
    d->b = hs76_zero_box_b;
    k->z = 1;
    k->bsize = 7;
    k->bl = hs76_zero_box_bl;
    k->bu = hs76_zero_box_bu;
    break;
  case HS76_NO_BOX:
    A->x = hs76_no_box_Ax;
    A->i = hs76_no_box_Ai;
    d->b = hs76_no_box_b;
    k->z = 1;
    k->l = 6;
    k->bsize = 1;
    break;
  }
}

/* Check every R_y entry of the workspace against its weight: rho_y_i times
 * scale times row i's multiplier must be 1 / ZERO_CONE_RY_FACTOR for a
 * zero-cone row, 1 / BOX_T_RY_FACTOR for the t entry of a box cone of size 2
 * or more, and 1 for every other row. The three weights differ by a factor
 * of at least 1000 / 300 = 3.3, so a row given another row's weight fails
 * by far more than the relative tolerance of 1e-3, which only has to absorb
 * roundoff. */
static const char *check_r_y_weights(const ScsWork *w, const ScsCone *k,
                                     const char *when) {
  scs_int i, n = w->d->n, m = w->d->m;
  scs_int t_row = (k->bsize > 1) ? k->z + k->l : -1;
  for (i = 0; i < m; ++i) {
    scs_float mult = w->scale_mults ? w->scale_mults[i] : 1.;
    scs_float base = w->diag_r[n + i] * w->stgs->scale * mult;
    scs_float want = 1., one = 1.;
    if (i < k->z) {
      want = (scs_float)(1. / ZERO_CONE_RY_FACTOR);
    } else if (i == t_row) {
      want = (scs_float)(1. / BOX_T_RY_FACTOR);
    }
    if (ABS(base / want - one) > 1e-3) {
      scs_printf("%s: row %li: rho_y * scale * multiplier = %.6e, expected "
                 "%.6e (scale %.3e, multiplier %.3e)\n",
                 when, (long)i, base, want, w->stgs->scale, mult);
      return "R_y entry does not match its cone's weight";
    }
  }
  return SCS_NULL;
}

/* R_y of each form at setup and after scale updates. The solve starts from
 * scale = 1e-5, three orders of magnitude below where this problem settles
 * (about 1e-2), so the first update (after RESCALING_MIN_ITERS iterations) is
 * certain; eps is set beyond reach after setup (in single precision too) so
 * that the solve runs long enough to make it. */
static const char *r_y_weights_one(enum hs76_form form, const char *name) {
  ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
  ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
  ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
  ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
  ScsInfo info = {0};
  ScsWork *w;
  const char *fail = SCS_NULL;

  hs76_set(d, k, form);
  scs_set_default_settings(stgs);
  stgs->verbose = 0;
  stgs->scale = 1e-5;
  stgs->adaptive_diag_scale = 1;

  w = scs_init(d, k, stgs);
  if (!w) {
    fail = "scs_init returned NULL";
  } else {
    fail = check_r_y_weights(w, k, name);
    if (!fail) {
      w->stgs->eps_abs = 1e-12;
      w->stgs->eps_rel = 1e-12;
      w->stgs->max_iters = 400;
      scs_solve(w, sol, &info, 0);
      scs_printf("%s: %li iterations, %li scale updates, final scale %.3e\n",
                 name, (long)info.iter, (long)info.scale_updates,
                 w->stgs->scale);
      if (info.scale_updates < 1) {
        fail = "no scale update, the check after updates is vacuous";
      } else {
        fail = check_r_y_weights(w, k, name);
      }
    }
    scs_finish(w);
  }

  SCS(free_sol)(sol);
  scs_free(d->A);
  scs_free(d->P);
  scs_free(d);
  scs_free(k);
  scs_free(stgs);
  return fail;
}

/* The box cone's t entry gets its weight, 1 / BOX_T_RY_FACTOR, at setup and
 * after scale updates, and every other row keeps its own. */
static const char *test_box_t_weight_r_y(void) {
  return r_y_weights_one(HS76_ZERO_BOX, "test_box_t_weight_r_y");
}

/* Without a box cone with bounds (a box cone of size 1 included) every R_y
 * entry is what it was before the box t entry got its weight. */
static const char *test_box_t_weight_no_box(void) {
  return r_y_weights_one(HS76_NO_BOX, "test_box_t_weight_no_box");
}

/* HS76 as a benchmark suite poses it, every row in a box cone, at eps 1e-3: a
 * test of t's weight. The t row's own stopping test allows |t - 1| up to about
 * 2e-3 at this eps and does not bind here (at factors 300, 1000 and 1 every
 * run below is the same with it off). With BOX_T_RY_FACTOR at 300, SCS stops
 * at 25 iterations (50 with CG in single precision) with |t - 1| from 3.7e-6
 * to 6.8e-6, and at 1000 with |t - 1| at most 2.3e-6. Weighted like an
 * inequality row (factor 1, as in SCS 3.3), it stops at 50 iterations with
 * |t - 1| from 4.0e-4 to 4.5e-4 and the largest bound violation 2.2e-3 to
 * 2.5e-3. The test asks for |t - 1| below 5e-5: more than 7 times the largest
 * at 300, and 8 times below the smallest at factor 1. Measured with clang on
 * macOS arm64 (QDLDL, CG and Accelerate's sparse LDL; double with and without
 * LAPACK, single without) and with gcc-16 on macOS and gcc 13 on Linux arm64
 * (QDLDL and CG without LAPACK, double and single), each at the default scale
 * and 1 and 2 ulps either side of it (factors 1 and 1000: not Accelerate's
 * sparse LDL without LAPACK). SCS checks convergence every CONVERGED_INTERVAL
 * (25) iterations, so 300 stops at the first check and factor 1 at the second;
 * where 300 also stops at the second (CG, single precision), |t - 1| is at
 * most 6.2e-6 there.
 *
 * It catches weights well below 300, not 300 exactly (check_r_y_weights
 * does that): with the factor at 10, |t - 1| was 5.3e-5 to 7.4e-5, just over
 * the bound; at 30, over it only with CG without LAPACK in double (5.1e-5);
 * at 100, at most 1.7e-5 (macOS clang, QDLDL and CG, double with and without
 * LAPACK, single without). It also fails if the factor is made far too
 * large, except with CG in double precision and from one start with CG in
 * single precision: at 1e12, from every start above, QDLDL and Accelerate's
 * sparse LDL do not solve this problem within 1,000,000 iterations, while CG
 * in double precision solves it in 425 to 725 iterations (macOS clang:
 * double with and without LAPACK, single without; gcc-16: double). CG in
 * single precision (macOS clang, without LAPACK) solved it from the start one
 * ulp below the default scale, in 597,900 iterations, and ran to the default
 * max_iters, 1,000,000, from the other four. At this eps the objective stops
 * up to 3.0e-3 from the optimum at 300, above SOL_TOL in double precision,
 * so the test does not compare it with HS76_OPT; verify_solution_correct
 * checks the residuals and the gap against eps. */
static const char *test_box_t_weight_stop(void) {
  ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
  ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
  ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
  ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
  ScsInfo info = {0};
  scs_int exitflag, j;
  scs_float t_err, viol = 0., one = 1.;
  const char *fail;
  /* the seven constraints a'x in [l, u] of HS76 */
  static const scs_float a[7][4] = {{1., 2., 1., 1.}, {3., 1., 2., -1.},
                                    {0., 1., 4., 0.}, {1., 0., 0., 0.},
                                    {0., 1., 0., 0.}, {0., 0., 1., 0.},
                                    {0., 0., 0., 1.}};

  hs76_set(d, k, HS76_BOX);
  scs_set_default_settings(stgs);
  stgs->eps_abs = 1e-3;
  stgs->eps_rel = 1e-3;
  stgs->verbose = 0;

  exitflag = scs(d, k, stgs, sol, &info);

  /* t is s[0]; s is returned with tau divided out */
  t_err = ABS(sol->s[0] - one);
  for (j = 0; j < 7; ++j) {
    scs_float ax = a[j][0] * sol->x[0] + a[j][1] * sol->x[1] +
                   a[j][2] * sol->x[2] + a[j][3] * sol->x[3];
    viol = MAX(viol,
               MAX(hs76_box_bl[j] - ax, 0.) + MAX(ax - hs76_box_bu[j], 0.));
  }
  scs_printf("test_box_t_weight_stop: %li iterations, |t - 1| = %.3e, largest "
             "bound violation %.3e, objective error %.3e\n",
             (long)info.iter, t_err, viol, ABS(info.pobj - HS76_OPT));

  mu_assert("test_box_t_weight_stop: expected SCS_SOLVED",
            exitflag == SCS_SOLVED);
  mu_assert_less("test_box_t_weight_stop: |t - 1| at the stop", t_err, 5e-5);
  fail = verify_solution_correct(d, k, stgs, &info, sol, exitflag);

  SCS(free_sol)(sol);
  scs_free(d->A);
  scs_free(d->P);
  scs_free(d);
  scs_free(k);
  scs_free(stgs);
  return fail;
}

/* The box cone's t row must pass SCS's primal test on its own terms, not only
 * as part of the whole residual (has_converged, box_t_row_converged). HS76 in
 * the box form above, with one more box row, s = 1e4 (x1 + x2 + x3 + x4) <=
 * 1e6, which is never active (the optimum has x1 + x2 + x3 + x4 = 32 / 11): it
 * makes ||A x|| about 2.9e4, so the whole residual is allowed about 2.9e4 times
 * eps (about 290 at eps 1e-2), while the t row's own entries are of order 1. At
 * eps 1e-2 and the default scale, judged only by the whole residual, SCS
 * stopped at 125 to 175 iterations with t = 1 + 0.052 to 1 + 0.44, 2.5 to 18
 * times the t row's allowance of about 2e-2, and the objective 0.078 to 0.58
 * below the optimum of -4.68 (double precision: macOS arm64 clang with QDLDL
 * and CG, with and without LAPACK, and Accelerate's sparse LDL with LAPACK;
 * gcc-16 with QDLDL and CG without LAPACK, and the same with gcc 13 on Linux
 * arm64). At 1 and 2 ulps either side of the default scale it failed the
 * row's test in 27 of the 28 macOS runs; CG without LAPACK (clang) 1 ulp below
 * stopped at t = 1 + 0.014. With the row's own test, at the default scale,
 * the same builds and Accelerate's sparse LDL without LAPACK stop at 200 to
 * 250 iterations with t within 1.7e-2 of 1. In single precision (QDLDL and
 * CG without LAPACK; clang, gcc-16 and Linux gcc) SCS met the row's test
 * without the check at the default scale and at 1 and 2 ulps either side
 * (t within 5.4e-3 of 1, at most 0.27 of the allowance), so there the test
 * cannot tell the two apart. Measured with BOX_T_RY_FACTOR at 300. The test
 * checks the row's own inequality at the returned point, which the stopping
 * test guarantees on every platform, with 1% slack for the rounding of
 * recomputing it here. */
static const char *test_box_t_row_check(void) {
  ScsCone *k = (ScsCone *)scs_calloc(1, sizeof(ScsCone));
  ScsData *d = (ScsData *)scs_calloc(1, sizeof(ScsData));
  ScsSettings *stgs = (ScsSettings *)scs_calloc(1, sizeof(ScsSettings));
  ScsSolution *sol = (ScsSolution *)scs_calloc(1, sizeof(ScsSolution));
  ScsMatrix *A = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
  ScsMatrix *P = (ScsMatrix *)scs_calloc(1, sizeof(ScsMatrix));
  ScsInfo info = {0};
  scs_int exitflag;
  scs_float res_t, allow_t, one = 1.;
  const scs_float big = 1e4, eps = 1e-2;
  /* rows 0 to 7 as HS76_BOX; row 8 holds -big in every column */
  scs_float Ax[18] = {-1., -3., -1., 0., -2., -1., -1., -1., 0.,
                      -1., -2., -4., -1., 0., -1., 1.,  -1., 0.};
  scs_int Ai[18] = {1, 2, 4, 8, 1, 2, 3, 5, 8, 1, 2, 3, 6, 8, 1, 2, 7, 8};
  scs_int Ap[5] = {0, 4, 9, 14, 18};
  scs_float b[9] = {1., 0., 0., 0., 0., 0., 0., 0., 0.};
  scs_float bl[8] = {-INFINITY, -INFINITY, 1.5, 0., 0., 0., 0., -INFINITY};
  scs_float bu[8] = {5.,       4.,       INFINITY, INFINITY,
                     INFINITY, INFINITY, INFINITY, 100. * big};
  scs_int j;
  for (j = 0; j < 4; ++j) {
    Ax[Ap[j + 1] - 1] = -big;
  }
  A->x = Ax;
  A->i = Ai;
  A->p = Ap;
  A->m = 9;
  A->n = 4;
  P->x = hs76_Px;
  P->i = hs76_Pi;
  P->p = hs76_Pp;
  P->m = 4;
  P->n = 4;
  d->m = 9;
  d->n = 4;
  d->A = A;
  d->P = P;
  d->b = b;
  d->c = hs76_c;
  k->bsize = 9;
  k->bl = bl;
  k->bu = bu;
  scs_set_default_settings(stgs);
  stgs->eps_abs = eps;
  stgs->eps_rel = eps;
  stgs->verbose = 0;

  exitflag = scs(d, k, stgs, sol, &info);

  /* row 0 of A is zero and b_0 = 1; s is returned with tau divided out */
  res_t = ABS(sol->s[0] - one);
  allow_t = eps + eps * MAX(one, ABS(sol->s[0]));
  scs_printf("test_box_t_row_check: %li iterations, t - 1 = %.3e, the t row's "
             "allowance %.3e, objective error %.3e\n",
             (long)info.iter, sol->s[0] - one, allow_t,
             ABS(info.pobj - HS76_OPT));

  mu_assert("test_box_t_row_check: expected SCS_SOLVED",
            exitflag == SCS_SOLVED);
  mu_assert_less("test_box_t_row_check: the t row's residual", res_t,
                 (scs_float)1.01 * allow_t);

  SCS(free_sol)(sol);
  scs_free(A);
  scs_free(P);
  scs_free(d);
  scs_free(k);
  scs_free(stgs);
  return SCS_NULL;
}
