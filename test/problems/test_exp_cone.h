#include "glbopts.h"
#include "linalg.h"
#include "minunit.h"
#include "scs.h"

/* Forward declare exponential cone projection routine.
 * Implemented in exp_cone.c.
 */
scs_float SCS(proj_pd_exp_cone)(scs_float *v0, scs_int primal);

static scs_int _run_exp_cone_test(scs_float *v0, scs_float *vp_true,
                                  scs_float *vd_true) {
  scs_int success = 1;
  scs_float vp[3], vd[3];
  const scs_float TOL = 1e-6;

  memcpy(vp, v0, 3 * sizeof(scs_float));
  memcpy(vd, v0, 3 * sizeof(scs_float));

  /* inefficient, but just for testing */
  SCS(proj_pd_exp_cone)(vp, 1);
  SCS(proj_pd_exp_cone)(vd, 0);

  scs_printf("*******************************\n");
  scs_printf("v0: (%f, %f, %f)\n", v0[0], v0[1], v0[2]);
  scs_printf("vp: (%f, %f, %f)\n", vp[0], vp[1], vp[2]);
  scs_printf("vp_true: (%f, %f, %f)\n", vp_true[0], vp_true[1], vp_true[2]);
  scs_printf("vd: (%f, %f, %f)\n", vd[0], vd[1], vd[2]);
  scs_printf("vd_true: (%f, %f, %f)\n", vd_true[0], vd_true[1], vd_true[2]);

  success &= (SCS(norm_diff)(vp, vp_true, 3) <= TOL);
  success &= (SCS(norm_diff)(vd, vd_true, 3) <= TOL);
  /* Moreau decomposition holds only for polar */
  /*
  success &= (SCS(dot)(vp, vd, 3) <= TOL);
  success &= (ABS(v0[0] - vp[0] + vd[0]) <= TOL);
  success &= (ABS(v0[1] - vp[1] + vd[1]) <= TOL);
  success &= (ABS(v0[2] - vp[2] + vd[2]) <= TOL);
  */

  if (!success) {
    scs_printf("Failed.\n");
  }

  return success;
}

static const char *test_exp_cone(void) {
  scs_int success = 1;
  scs_int i;
  /* test points */
  scs_float v0[6][3] = {
      {1, 2, 3},
      {0.14814832, 1.04294573, 0.67905585},
      {-0.78301134, 1.82790084, -1.05417044},
      {1.3282585, -0.43277314, 1.7468072},
      {0.67905585, 0.14814832, 1.04294573},
      {0.50210027, 0.12314491, -1.77568921},
  };
  /* primal projections */
  scs_float vp[6][3] = {
      {0.8899428, 1.94041881, 3.06957226},
      {-0.02001571, 0.8709169, 0.85112944},
      {-1.17415616, 0.9567094, 0.280399},
      {0.53160512, 0.2804836, 1.86652094},
      {0.38322814, 0.27086569, 1.11482228},
      {0., 0., 0.},
  };
  /* dual projections */
  scs_float vd[6][3] = {
      {-0., 2., 3.},
      {-0., 1.04294573, 0.67905585},
      {-0.68541419, 1.85424082, 0.01685653},
      {-0.02277033, -0.12164823, 1.75085347},
      {-0., 0.14814832, 1.04294573},
      {-0., 0.12314491, -0.},
  };

  for (i = 0; i < 6; ++i) {
    success &= _run_exp_cone_test(v0[i], vp[i], vd[i]);
  }
  mu_assert("test_exp_cone: Failure", success);
  return 0;
}

/* Check primal membership in K_exp = cl{(r, s, t) : s > 0, s*exp(r/s) <= t} */
static scs_int exp_in_primal(const scs_float *v, scs_float tol) {
  if (v[1] > tol) {
    return v[1] * EXPF(v[0] / v[1]) <= v[2] + tol;
  }
  return v[0] <= tol && v[1] >= -tol && v[2] >= -tol;
}

/* Check dual membership in K_exp* = cl{(u, v, w) : u < 0, -u*exp(v/u-1) <= w} */
static scs_int exp_in_dual(const scs_float *v, scs_float tol) {
  if (v[0] < -tol) {
    return -v[0] * EXPF(v[1] / v[0] - 1.0) <= v[2] + tol;
  }
  return v[0] <= tol && v[1] >= -tol && v[2] >= -tol;
}

/* Projections of large vectors, of the zero vector and of hard points.
 *
 * Large vectors: h (hfun_fd) grows with |v|, and once |h| reaches
 * EXP_CONE_INFINITY_VALUE (1e15) Newton's method stops at its first step.
 * Before the fix it took that stop for convergence and used the midpoint of
 * the search bracket as the root, which put the projection of v scaled by
 * 1e16 up to 13% (relative) away from 1e16 times the projection of v. Now
 * any stop other than convergence falls back to the binary search, which is
 * accurate to about 2e-12 here in double precision and 4e-7 in single. The
 * tolerance sits orders of magnitude from both.
 *
 * Small vectors are not checked: the projection accepts its cheap heuristic
 * answer when that is within an absolute tolerance (TOL = 1e-8) of v, so a
 * vector of norm 1e-9 is projected only to about that absolute accuracy. */
static const char *test_exp_cone_scale_and_fallback(void) {
  scs_float v0[6][3] = {
      {1, 2, 3},
      {0.14814832, 1.04294573, 0.67905585},
      {-0.78301134, 1.82790084, -1.05417044},
      {1.3282585, -0.43277314, 1.7468072},
      {0.67905585, 0.14814832, 1.04294573},
      {0.50210027, 0.12314491, -1.77568921},
  };
  /* large enough that |h| >= 1e15 at Newton's first step, small enough that
   * squared distances stay finite in single precision */
  const scs_float s = 1e16;
  scs_float fallback_pts[][3] = {
      {1e-3, -1.0, 0.5},
      {0.05, -1.0, 0.2},
      {1e-4, 1.0, -0.5},
      {0.5, 0.5, -10.0},
      {1e-6, -1.0, 1.0},
      {-1.0, 1e-6, 1.0},
  };
  scs_int n_fb = (scs_int)(sizeof(fallback_pts) / sizeof(fallback_pts[0]));
  scs_int i, j;
  scs_float rel_tol = VERIFY_TOL(1e-6, 1e-4);

  /* 1. Zero vector */
  for (j = 0; j < 2; ++j) {
    scs_float z[3] = {0.0, 0.0, 0.0};
    scs_float d = SCS(proj_pd_exp_cone)(z, j);
    mu_assert("exp_cone zero: non-zero dist", d == 0.0);
    mu_assert("exp_cone zero: non-zero output",
              z[0] == 0.0 && z[1] == 0.0 && z[2] == 0.0);
  }

  /* 2. Large vectors (1e16): v scaled must project to the scaled projection */
  for (i = 0; i < 6; ++i) {
    scs_float vp_ref[3], vd_ref[3], dp_ref, dd_ref;
    scs_float vp_s[3], vd_s[3], dp_s, dd_s;
    memcpy(vp_ref, v0[i], 3 * sizeof(scs_float));
    memcpy(vd_ref, v0[i], 3 * sizeof(scs_float));
    dp_ref = SCS(proj_pd_exp_cone)(vp_ref, 1);
    dd_ref = SCS(proj_pd_exp_cone)(vd_ref, 0);

    for (j = 0; j < 3; ++j) {
      vp_s[j] = s * v0[i][j];
      vd_s[j] = s * v0[i][j];
    }
    dp_s = SCS(proj_pd_exp_cone)(vp_s, 1);
    dd_s = SCS(proj_pd_exp_cone)(vd_s, 0);

    mu_assert("exp_cone scale: non-finite primal output",
              isfinite(dp_s) && isfinite(vp_s[0]) && isfinite(vp_s[1]) &&
                  isfinite(vp_s[2]));
    mu_assert("exp_cone scale: non-finite dual output",
              isfinite(dd_s) && isfinite(vd_s[0]) && isfinite(vd_s[1]) &&
                  isfinite(vd_s[2]));
    mu_assert_less("exp_cone scale: primal dist mismatch",
                   ABS(dp_s - s * dp_ref), rel_tol * s * (1.0 + dp_ref));
    mu_assert_less("exp_cone scale: dual dist mismatch",
                   ABS(dd_s - s * dd_ref), rel_tol * s * (1.0 + dd_ref));
    for (j = 0; j < 3; ++j) {
      mu_assert_less("exp_cone scale: primal vec mismatch",
                     ABS(vp_s[j] - s * vp_ref[j]),
                     rel_tol * s * (1.0 + ABS(vp_ref[j])));
      mu_assert_less("exp_cone scale: dual vec mismatch",
                     ABS(vd_s[j] - s * vd_ref[j]),
                     rel_tol * s * (1.0 + ABS(vd_ref[j])));
    }
  }

  /* 3. Hard points (tiny or mixed-sign components): verify the Moreau
   * decomposition v = vp - vd, <vp, vd> = 0, and cone memberships. These
   * points do not reach the fallback; the tolerance only has to catch a wrong
   * projection, so it sits far above rounding (errors here are at most about
   * 4e-11 in double and 6e-8 in single precision). */
  for (i = 0; i < n_fb; ++i) {
    scs_float v[3], vp[3], vd[3], dp, dd, nrm, tol;
    memcpy(v, fallback_pts[i], 3 * sizeof(scs_float));
    memcpy(vp, v, 3 * sizeof(scs_float));
    for (j = 0; j < 3; ++j)
      vd[j] = -v[j];
    dp = SCS(proj_pd_exp_cone)(vp, 1);
    dd = SCS(proj_pd_exp_cone)(vd, 0);
    nrm = SCS(norm_2)(v, 3);
    tol = VERIFY_TOL(1e-6, 1e-4) * MAX(1.0, nrm);

    mu_assert("exp_cone fallback: non-finite output",
              isfinite(dp) && isfinite(dd));
    mu_assert("exp_cone fallback: vp not in K_exp", exp_in_primal(vp, tol));
    mu_assert("exp_cone fallback: vd not in K_exp*", exp_in_dual(vd, tol));
    mu_assert_less("exp_cone fallback: Moreau split error",
                   SCS(norm_diff)(vp, v, 3) - dp, tol);
    for (j = 0; j < 3; ++j) {
      mu_assert_less("exp_cone fallback: v != vp - vd",
                     ABS(v[j] - (vp[j] - vd[j])), tol);
    }
    mu_assert_less("exp_cone fallback: <vp, vd> != 0",
                   ABS(SCS(dot)(vp, vd, 3)), tol * nrm);
  }
  return 0;
}
