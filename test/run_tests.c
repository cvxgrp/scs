/* Taken from http://www.jera.com/techinfo/jtns/jtn002.html */
#include <stdio.h>

#include "minunit.h"
#include "problem_utils.h"
#include "scs.h"

/* Include Tests */
#include "problems/degenerate.h"
#include "problems/dense_qp.h"
#include "problems/hs21_tiny_qp.h"
#include "problems/infeasible_lp.h"
#include "problems/issue_499.h"
#include "problems/infeasible_socp.h"
#include "problems/infeasible_tiny_qp.h"
#include "problems/lp_update.h"
#include "problems/qafiro_tiny_qp.h"
#include "problems/small_lp.h"
#include "problems/small_qp.h"
#include "problems/small_kkt_large_factor.h"
#include "problems/test_aa_vetted.h"
#include "problems/test_accum_by_atrans.h"
#include "problems/test_dual_exp_cone.h"
#include "problems/test_exp_cone.h"
#include "problems/test_g_accuracy.h"
#include "problems/test_inaccurate.h"
#include "problems/test_mixed_cones.h"
#include "problems/test_non_psd_p.h"
#include "problems/test_normalize_roundtrip.h"
#include "problems/test_power_cone.h"
#include "problems/test_root_plus.h"
#include "problems/test_soc_sizes.h"
#include "problems/test_solve_refine.h"
#include "problems/test_csv_log.h"
#include "problems/test_lin_sys_solve.h"
#include "problems/test_linsys_fixes.h"
#include "problems/test_refine_perturbed.h"
#include "problems/test_refine_certificate.h"
#include "problems/test_box_cone.h"
#include "problems/test_box_cone_t_weight.h"
#include "problems/test_box_proj.h"
#include "problems/test_core_audit.h"
#include "problems/test_deflation.h"
#include "problems/test_psd_n1.h"
#include "problems/test_solver_options.h"
#include "problems/test_time_limit_iter.h"
#include "problems/test_update_settings.h"
#include "problems/test_zero_cone.h"
#include "problems/unbounded_lp.h"
#include "problems/unbounded_socp.h"
#include "problems/unbounded_tiny_qp.h"

int tests_run = 0;
int tests_failed = 0;
int tests_skipped = 0;
const char *failed_tests[MU_MAX_FAILED_TESTS];
const char *skipped_tests[MU_MAX_FAILED_TESTS];
const char *const mu_skipped = "skipped";

/* Number of mu_run_test calls in all_tests() below. A build flag can compile a
 * test out, in which case _SKIP replaces it with a stub that reports itself
 * as skipped, and main() checks that run + skipped == MU_TOTAL_TESTS. A build
 * that silently loses tests therefore fails instead of printing ALL TESTS
 * PASSED. Bump this when adding a test. */
#define MU_TOTAL_TESTS 153

#define _SKIP(problem)                                                         \
  static const char *problem(void) { return mu_skipped; }

#if NO_VALIDATE == 0
#include "problems/test_validation.h"
#else
_SKIP(test_validation)
#endif

/* solve SDPs, requires blas / lapack */
#if defined(USE_LAPACK)
#include "problems/complex_PSD.h"
#include "problems/issue_531.h"
#include "problems/sd_and_complex_sd.h"
#include "problems/test_psd_metric.h"
#include "problems/test_psd_parallel.h"
#include "problems/test_psd_scale_updates.h"
#include "problems/test_psd_syevd.h"
#else
_SKIP(complex_PSD)
_SKIP(issue_531_proj)
_SKIP(issue_531)
_SKIP(sd_and_complex_sd)
_SKIP(test_psd_metric)
_SKIP(test_psd_metric_parallel_gamma_and_fallback)
_SKIP(test_psd_parallel)
_SKIP(test_psd_parallel_solve)
_SKIP(test_psd_serial_hold)
_SKIP(test_psd_serial_hold_solve)
_SKIP(test_psd_scale_updates)
_SKIP(test_psd_repeated_eigs)
_SKIP(test_complex_psd_repeated_eigs)
_SKIP(test_complex_psd_multiplet_solve)
_SKIP(test_psd_lapack_int_overflow)
_SKIP(test_psd_spectral_shared_work)
#endif

/* solve SDPs from data files, requires blas / lapack */
#if defined(USE_LAPACK) && NO_READ_WRITE == 0
#include "problems/rob_gauss_cov_est.h" /* tests writing to data file */
#else
_SKIP(rob_gauss_cov_est)
#endif

/* The problems stored in test/problems store their floats as doubles, and
 * SCS(read_data) refuses a file whose float size differs from the build's, so
 * single-precision builds cannot load them. */
#if defined(USE_LAPACK) && NO_READ_WRITE == 0 && !defined(SFLOAT)
#include "problems/issue_220.h"
#include "problems/random_prob.h"
#else
_SKIP(issue_220)
_SKIP(random_prob)
#endif

/* solve SDPs with spectral cones, requires blas / lapack. Not in single
 * precision: the inner Newton and interior-point solvers of these cones use
 * fixed tolerances of 1e-7 to 1e-14, which float arithmetic cannot reach, so
 * they run to their iteration limits inside every cone projection. Some
 * problems then fail and the rest take minutes. */
#if defined(USE_SPECTRAL_CONES) && !defined(SFLOAT)
#include "spectral_cones_problems/exp_design.h"
#include "spectral_cones_problems/graph_partitioning.h"
#include "spectral_cones_problems/robust_pca.h"
#include "spectral_cones_problems/several_logdet_cones.h"
#include "spectral_cones_problems/several_nuc_cone.h"
#include "spectral_cones_problems/several_sum_largest.h"
#include "spectral_cones_problems/test_ell1_cone.h"
#include "spectral_cones_problems/test_ell1_and_nuc.h"
#include "spectral_cones_problems/test_spectral_cones_fixes.h"
#include "spectral_cones_problems/test_spectral_lapack.h"
#include "spectral_cones_problems/test_spectral_metric_updates.h"
#else
_SKIP(exp_design)
_SKIP(robust_pca)
_SKIP(graph_partitioning)
_SKIP(several_sum_largest)
_SKIP(several_nuc_cone)
_SKIP(several_logdet_cones)
_SKIP(test_ell1_cone)
_SKIP(test_ell1_and_nuc)
_SKIP(test_sum_largest_large_scale)
_SKIP(test_logdet_warmstart_after_analytic)
_SKIP(test_log_cone_ipm_neg_zero)
_SKIP(test_ell1_cone_proj_direct)
_SKIP(test_spectral_metric_updates)
_SKIP(test_spectral_known_spectrum)
_SKIP(test_spectral_lapack_int_overflow)
#endif

/* problems from public benchmark collections (problems/benchmark/README.md);
 * the SDPs among them need blas / lapack, and the header leaves them out
 * without */
#include "problems/test_benchmark_problems.h"
#if !defined(USE_LAPACK)
_SKIP(bench_infp1)
_SKIP(bench_infd2)
_SKIP(bench_truss4)
_SKIP(bench_qap5)
#endif

/* solves problems from data files */
#if NO_READ_WRITE == 0
#include "problems/hs21_tiny_qp_rw.h"
#include "problems/test_rw_settings.h"
#include "problems/test_rw_zero_nnz.h"
#else
_SKIP(hs21_tiny_qp_rw)
_SKIP(test_rw_settings)
_SKIP(test_rw_zero_nnz)
#endif

/* stored as doubles too, see above */
#if NO_READ_WRITE == 0 && !defined(SFLOAT)
#include "problems/issue_140.h"
#include "problems/max_ent.h"
#include "problems/mpc_bug.h"
#else
_SKIP(issue_140)
_SKIP(max_ent)
_SKIP(mpc_bug)
#endif

static void all_tests(void) {
  mu_run_test(test_validation);
  mu_run_test(test_accum_by_atrans);
  mu_run_test(degenerate);
  mu_run_test(dense_qp);
  mu_run_test(small_lp);
  mu_run_test(small_qp);
  mu_run_test(small_kkt_large_factor);
  mu_run_test(lp_update);
  mu_run_test(test_g_accuracy);
  mu_run_test(test_g_accuracy_iteration);
  mu_run_test(test_g_rollback);
  mu_run_test(test_factor_rollback);
  mu_run_test(test_solve_refine_tight);
  mu_run_test(test_solve_refine_idle);
  mu_run_test(test_solve_refine_csv);
  mu_run_test(test_csv_log);
  mu_run_test(test_csv_header_columns);
  mu_run_test(test_solve_refine_correction);
  mu_run_test(test_lin_sys_solve);
  mu_run_test(test_form_kkt_unsorted_p);
  mu_run_test(test_pcg_breakdown);
  mu_run_test(test_csc_duplicates_summed);
  mu_run_test(test_eigcg_gram_factor);
  mu_run_test(test_eigcg_core);
  mu_run_test(test_lin_sys_deflation);
  mu_run_test(test_refine_perturbed);
  mu_run_test(test_refine_certificate);
  mu_run_test(rob_gauss_cov_est);
  mu_run_test(complex_PSD);
  mu_run_test(sd_and_complex_sd);
  mu_run_test(test_psd_metric);
  mu_run_test(test_psd_metric_parallel_gamma_and_fallback);
  mu_run_test(issue_531_proj);
  mu_run_test(issue_531);
  mu_run_test(test_psd_parallel);
  mu_run_test(test_psd_parallel_solve);
  mu_run_test(test_psd_serial_hold);
  mu_run_test(test_psd_serial_hold_solve);
  mu_run_test(test_psd_scale_updates);
  mu_run_test(test_psd_repeated_eigs);
  mu_run_test(test_complex_psd_repeated_eigs);
  mu_run_test(test_complex_psd_multiplet_solve);
  mu_run_test(test_psd_lapack_int_overflow);
  mu_run_test(test_psd_spectral_shared_work);
  mu_run_test(hs21_tiny_qp);
  mu_run_test(hs21_tiny_qp_rw);
  mu_run_test(test_rw_settings);
  mu_run_test(test_rw_zero_nnz);
  mu_run_test(qafiro_tiny_qp);
  mu_run_test(infeasible_tiny_qp);
  mu_run_test(infeasible_lp);
  mu_run_test(infeasible_socp);
  mu_run_test(unbounded_tiny_qp);
  mu_run_test(unbounded_lp);
  mu_run_test(unbounded_socp);
  mu_run_test(random_prob);
  mu_run_test(max_ent);
  mu_run_test(mpc_bug);
  mu_run_test(issue_140);
  mu_run_test(issue_220);
  mu_run_test(issue_499);
  mu_run_test(bench_infp1);
  mu_run_test(bench_infd2);
  mu_run_test(bench_truss4);
  mu_run_test(bench_qap5);
  mu_run_test(bench_galenet);
  mu_run_test(bench_itest2);
  mu_run_test(bench_cvxqp2_s);
  mu_run_test(bench_dualc1);
  mu_run_test(bench_gouldqp2);
  mu_run_test(test_exp_cone);
  mu_run_test(test_exp_cone_scale_and_fallback);
  mu_run_test(test_dual_exp_cone);
  mu_run_test(test_power_cone);
  mu_run_test(test_power_cone_p09);
  mu_run_test(test_dual_power_cone);
  mu_run_test(test_multi_power);
  mu_run_test(test_power_cone_infeasible);
  mu_run_test(test_power_cone_small_scale);
  mu_run_test(test_power_cone_proj_tiny_component);
  mu_run_test(test_power_cone_boundary_exponents);
  mu_run_test(test_soc_size1);
  mu_run_test(test_soc_size2);
  mu_run_test(test_soc_size3);
  mu_run_test(test_soc_size5);
  mu_run_test(test_multi_soc);
  mu_run_test(test_zero_cone);
  mu_run_test(test_box_cone_lp);
  mu_run_test(test_box_t_weight_r_y);
  mu_run_test(test_box_t_weight_no_box);
  mu_run_test(test_box_t_weight_stop);
  mu_run_test(test_box_t_row_check);
  mu_run_test(test_box_proj_kink_trap);
  mu_run_test(test_box_proj_optimality);
  mu_run_test(test_box_normalize_unscaled);
  mu_run_test(test_psd_n1);
  mu_run_test(test_solved_inaccurate);
  mu_run_test(test_infeasible_inaccurate);
  mu_run_test(test_unbounded_inaccurate);
  mu_run_test(test_max_iters_1);
  mu_run_test(test_indeterminate_at_limit);
  mu_run_test(test_nonfinite_at_limit);
  mu_run_test(test_adaptive_scale);
  mu_run_test(test_aa_vetted_structure);
  mu_run_test(test_aa_vetted_last_iter);
  mu_run_test(test_aa_vetted_repeat);
  mu_run_test(test_aa_vetted_huestis);
  mu_run_test(test_no_acceleration);
  mu_run_test(test_type2_acceleration);
  mu_run_test(test_aa_relaxation_sweep);
  mu_run_test(test_aa_regularization_sweep);
  mu_run_test(test_negative_lookback_rejected);
  mu_run_test(test_invalid_aa_relaxation_rejected);
  mu_run_test(test_pinned_negative_regularization_solves);
  mu_run_test(test_invalid_aa_regularization_rejected);
  mu_run_test(test_normalize_off);
  mu_run_test(test_normalize_roundtrip);
  mu_run_test(test_scs_version);
  mu_run_test(test_time_limit_secs);
  mu_run_test(test_default_max_iters);
  mu_run_test(test_time_limit_between_checks);
  mu_run_test(test_time_limit_csv_rows);
  mu_run_test(test_time_limit_unreached_same_iterates);
  mu_run_test(test_update_settings_time_limit);
  mu_run_test(test_update_settings_matches_init);
  mu_run_test(test_update_settings_refused);
  mu_run_test(test_update_settings_csv);
  mu_run_test(test_warm_start);
  mu_run_test(test_mixed_cones);
  mu_run_test(test_non_psd_p);
  mu_run_test(test_root_plus_equivalence);
  mu_run_test(test_norm_inf_nan);
  mu_run_test(test_aa_reject_lapack);
  mu_run_test(test_api_guards_and_comp_slack);
  mu_run_test(test_api_null_outputs);
  mu_run_test(test_failed_setup_keeps_listener);
  mu_run_test(test_normalize_roundtrip_lp);
  mu_run_test(test_normalize_roundtrip_qp);
  mu_run_test(exp_design);
  mu_run_test(robust_pca);
  mu_run_test(graph_partitioning);
  mu_run_test(several_sum_largest);
  mu_run_test(several_nuc_cone);
  mu_run_test(several_logdet_cones);
  mu_run_test(test_ell1_cone);
  mu_run_test(test_ell1_and_nuc);
  mu_run_test(test_sum_largest_large_scale);
  mu_run_test(test_logdet_warmstart_after_analytic);
  mu_run_test(test_log_cone_ipm_neg_zero);
  mu_run_test(test_ell1_cone_proj_direct);
  mu_run_test(test_spectral_metric_updates);
  mu_run_test(test_spectral_known_spectrum);
  mu_run_test(test_spectral_lapack_int_overflow);
}
int main(void) {
  int i;
  /* line buffer so that a slow or stuck test is visible in a piped CI log */
  setvbuf(stdout, NULL, _IOLBF, 0);
  all_tests();
  scs_printf("Tests run: %d, skipped: %d, total: %d\n", tests_run, tests_skipped,
             MU_TOTAL_TESTS);
#if defined(SCS_FORCE_PSD_FALLBACK) && defined(USE_LAPACK)
  /* The CI jobs built with this test-only flag check for this line, with a
   * count above 0: it is missing if the flag did not reach the tests, and the
   * tests do not link if it reached them but not the library (cones.c
   * defines the counter) */
  scs_printf("SCS_FORCE_PSD_FALLBACK: %ld PSD blocks (and spectral matrix "
             "cones) projected through syev / heev (gesvd)\n",
             (long)SCS(psd_fallbacks));
#endif
  if (tests_skipped > 0) {
    scs_printf("Skipped (not run in this build or configuration):");
    for (i = 0; i < tests_skipped && i < MU_MAX_FAILED_TESTS; ++i) {
      scs_printf(" %s", skipped_tests[i]);
    }
    scs_printf("\n");
  }
  if (tests_run + tests_skipped != MU_TOTAL_TESTS) {
    scs_printf("TEST COUNT MISMATCH: %d run + %d skipped != %d expected "
               "(update MU_TOTAL_TESTS in test/run_tests.c)\n",
               tests_run, tests_skipped, MU_TOTAL_TESTS);
    tests_failed++;
  }
  if (tests_failed > 0) {
    scs_printf("%d TEST(S) FAILED:\n", tests_failed);
    for (i = 0; i < tests_failed && i < MU_MAX_FAILED_TESTS; ++i) {
      scs_printf("  %s\n", failed_tests[i]);
    }
    scs_printf("TEST FAILED!\n");
  } else {
    scs_printf("ALL TESTS PASSED\n");
  }

  return tests_failed != 0;
}
