/* csvlog flake experiment (scratch branch, never merged; see README.md).
 *
 * Runs test_csv_log only, argv[1] times in this process, built the way
 * test/run_tests.c builds it (the same header, linked to the same library).
 * In the traced build (scs_trace.patch) each execution writes one JSON line
 * to CSVX_OUT. A failing test_csv_log is a finding, not an error: the exit
 * status is 0 unless the driver itself could not run. */
#include <stdio.h>
#include <stdlib.h>

#include "minunit.h"
#include "problem_utils.h"
#include "scs.h"

#include "problems/test_csv_log.h"

int tests_run = 0;
int tests_failed = 0;
int tests_skipped = 0;
const char *failed_tests[MU_MAX_FAILED_TESTS];
const char *skipped_tests[MU_MAX_FAILED_TESTS];
const char *const mu_skipped = "skipped";

int main(int argc, char **argv) {
  int reps = argc > 1 ? atoi(argv[1]) : 1, r;
  setvbuf(stdout, NULL, _IOLBF, 0);
  for (r = 0; r < reps; ++r) {
    mu_run_test(test_csv_log);
  }
  printf("csvx_driver: %d runs, %d failed, %d skipped\n", tests_run,
         tests_failed, tests_skipped);
  return 0;
}
