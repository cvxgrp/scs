#include "glbopts.h"
#include "minunit.h"
#include "rw.h"
#include "scs.h"
#include "scs_matrix.h"
#include "util.h"
#include <stdio.h>

/* Verify read_data / read_amatrix handles zero-nnz sparse matrices cleanly
 * (non-NULL x/i pointers and passing validate_lin_sys). */
static const char *test_rw_zero_nnz(void) {
  ScsCone k = {0};
  ScsData d = {0};
  ScsSettings stgs = {0};
  ScsData *d2 = SCS_NULL;
  ScsCone *k2 = SCS_NULL;
  ScsSettings *stgs2 = SCS_NULL;
  ScsSolution sol = {0};
  ScsInfo info = {0};
  const char *fname = "test_rw_zero_nnz_data";
  const char *fail = SCS_NULL;

  scs_float Ax_dummy[1] = {0.0};
  scs_int Ai_dummy[1] = {0};
  scs_int Ap[2] = {0, 0};
  scs_float Px_dummy[1] = {0.0};
  scs_int Pi_dummy[1] = {0};
  scs_int Pp[2] = {0, 0};
  scs_float b[1] = {1.0};
  scs_float c[1] = {0.0};
  ScsMatrix A = {Ax_dummy, Ai_dummy, Ap, 1, 1};
  ScsMatrix P = {Px_dummy, Pi_dummy, Pp, 1, 1};

  d.m = 1;
  d.n = 1;
  d.A = &A;
  d.P = &P;
  d.b = b;
  d.c = c;
  k.l = 1;

  scs_set_default_settings(&stgs);
  stgs.verbose = 0;
  stgs.write_data_filename = fname;

  remove(fname);
  SCS(write_data)(&d, &k, &stgs);

  if (SCS(read_data)(fname, &d2, &k2, &stgs2) != 0) {
    fail = "test_rw_zero_nnz: read_data failed";
  } else if (!d2->A || !d2->A->x || !d2->A->i || !d2->A->p ||
             d2->A->p[d2->A->n] != 0) {
    fail = "test_rw_zero_nnz: invalid A matrix after read_data";
  } else if (!d2->P || !d2->P->x || !d2->P->i || !d2->P->p ||
             d2->P->p[d2->P->n] != 0) {
    fail = "test_rw_zero_nnz: invalid P matrix after read_data";
  } else if (SCS(validate_lin_sys)(d2->A, d2->P) != 0) {
    fail = "test_rw_zero_nnz: validate_lin_sys failed";
  } else if (scs(d2, k2, stgs2, &sol, &info) != SCS_SOLVED) {
    fail = "test_rw_zero_nnz: scs solve failed";
  }

  remove(fname);
  SCS(free_data)(d2);
  SCS(free_cone)(k2);
  scs_free(stgs2);
  scs_free(sol.x);
  scs_free(sol.y);
  scs_free(sol.s);
  return fail;
}
