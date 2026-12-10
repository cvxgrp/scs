#include "util_spectral_cones.h"

bool SCS(is_pos)(const scs_float *x, scs_int n) {
  scs_int i;
  for (i = 0; i < n; ++i) {
    if (x[i] <= 0.0) {
      return false;
    }
  }
  return true;
}

bool SCS(is_negative)(const scs_float *x, scs_int n) {
  scs_int i;
  for (i = 0; i < n; ++i) {
    if (x[i] >= 0.0) {
      return false;
    }
  }
  return true;
}

void SCS(non_neg_proj)(const scs_float *src, scs_float *dst, scs_int n) {
  scs_int i;
  for (i = 0; i < n; ++i) {
    dst[i] = (src[i] > 0.0) ? src[i] : 0.0;
  }
}

void SCS(print_vector)(const scs_float *x, scs_int n) {
  scs_int i;
  for (i = 0; i < n; ++i) {
    scs_printf("%f ", x[i]);
  }
  scs_printf("\n");
}

scs_float SCS(min_vec)(const scs_float *vec, scs_int n) {
  scs_float minVal = vec[0];
  scs_int i;

  for (i = 1; i < n; ++i) {
    if (vec[i] < minVal) {
      minVal = vec[i];
    }
  }

  return minVal;
}

scs_float SCS(sum_log)(const scs_float *x, scs_int n) {
  scs_float sum = 0.0;
  scs_int i;
  for (i = 0; i < n; ++i) {
    sum += log(x[i]);
  }
  return sum;
}
