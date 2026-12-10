/*
 * Utility functions: platform-specific timers, deep copy helpers for
 * ScsData/ScsSettings, memory deallocation, and default settings.
 */

#include "util.h"

#include "glbopts.h"
#include <string.h>
#include "linsys.h"
#include "scs_matrix.h"

/* return milli-seconds; SCS(tocq) is a clock reading plus SCS(tocq_at) */
#if (defined NO_TIMER)

void SCS(tic)(SCS(timer) * t) {
}
scs_float SCS(tocq)(SCS(timer) * t) {
  return NAN;
}
scs_float SCS(tocq_at)(const SCS(timer) * t, const SCS(timer) * last) {
  return NAN;
}

#elif (defined _WIN32 || _WIN64 || defined _WINDLL)

void SCS(tic)(SCS(timer) * t) {
  QueryPerformanceFrequency(&t->freq);
  QueryPerformanceCounter(&t->tic);
}

scs_float SCS(tocq_at)(const SCS(timer) * t, const SCS(timer) * last) {
  return (1e3 * (last->toc.QuadPart - t->tic.QuadPart) /
          (scs_float)t->freq.QuadPart);
}

scs_float SCS(tocq)(SCS(timer) * t) {
  QueryPerformanceCounter(&t->toc);
  return SCS(tocq_at)(t, t);
}

#elif (defined __APPLE__)
#include <pthread.h>
#include <stdint.h>

static mach_timebase_info_data_t scs_apple_tinfo;
static pthread_once_t scs_apple_tinfo_once = PTHREAD_ONCE_INIT;

static void scs_init_apple_tinfo(void) {
  mach_timebase_info(&scs_apple_tinfo);
}

void SCS(tic)(SCS(timer) * t) {
  /* read current clock cycles */
  t->tic = mach_absolute_time();
}

scs_float SCS(tocq_at)(const SCS(timer) * t, const SCS(timer) * last) {
  uint64_t duration; /* elapsed time in clock cycles*/

  pthread_once(&scs_apple_tinfo_once, scs_init_apple_tinfo);
  duration = last->toc - t->tic;

  /*conversion from clock cycles to nanoseconds*/
  duration *= scs_apple_tinfo.numer;
  duration /= scs_apple_tinfo.denom;

  return (scs_float)duration / 1e6;
}

scs_float SCS(tocq)(SCS(timer) * t) {
  t->toc = mach_absolute_time();
  return SCS(tocq_at)(t, t);
}

#else

void SCS(tic)(SCS(timer) * t) {
  clock_gettime(CLOCK_MONOTONIC, &t->tic);
}

scs_float SCS(tocq_at)(const SCS(timer) * t, const SCS(timer) * last) {
  struct timespec temp;

  if ((last->toc.tv_nsec - t->tic.tv_nsec) < 0) {
    temp.tv_sec = last->toc.tv_sec - t->tic.tv_sec - 1;
    temp.tv_nsec = 1e9 + last->toc.tv_nsec - t->tic.tv_nsec;
  } else {
    temp.tv_sec = last->toc.tv_sec - t->tic.tv_sec;
    temp.tv_nsec = last->toc.tv_nsec - t->tic.tv_nsec;
  }
  return (scs_float)temp.tv_sec * 1e3 + (scs_float)temp.tv_nsec / 1e6;
}

scs_float SCS(tocq)(SCS(timer) * t) {
  clock_gettime(CLOCK_MONOTONIC, &t->toc);
  return SCS(tocq_at)(t, t);
}

#endif

scs_int SCS(deep_copy_data)(ScsData *dest, const ScsData *src) {
  memset(dest, 0, sizeof(*dest));
  dest->n = src->n;
  dest->m = src->m;
  if (!SCS(copy_matrix)(&(dest->A), src->A) ||
      !SCS(copy_matrix)(&(dest->P), src->P)) {
    return 0;
  }
  dest->b = (scs_float *)scs_calloc(dest->m, sizeof(scs_float));
  dest->c = (scs_float *)scs_calloc(dest->n, sizeof(scs_float));
  if (!dest->b || !dest->c) {
    return 0;
  }
  memcpy(dest->b, src->b, dest->m * sizeof(scs_float));
  memcpy(dest->c, src->c, dest->n * sizeof(scs_float));
  return 1;
}

scs_int SCS(deep_copy_stgs)(ScsSettings *dest, const ScsSettings *src) {
  char *tmp;
  memcpy(dest, src, sizeof(ScsSettings));
  dest->write_data_filename = SCS_NULL;
  dest->log_csv_filename = SCS_NULL;
  /* MATLAB does something weird with strdup, so use strcpy instead */
  if (src->write_data_filename) {
    /* sizeof(char) = 1 */
    tmp = (char *)scs_malloc(strlen(src->write_data_filename) + 1);
    if (!tmp) {
      return 0;
    }
    strcpy(tmp, src->write_data_filename);
    dest->write_data_filename = tmp;
  }
  /* MATLAB does something weird with strdup, so use strcpy instead */
  if (src->log_csv_filename) {
    /* sizeof(char) = 1 */
    tmp = (char *)scs_malloc(strlen(src->log_csv_filename) + 1);
    if (!tmp) {
      return 0;
    }
    strcpy(tmp, src->log_csv_filename);
    dest->log_csv_filename = tmp;
  }
  return 1;
}

void SCS(free_data)(ScsData *d) {
  if (d) {
    scs_free(d->b);
    scs_free(d->c);
    if (d->A) {
      SCS(free_scs_matrix)(d->A);
    }
    if (d->P) {
      SCS(free_scs_matrix)(d->P);
    }
    scs_free(d);
  }
}

void SCS(free_sol)(ScsSolution *sol) {
  if (sol) {
    scs_free(sol->x);
    scs_free(sol->y);
    scs_free(sol->s);
    scs_free(sol);
  }
}

/* assumes stgs already allocated memory */
void scs_set_default_settings(ScsSettings *stgs) {
  /* These constants are defined in include/glbopts.h */
  stgs->max_iters = MAX_ITERS;
  stgs->eps_abs = EPS_ABS;
  stgs->eps_rel = EPS_REL;
  stgs->eps_infeas = EPS_INFEAS;
  stgs->alpha = ALPHA;
  stgs->rho_x = RHO_X;
  stgs->scale = SCALE;
  stgs->verbose = VERBOSE;
  stgs->normalize = NORMALIZE;
  stgs->warm_start = WARM_START;
  stgs->acceleration_lookback = ACCELERATION_LOOKBACK;
  stgs->acceleration_interval = ACCELERATION_INTERVAL;
  stgs->acceleration_type_1 = ACCELERATION_TYPE_1;
  stgs->acceleration_regularization = AA_REGULARIZATION;
  stgs->acceleration_relaxation = AA_RELAXATION;
  stgs->adaptive_scale = ADAPTIVE_SCALE;
  stgs->adaptive_diag_scale = ADAPTIVE_DIAG_SCALE;
  stgs->write_data_filename = WRITE_DATA_FILENAME;
  stgs->log_csv_filename = LOG_CSV_FILENAME;
  stgs->time_limit_secs = TIME_LIMIT_SECS;
}
