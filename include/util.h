#ifndef UTIL_H_GUARD
#define UTIL_H_GUARD

#ifdef __cplusplus
extern "C" {
#endif

#include "scs.h"
#include "glbopts.h"

/* timing code courtesy of A. Domahidi */
#if (defined NO_TIMER)
typedef void *SCS(timer);
#elif (defined _WIN32 || defined _WIN64 || defined _WINDLL)
/* Use Windows QueryPerformanceCounter for timing */
#include <windows.h>
typedef struct SCS(timer) {
  LARGE_INTEGER tic;
  LARGE_INTEGER toc;
  LARGE_INTEGER freq;
} SCS(timer);

#elif (defined __APPLE__)
/* Use MAC OSX mach_time for timing */
#include <mach/mach_time.h>
typedef struct SCS(timer) {
  uint64_t tic;
  uint64_t toc;
  mach_timebase_info_data_t tinfo;
} SCS(timer);

#else
/* Use POSIX clock_gettime() for timing on other machines */
#include <time.h>
typedef struct SCS(timer) {
  struct timespec tic;
  struct timespec toc;
} SCS(timer);

#endif

/* these all return milli-seconds */
void SCS(tic)(SCS(timer) * t);
scs_float SCS(tocq)(SCS(timer) * t);
/* The time from t's SCS(tic) to the clock reading last's most recent
 * SCS(tocq) took (last may be t; it must have been read by SCS(tocq) at
 * least once; NaN in NO_TIMER builds). Reads no clock, so a test every
 * iteration can reuse a reading the solve already takes (scs_solve's time
 * limit). */
scs_float SCS(tocq_at)(const SCS(timer) * t, const SCS(timer) * last);
void SCS(free_sol)(ScsSolution *sol);
scs_int SCS(deep_copy_data)(ScsData *dest, const ScsData *src);
scs_int SCS(deep_copy_stgs)(ScsSettings *dest, const ScsSettings *src);
void SCS(free_data)(ScsData *d);

#ifdef __cplusplus
}
#endif
#endif
