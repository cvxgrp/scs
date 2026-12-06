/*
 * csvx_rt.c: trace runtime of the test_csv_log flake experiment (scratch
 * branch claude/csvlog-flake-experiment, never merged; see README.md).
 *
 * It is not part of SCS. scs_trace.patch #includes it at the top of
 * src/scs.c in a scratch copy of the tree, at build time in the experiment's
 * jobs; the tree on the branch is identical to master.
 *
 * What it records, while test_csv_log runs (csvx_begin .. csvx_end, called by
 * the patched test/problems/test_csv_log.h), for each of the test's two
 * workspaces (0: no logging, 1: logging to CSV), in order:
 *  - every BLAS / LAPACK call SCS makes (wrappers below forward to the next
 *    definition, dlsym(RTLD_NEXT): Accelerate or OpenBLAS): routine, shape and
 *    flags, the solve, iteration and step it ran in, a hash of each input
 *    (scalars together, each array apart), a hash of each output, and each
 *    array's address mod 4096 (mod 64 is its low 6 bits);
 *  - marks: hashes of SCS's state after each step of each iteration (the
 *    hooks in scs_trace.patch), and of x, y, s with iter, status and scale
 *    updates at the end of each solve.
 * Calls and marks made while the logging workspace logs (step "log") are not
 * recorded: the unlogged workspace makes no such calls.
 *
 * csvx_end compares the two workspaces record by record, and each with the
 * same workspace of a reference execution (the first one written to
 * CSVX_REF), and classifies the first divergence:
 *   i   a library call whose inputs all hash equal and whose outputs differ;
 *   ii  a record whose inputs differ (a mark: SCS's state after a step; a
 *       call: the values SCS's own code passed in) while every earlier record
 *       matched, so SCS's own code turned equal values into different ones;
 *   iii anything else: the sequences part (another routine, shape, step or
 *       iteration) with no value difference before, one sequence is longer,
 *       or the test failed with identical traces.
 * One JSON line per execution goes to CSVX_OUT.
 *
 * Settings (environment; run_arm.sh sets them):
 *   CSVX_OUT       file the JSON lines are appended to
 *   CSVX_REF       reference file: written by the first execution that finds
 *                  it missing, read (mmap) by every later one
 *   CSVX_TAG       name of the variant (arm.build.linsys), in the JSON lines
 *                  and dump file names
 *   CSVX_KIND      drv (csvx_driver) or suite (a full run_tests_* binary)
 *   CSVX_DUMPDIR   where all records of a differing execution are written,
 *                  at most CSVX_MAXDUMPS (default 3) files per tag
 *   CSVX_SHAPES    where the reference execution writes the shapes of its
 *                  library calls, the input of probe_blas.c
 *
 * Test-only switches (never set by the workflow; for the sensitivity checks):
 *   CSVX_FLIP_CALL=exec:ws:routine:k:elem  flips the last bit of element elem
 *     (mod length) of the main output of the k-th call (1-based, workspace
 *     queries not counted) of routine (e.g. dsyev) in workspace ws (0, 1 or b
 *     for both) in execution exec of the process (0: every execution).
 *   CSVX_FLIP_STEP=exec:ws:mark:solve:iter:elem  flips the last bit of
 *     element elem of the first array a mark hashes (e.g. mark cones: u after
 *     the cone projection), before it is hashed.
 *
 * Nothing here allocates on the heap while a solve runs (static arrays,
 * open/write/mmap), so that tracing moves no array of SCS's.
 */
#ifndef CSVX_RT_C
#define CSVX_RT_C

#if defined(SFLOAT) || defined(BLAS64)
#error "csvx: double precision with 32-bit BLAS integers only"
#endif

#include <dlfcn.h>
#include <errno.h>
#include <stdarg.h>
#include <fcntl.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#define CSVX_API __attribute__((visibility("default")))
#define CSVX_UNUSED __attribute__((unused))
#define CSVX_DIM4(r, a, b, c, d)                                               \
  do {                                                                         \
    (r)->dims[0] = (int32_t)(a);                                               \
    (r)->dims[1] = (int32_t)(b);                                               \
    (r)->dims[2] = (int32_t)(c);                                               \
    (r)->dims[3] = (int32_t)(d);                                               \
  } while (0)

/* steps; a mark records the state after the step of the same number */
enum {
  CSVX_P_NONE = 0,
  CSVX_P_INIT,      /* scs_init */
  CSVX_P_UPDATE,    /* scs_update */
  CSVX_P_SETUP,     /* update_work at the start of a solve */
  CSVX_P_LOOP,      /* start of an iteration */
  CSVX_P_AA,        /* aa_apply */
  CSVX_P_NORMALIZE, /* normalize_v and the copy to v_prev */
  CSVX_P_LINSYS,    /* project_lin_sys */
  CSVX_P_CONES,     /* project_cones */
  CSVX_P_RSK,       /* compute_rsk */
  CSVX_P_DUAL,      /* update_dual_vars */
  CSVX_P_SAFEGUARD, /* aa_safeguard */
  CSVX_P_RESID,     /* populate_residual_struct, set_refine_tol, set_cg_tol_res */
  CSVX_P_CHECK,     /* has_converged, update_scale */
  CSVX_P_LOG,       /* the logging block (workspace 1 only; not recorded) */
  CSVX_P_FINAL,     /* finalize */
  CSVX_NP
};
static const char *const csvx_pname[CSVX_NP] = {
    "none",   "init", "update",    "setup", "loop",  "aa",
    "normalize", "linsys", "cones", "rsk",  "dual",  "safeguard",
    "resid",  "check", "log",      "final"};
static const char *const csvx_step[CSVX_NP] = {
    "none",
    "scs_init",
    "scs_update",
    "update_work",
    "previous iteration",
    "aa_apply",
    "normalize_v",
    "project_lin_sys",
    "project_cones",
    "compute_rsk",
    "update_dual_vars",
    "aa_safeguard",
    "populate_residual_struct/set_tols",
    "has_converged/update_scale",
    "logging block",
    "finalize"};

/* routines; records of marks are CSVX_F_MARK + step */
enum {
  CSVX_F_DOT = 1, CSVX_F_NRM2, CSVX_F_AXPY, CSVX_F_SCAL, CSVX_F_GEMV,
  CSVX_F_GEMM, CSVX_F_SYEV, CSVX_F_SYEVD, CSVX_F_SYRK, CSVX_F_GEQP3,
  CSVX_F_ORMQR, CSVX_F_GESV, CSVX_F_GETRS, CSVX_F_TRSV, CSVX_F_TRMV,
  CSVX_F_LANGE, CSVX_F_POTRF, CSVX_F_POTRS, CSVX_NF,
  CSVX_F_MARK = 64
};
static const char *const csvx_fname[CSVX_NF] = {
    "?",      "ddot",   "dnrm2",  "daxpy", "dscal",  "dgemv",  "dgemm",
    "dsyev",  "dsyevd", "dsyrk",  "dgeqp3", "dormqr", "dgesv",  "dgetrs",
    "dtrsv",  "dtrmv",  "dlange", "dpotrf", "dpotrs"};

/* one record: 120 bytes, no padding (analyze.py reads it as
 * '<5Q4Qi4i6H8B4s4x') */
typedef struct {
  uint64_t hin[5];  /* calls: [0] scalars, [1..] input arrays; marks: arrays */
  uint64_t hout[4]; /* calls: outputs (return value, arrays, info) */
  int32_t iter;
  int32_t dims[4]; /* calls: shape; marks: integer state */
  uint16_t addr[6]; /* address & 4095 of each array argument */
  uint8_t func, solve, phase, nin, nout, narr, query, rsv;
  char flags[4];
  uint8_t pad[4];
} CsvxRec;

#ifndef CSVX_NREC
#define CSVX_NREC 200000
#endif
static CsvxRec csvx_recs[2][CSVX_NREC];
static long csvx_n[2], csvx_dropped[2];

static int csvx_armed, csvx_ws = -1, csvx_solve, csvx_iter = -1,
                       csvx_phase, csvx_depth;
static long csvx_exec;
static struct {
  const void *w;
  int id, solves;
} csvx_wt[16];
static int csvx_nwt;
static double csvx_t0;

/* settings from the environment, read once at startup */
static const char *csvx_out, *csvx_refpath, *csvx_tag, *csvx_kind,
    *csvx_dumpdir, *csvx_shapes;
static int csvx_maxdumps = 3;
static int fc_on, fc_exec, fc_ws, fc_func, fc_k, fs_on, fs_exec, fs_ws,
    fs_mark, fs_solve, fs_iter;
static long fc_elem, fs_elem;
static int csvx_flipped_call, csvx_flipped_step;
static long csvx_kcount[2][CSVX_NF];

static void *csvx_sym[CSVX_NF];

/* ---------------------------------------------------------------- hashes */
typedef struct {
  uint64_t a, b;
} CsvxH;
#define CSVX_H_INIT {0x9E3779B97F4A7C15ULL, 0xC2B2AE3D27D4EB4FULL}
static void csvx_hupd(CsvxH *s, const void *p, size_t nb) {
  const unsigned char *c = (const unsigned char *)p;
  uint64_t a = s->a, b = s->b, x, y;
  size_t i = 0;
  for (; i + 16 <= nb; i += 16) {
    memcpy(&x, c + i, 8);
    memcpy(&y, c + i + 8, 8);
    a = (a ^ x) * 0x9E3779B97F4A7C15ULL;
    a ^= a >> 29;
    b = (b ^ y) * 0xC2B2AE3D27D4EB4FULL;
    b ^= b >> 31;
  }
  for (; i + 8 <= nb; i += 8) {
    memcpy(&x, c + i, 8);
    a = (a ^ x) * 0x9E3779B97F4A7C15ULL;
    a ^= a >> 29;
  }
  for (; i < nb; ++i) {
    a = (a ^ c[i]) * 0x100000001B3ULL;
    a ^= a >> 29;
  }
  s->a = a;
  s->b = b;
}
static uint64_t csvx_hfin(const CsvxH *s) {
  uint64_t h = s->a ^ (s->b * 0xFF51AFD7ED558CCDULL);
  h ^= h >> 33;
  h *= 0xC4CEB9FE1A85EC53ULL;
  h ^= h >> 33;
  return h;
}
CSVX_UNUSED static uint64_t csvx_hbytes(const void *p, size_t nb) {
  CsvxH s = CSVX_H_INIT;
  if (!p) {
    return 0x6e756c6cULL; /* "null" */
  }
  csvx_hupd(&s, p, nb);
  return csvx_hfin(&s);
}
/* n entries of x with stride inc (BLAS convention; inc 0: one entry) */
CSVX_UNUSED static uint64_t csvx_hvec(const double *x, long n, long inc) {
  CsvxH s = CSVX_H_INIT;
  long i, st = inc < 0 ? -inc : inc;
  if (!x) {
    return 0x6e756c6cULL;
  }
  if (n <= 0) {
    return csvx_hfin(&s);
  }
  if (st == 1) {
    csvx_hupd(&s, x, (size_t)n * sizeof(double));
  } else if (st == 0) {
    csvx_hupd(&s, x, sizeof(double));
  } else {
    for (i = 0; i < n; ++i) {
      csvx_hupd(&s, x + i * st, sizeof(double));
    }
  }
  return csvx_hfin(&s);
}
/* the rows x cols matrix at A, leading dimension ld (column major) */
CSVX_UNUSED static uint64_t csvx_hmat(const double *A, long rows, long cols, long ld) {
  CsvxH s = CSVX_H_INIT;
  long j;
  if (!A) {
    return 0x6e756c6cULL;
  }
  for (j = 0; j < cols && rows > 0; ++j) {
    csvx_hupd(&s, A + j * ld, (size_t)rows * sizeof(double));
  }
  return csvx_hfin(&s);
}
/* the triangle a routine reads: uplo U (rows 0..j of column j) or L */
CSVX_UNUSED static uint64_t csvx_htri(const double *A, long n, long ld, char uplo) {
  CsvxH s = CSVX_H_INIT;
  long j;
  int up = (uplo == 'U' || uplo == 'u');
  if (!A) {
    return 0x6e756c6cULL;
  }
  for (j = 0; j < n; ++j) {
    if (up) {
      csvx_hupd(&s, A + j * ld, (size_t)(j + 1) * sizeof(double));
    } else {
      csvx_hupd(&s, A + j * ld + j, (size_t)(n - j) * sizeof(double));
    }
  }
  return csvx_hfin(&s);
}
CSVX_UNUSED static uint64_t csvx_hint(const int *p, long n) {
  return n > 0 ? csvx_hbytes(p, (size_t)n * sizeof(int)) : 0;
}
CSVX_UNUSED static uint16_t csvx_ad(const void *p) {
  return (uint16_t)((uintptr_t)p & 4095u);
}

/* ------------------------------------------------------ recording state */
/* a new record of routine f (or mark), or 0 when nothing is traced: outside
 * test_csv_log or its two workspaces, inside a wrapped call, or (calls) while
 * the logging workspace logs */
static CsvxRec *csvx_rec(int f) {
  CsvxRec *r;
  int ws = csvx_ws;
  if (!csvx_armed || ws < 0 || ws > 1 || csvx_depth > 0 ||
      (f < CSVX_F_MARK && csvx_phase == CSVX_P_LOG)) {
    return 0;
  }
  if (csvx_n[ws] >= CSVX_NREC) {
    csvx_dropped[ws]++;
    return 0;
  }
  r = &csvx_recs[ws][csvx_n[ws]++];
  memset(r, 0, sizeof *r);
  r->func = (uint8_t)f;
  r->solve = (uint8_t)csvx_solve;
  r->phase = (uint8_t)csvx_phase;
  r->iter = csvx_iter;
  return r;
}

CSVX_UNUSED static int csvx_fid(const char *name) {
  int f;
  for (f = 1; f < CSVX_NF; ++f) {
    if (!strcmp(name, csvx_fname[f])) {
      return f;
    }
  }
  return -1;
}
CSVX_UNUSED static int csvx_pid(const char *name) {
  int p;
  for (p = 1; p < CSVX_NP; ++p) {
    if (!strcmp(name, csvx_pname[p])) {
      return p;
    }
  }
  return -1;
}
CSVX_UNUSED static int csvx_wsarg(const char *s) {
  return (s[0] == 'b' || s[0] == 'B') ? 2 : atoi(s);
}

/* the flip of CSVX_FLIP_CALL, after the call and before its outputs are
 * hashed; r is the call's record (0: not recorded, nothing to do) */
CSVX_UNUSED static void csvx_flip_call(const CsvxRec *r, int f, double *base, long len,
                           long inc) {
  long e;
  uint64_t u;
  double *p;
  int ws = csvx_ws;
  if (!r || r->query) {
    return;
  }
  csvx_kcount[ws][f]++;
  if (!fc_on || f != fc_func || (fc_exec && fc_exec != csvx_exec) ||
      (fc_ws != 2 && fc_ws != ws) || csvx_kcount[ws][f] != fc_k || !base ||
      len <= 0) {
    return;
  }
  e = fc_elem % len;
  p = base + e * (inc < 0 ? -inc : (inc == 0 ? 0 : inc));
  memcpy(&u, p, 8);
  u ^= 1ULL;
  memcpy(p, &u, 8);
  csvx_flipped_call++;
}

/* ------------------------------------------------------------ BLAS layer */
#ifdef USE_LAPACK
typedef int csvx_bi;
static void *csvx_get(int f) {
  if (!csvx_sym[f]) {
    fprintf(stderr, "csvx: cannot resolve %s_ with dlsym(RTLD_NEXT)\n",
            csvx_fname[f]);
    abort();
  }
  return csvx_sym[f];
}
#define CSVX_CALL(T, f, args)                                                  \
  do {                                                                         \
    T fp_ = (T)csvx_get(f);                                                    \
    csvx_depth++;                                                              \
    fp_ args;                                                                  \
    csvx_depth--;                                                              \
  } while (0)
CSVX_UNUSED static int csvx_notr(const char *t) { return *t == 'N' || *t == 'n'; }

CSVX_API double ddot_(const csvx_bi *n, const double *x, const csvx_bi *ix,
                      const double *y, const csvx_bi *iy) {
  typedef double (*T)(const csvx_bi *, const double *, const csvx_bi *,
                      const double *, const csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_DOT);
  double v;
  if (r) {
    CSVX_DIM4(r, *n, *ix, *iy, 0);
    r->hin[1] = csvx_hvec(x, *n, *ix);
    r->hin[2] = csvx_hvec(y, *n, *iy);
    r->nin = 3;
    r->addr[0] = csvx_ad(x);
    r->addr[1] = csvx_ad(y);
    r->narr = 2;
  }
  {
    T fp = (T)csvx_get(CSVX_F_DOT);
    csvx_depth++;
    v = fp(n, x, ix, y, iy);
    csvx_depth--;
  }
  csvx_flip_call(r, CSVX_F_DOT, &v, 1, 1);
  if (r) {
    r->hout[0] = csvx_hbytes(&v, sizeof v);
    r->nout = 1;
  }
  return v;
}

CSVX_API double dnrm2_(const csvx_bi *n, const double *x, const csvx_bi *ix) {
  typedef double (*T)(const csvx_bi *, const double *, const csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_NRM2);
  double v;
  if (r) {
    CSVX_DIM4(r, *n, *ix, 0, 0);
    r->hin[1] = csvx_hvec(x, *n, *ix);
    r->nin = 2;
    r->addr[0] = csvx_ad(x);
    r->narr = 1;
  }
  {
    T fp = (T)csvx_get(CSVX_F_NRM2);
    csvx_depth++;
    v = fp(n, x, ix);
    csvx_depth--;
  }
  csvx_flip_call(r, CSVX_F_NRM2, &v, 1, 1);
  if (r) {
    r->hout[0] = csvx_hbytes(&v, sizeof v);
    r->nout = 1;
  }
  return v;
}

CSVX_API void daxpy_(const csvx_bi *n, const double *a, const double *x,
                     const csvx_bi *ix, double *y, const csvx_bi *iy) {
  typedef void (*T)(const csvx_bi *, const double *, const double *,
                    const csvx_bi *, double *, const csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_AXPY);
  if (r) {
    CSVX_DIM4(r, *n, *ix, *iy, 0);
    r->hin[0] = csvx_hbytes(a, sizeof *a);
    r->hin[1] = csvx_hvec(x, *n, *ix);
    r->hin[2] = csvx_hvec(y, *n, *iy);
    r->nin = 3;
    r->addr[0] = csvx_ad(x);
    r->addr[1] = csvx_ad(y);
    r->narr = 2;
  }
  CSVX_CALL(T, CSVX_F_AXPY, (n, a, x, ix, y, iy));
  csvx_flip_call(r, CSVX_F_AXPY, y, *n, *iy);
  if (r) {
    r->hout[0] = csvx_hvec(y, *n, *iy);
    r->nout = 1;
  }
}

CSVX_API void dscal_(const csvx_bi *n, const double *a, double *x,
                     const csvx_bi *ix) {
  typedef void (*T)(const csvx_bi *, const double *, double *,
                    const csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_SCAL);
  if (r) {
    CSVX_DIM4(r, *n, *ix, 0, 0);
    r->hin[0] = csvx_hbytes(a, sizeof *a);
    r->hin[1] = csvx_hvec(x, *n, *ix);
    r->nin = 2;
    r->addr[0] = csvx_ad(x);
    r->narr = 1;
  }
  CSVX_CALL(T, CSVX_F_SCAL, (n, a, x, ix));
  csvx_flip_call(r, CSVX_F_SCAL, x, *n, *ix);
  if (r) {
    r->hout[0] = csvx_hvec(x, *n, *ix);
    r->nout = 1;
  }
}

CSVX_API void dgemv_(const char *t, const csvx_bi *m, const csvx_bi *n,
                     const double *al, const double *A, const csvx_bi *lda,
                     const double *x, const csvx_bi *ix, const double *be,
                     double *y, const csvx_bi *iy) {
  typedef void (*T)(const char *, const csvx_bi *, const csvx_bi *,
                    const double *, const double *, const csvx_bi *,
                    const double *, const csvx_bi *, const double *, double *,
                    const csvx_bi *);
  long lx = csvx_notr(t) ? *n : *m, ly = csvx_notr(t) ? *m : *n;
  CsvxRec *r = csvx_rec(CSVX_F_GEMV);
  if (r) {
    double sc[2];
    sc[0] = *al;
    sc[1] = *be;
    r->flags[0] = *t;
    CSVX_DIM4(r, *m, *n, *lda, *ix * 65536 + *iy);
    r->hin[0] = csvx_hbytes(sc, sizeof sc);
    r->hin[1] = csvx_hmat(A, *m, *n, *lda);
    r->hin[2] = csvx_hvec(x, lx, *ix);
    r->hin[3] = *be != 0 ? csvx_hvec(y, ly, *iy) : 0; /* read only if beta */
    r->nin = 4;
    r->addr[0] = csvx_ad(A);
    r->addr[1] = csvx_ad(x);
    r->addr[2] = csvx_ad(y);
    r->narr = 3;
  }
  CSVX_CALL(T, CSVX_F_GEMV, (t, m, n, al, A, lda, x, ix, be, y, iy));
  csvx_flip_call(r, CSVX_F_GEMV, y, ly, *iy);
  if (r) {
    r->hout[0] = csvx_hvec(y, ly, *iy);
    r->nout = 1;
  }
}

CSVX_API void dgemm_(const char *ta, const char *tb, const csvx_bi *m,
                     const csvx_bi *n, const csvx_bi *k, const double *al,
                     const double *A, const csvx_bi *lda, const double *B,
                     const csvx_bi *ldb, const double *be, double *C,
                     const csvx_bi *ldc) {
  typedef void (*T)(const char *, const char *, const csvx_bi *,
                    const csvx_bi *, const csvx_bi *, const double *,
                    const double *, const csvx_bi *, const double *,
                    const csvx_bi *, const double *, double *,
                    const csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_GEMM);
  if (r) {
    double sc[2];
    sc[0] = *al;
    sc[1] = *be;
    r->flags[0] = *ta;
    r->flags[1] = *tb;
    CSVX_DIM4(r, *m, *n, *k, (*lda & 0x3ff) | (*ldb & 0x3ff) << 10 |
                                  (*ldc & 0x3ff) << 20);
    r->hin[0] = csvx_hbytes(sc, sizeof sc);
    r->hin[1] = csvx_notr(ta) ? csvx_hmat(A, *m, *k, *lda)
                              : csvx_hmat(A, *k, *m, *lda);
    r->hin[2] = csvx_notr(tb) ? csvx_hmat(B, *k, *n, *ldb)
                              : csvx_hmat(B, *n, *k, *ldb);
    r->hin[3] = *be != 0 ? csvx_hmat(C, *m, *n, *ldc) : 0;
    r->nin = 4;
    r->addr[0] = csvx_ad(A);
    r->addr[1] = csvx_ad(B);
    r->addr[2] = csvx_ad(C);
    r->narr = 3;
  }
  CSVX_CALL(T, CSVX_F_GEMM, (ta, tb, m, n, k, al, A, lda, B, ldb, be, C, ldc));
  if (r && *ldc == *m) {
    csvx_flip_call(r, CSVX_F_GEMM, C, (long)*m * *n, 1);
  } else {
    csvx_flip_call(r, CSVX_F_GEMM, C, *m, 1); /* first column */
  }
  if (r) {
    r->hout[0] = csvx_hmat(C, *m, *n, *ldc);
    r->nout = 1;
  }
}

CSVX_API void dsyev_(const char *jz, const char *ul, const csvx_bi *n,
                     double *A, const csvx_bi *lda, double *w, double *work,
                     const csvx_bi *lw, csvx_bi *info) {
  typedef void (*T)(const char *, const char *, const csvx_bi *, double *,
                    const csvx_bi *, double *, double *, const csvx_bi *,
                    csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_SYEV);
  int q = (*lw == -1);
  if (r) {
    r->flags[0] = *jz;
    r->flags[1] = *ul;
    r->query = (uint8_t)q;
    CSVX_DIM4(r, *n, *lda, q ? -1 : 0, 0);
    if (!q) {
      r->hin[1] = csvx_htri(A, *n, *lda, *ul);
    }
    r->nin = 2;
    r->addr[0] = csvx_ad(A);
    r->addr[1] = csvx_ad(w);
    r->addr[2] = csvx_ad(work);
    r->narr = 3;
  }
  CSVX_CALL(T, CSVX_F_SYEV, (jz, ul, n, A, lda, w, work, lw, info));
  if (r && !q && *lda == *n) {
    csvx_flip_call(r, CSVX_F_SYEV, A, (long)*n * *n, 1);
  } else {
    csvx_flip_call(r, CSVX_F_SYEV, w, *n, 1);
  }
  if (r) {
    if (q) {
      r->hout[0] = csvx_hbytes(work, sizeof(double));
    } else {
      r->hout[0] = csvx_hmat(A, *n, *n, *lda);
      r->hout[1] = csvx_hvec(w, *n, 1);
    }
    r->hout[2] = csvx_hint(info, 1);
    r->nout = 3;
  }
}

CSVX_API void dsyevd_(const char *jz, const char *ul, const csvx_bi *n,
                      double *A, const csvx_bi *lda, double *w, double *work,
                      const csvx_bi *lw, csvx_bi *iwork, const csvx_bi *liw,
                      csvx_bi *info) {
  typedef void (*T)(const char *, const char *, const csvx_bi *, double *,
                    const csvx_bi *, double *, double *, const csvx_bi *,
                    csvx_bi *, const csvx_bi *, csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_SYEVD);
  int q = (*lw == -1 || *liw == -1);
  if (r) {
    r->flags[0] = *jz;
    r->flags[1] = *ul;
    r->query = (uint8_t)q;
    CSVX_DIM4(r, *n, *lda, q ? -1 : 0, 0);
    if (!q) {
      r->hin[1] = csvx_htri(A, *n, *lda, *ul);
    }
    r->nin = 2;
    r->addr[0] = csvx_ad(A);
    r->addr[1] = csvx_ad(w);
    r->addr[2] = csvx_ad(work);
    r->addr[3] = csvx_ad(iwork);
    r->narr = 4;
  }
  CSVX_CALL(T, CSVX_F_SYEVD,
            (jz, ul, n, A, lda, w, work, lw, iwork, liw, info));
  csvx_flip_call(r, CSVX_F_SYEVD, w, *n, 1);
  if (r) {
    if (q) {
      r->hout[0] = csvx_hbytes(work, sizeof(double));
      r->hout[1] = csvx_hint(iwork, 1);
    } else {
      r->hout[0] = csvx_hmat(A, *n, *n, *lda);
      r->hout[1] = csvx_hvec(w, *n, 1);
    }
    r->hout[2] = csvx_hint(info, 1);
    r->nout = 3;
  }
}

CSVX_API void dsyrk_(const char *ul, const char *tr, const csvx_bi *n,
                     const csvx_bi *k, const double *al, const double *A,
                     const csvx_bi *lda, const double *be, double *C,
                     const csvx_bi *ldc) {
  typedef void (*T)(const char *, const char *, const csvx_bi *,
                    const csvx_bi *, const double *, const double *,
                    const csvx_bi *, const double *, double *,
                    const csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_SYRK);
  if (r) {
    double sc[2];
    sc[0] = *al;
    sc[1] = *be;
    r->flags[0] = *ul;
    r->flags[1] = *tr;
    CSVX_DIM4(r, *n, *k, *lda, *ldc);
    r->hin[0] = csvx_hbytes(sc, sizeof sc);
    r->hin[1] = csvx_notr(tr) ? csvx_hmat(A, *n, *k, *lda)
                              : csvx_hmat(A, *k, *n, *lda);
    r->hin[2] = *be != 0 ? csvx_htri(C, *n, *ldc, *ul) : 0;
    r->nin = 3;
    r->addr[0] = csvx_ad(A);
    r->addr[1] = csvx_ad(C);
    r->narr = 2;
  }
  CSVX_CALL(T, CSVX_F_SYRK, (ul, tr, n, k, al, A, lda, be, C, ldc));
  csvx_flip_call(r, CSVX_F_SYRK, C, 1, 1);
  if (r) {
    r->hout[0] = csvx_htri(C, *n, *ldc, *ul);
    r->nout = 1;
  }
}

CSVX_API void dgeqp3_(const csvx_bi *m, const csvx_bi *n, double *A,
                      const csvx_bi *lda, csvx_bi *jp, double *tau,
                      double *work, const csvx_bi *lw, csvx_bi *info) {
  typedef void (*T)(const csvx_bi *, const csvx_bi *, double *,
                    const csvx_bi *, csvx_bi *, double *, double *,
                    const csvx_bi *, csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_GEQP3);
  int q = (*lw == -1);
  long mn = *m < *n ? *m : *n;
  if (r) {
    r->query = (uint8_t)q;
    CSVX_DIM4(r, *m, *n, *lda, q ? -1 : 0);
    if (!q) {
      r->hin[1] = csvx_hmat(A, *m, *n, *lda);
      r->hin[2] = csvx_hint(jp, *n);
    }
    r->nin = 3;
    r->addr[0] = csvx_ad(A);
    r->addr[1] = csvx_ad(jp);
    r->addr[2] = csvx_ad(tau);
    r->addr[3] = csvx_ad(work);
    r->narr = 4;
  }
  CSVX_CALL(T, CSVX_F_GEQP3, (m, n, A, lda, jp, tau, work, lw, info));
  csvx_flip_call(r, CSVX_F_GEQP3, A, *m, 1); /* first column */
  if (r) {
    if (q) {
      r->hout[0] = csvx_hbytes(work, sizeof(double));
    } else {
      r->hout[0] = csvx_hmat(A, *m, *n, *lda);
      r->hout[1] = csvx_hint(jp, *n);
      r->hout[2] = csvx_hvec(tau, mn, 1);
    }
    r->hout[3] = csvx_hint(info, 1);
    r->nout = 4;
  }
}

CSVX_API void dormqr_(const char *sd, const char *tr, const csvx_bi *m,
                      const csvx_bi *n, const csvx_bi *k, const double *A,
                      const csvx_bi *lda, const double *tau, double *C,
                      const csvx_bi *ldc, double *work, const csvx_bi *lw,
                      csvx_bi *info) {
  typedef void (*T)(const char *, const char *, const csvx_bi *,
                    const csvx_bi *, const csvx_bi *, const double *,
                    const csvx_bi *, const double *, double *,
                    const csvx_bi *, double *, const csvx_bi *, csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_ORMQR);
  int q = (*lw == -1);
  long nq = (*sd == 'L' || *sd == 'l') ? *m : *n;
  if (r) {
    r->flags[0] = *sd;
    r->flags[1] = *tr;
    r->query = (uint8_t)q;
    CSVX_DIM4(r, *m, *n, *k, q ? -1 : *lda);
    if (!q) {
      r->hin[1] = csvx_hmat(A, nq, *k, *lda);
      r->hin[2] = csvx_hvec(tau, *k, 1);
      r->hin[3] = csvx_hmat(C, *m, *n, *ldc);
    }
    r->nin = 4;
    r->addr[0] = csvx_ad(A);
    r->addr[1] = csvx_ad(tau);
    r->addr[2] = csvx_ad(C);
    r->addr[3] = csvx_ad(work);
    r->narr = 4;
  }
  CSVX_CALL(T, CSVX_F_ORMQR,
            (sd, tr, m, n, k, A, lda, tau, C, ldc, work, lw, info));
  csvx_flip_call(r, CSVX_F_ORMQR, C, *m, 1); /* first column */
  if (r) {
    r->hout[0] = q ? csvx_hbytes(work, sizeof(double))
                   : csvx_hmat(C, *m, *n, *ldc);
    r->hout[1] = csvx_hint(info, 1);
    r->nout = 2;
  }
}

CSVX_API void dgesv_(const csvx_bi *n, const csvx_bi *nr, double *A,
                     const csvx_bi *lda, csvx_bi *ip, double *B,
                     const csvx_bi *ldb, csvx_bi *info) {
  typedef void (*T)(const csvx_bi *, const csvx_bi *, double *,
                    const csvx_bi *, csvx_bi *, double *, const csvx_bi *,
                    csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_GESV);
  if (r) {
    CSVX_DIM4(r, *n, *nr, *lda, *ldb);
    r->hin[1] = csvx_hmat(A, *n, *n, *lda);
    r->hin[2] = csvx_hmat(B, *n, *nr, *ldb);
    r->nin = 3;
    r->addr[0] = csvx_ad(A);
    r->addr[1] = csvx_ad(ip);
    r->addr[2] = csvx_ad(B);
    r->narr = 3;
  }
  CSVX_CALL(T, CSVX_F_GESV, (n, nr, A, lda, ip, B, ldb, info));
  csvx_flip_call(r, CSVX_F_GESV, B, *n, 1);
  if (r) {
    r->hout[0] = csvx_hmat(A, *n, *n, *lda);
    r->hout[1] = csvx_hint(ip, *n);
    r->hout[2] = csvx_hmat(B, *n, *nr, *ldb);
    r->hout[3] = csvx_hint(info, 1);
    r->nout = 4;
  }
}

CSVX_API void dgetrs_(const char *t, const csvx_bi *n, const csvx_bi *nr,
                      const double *A, const csvx_bi *lda, const csvx_bi *ip,
                      double *B, const csvx_bi *ldb, csvx_bi *info) {
  typedef void (*T)(const char *, const csvx_bi *, const csvx_bi *,
                    const double *, const csvx_bi *, const csvx_bi *,
                    double *, const csvx_bi *, csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_GETRS);
  if (r) {
    r->flags[0] = *t;
    CSVX_DIM4(r, *n, *nr, *lda, *ldb);
    r->hin[1] = csvx_hmat(A, *n, *n, *lda);
    r->hin[2] = csvx_hint(ip, *n);
    r->hin[3] = csvx_hmat(B, *n, *nr, *ldb);
    r->nin = 4;
    r->addr[0] = csvx_ad(A);
    r->addr[1] = csvx_ad(ip);
    r->addr[2] = csvx_ad(B);
    r->narr = 3;
  }
  CSVX_CALL(T, CSVX_F_GETRS, (t, n, nr, A, lda, ip, B, ldb, info));
  csvx_flip_call(r, CSVX_F_GETRS, B, *n, 1);
  if (r) {
    r->hout[0] = csvx_hmat(B, *n, *nr, *ldb);
    r->hout[1] = csvx_hint(info, 1);
    r->nout = 2;
  }
}

static void csvx_tr(int f, const char *u, const char *t, const char *d,
                    const csvx_bi *n, const double *A, const csvx_bi *lda,
                    double *x, const csvx_bi *ix) {
  typedef void (*T)(const char *, const char *, const char *,
                    const csvx_bi *, const double *, const csvx_bi *,
                    double *, const csvx_bi *);
  CsvxRec *r = csvx_rec(f);
  if (r) {
    r->flags[0] = *u;
    r->flags[1] = *t;
    r->flags[2] = *d;
    CSVX_DIM4(r, *n, *lda, *ix, 0);
    r->hin[1] = csvx_htri(A, *n, *lda, *u);
    r->hin[2] = csvx_hvec(x, *n, *ix);
    r->nin = 3;
    r->addr[0] = csvx_ad(A);
    r->addr[1] = csvx_ad(x);
    r->narr = 2;
  }
  CSVX_CALL(T, f, (u, t, d, n, A, lda, x, ix));
  csvx_flip_call(r, f, x, *n, *ix);
  if (r) {
    r->hout[0] = csvx_hvec(x, *n, *ix);
    r->nout = 1;
  }
}
CSVX_API void dtrsv_(const char *u, const char *t, const char *d,
                     const csvx_bi *n, const double *A, const csvx_bi *lda,
                     double *x, const csvx_bi *ix) {
  csvx_tr(CSVX_F_TRSV, u, t, d, n, A, lda, x, ix);
}
CSVX_API void dtrmv_(const char *u, const char *t, const char *d,
                     const csvx_bi *n, const double *A, const csvx_bi *lda,
                     double *x, const csvx_bi *ix) {
  csvx_tr(CSVX_F_TRMV, u, t, d, n, A, lda, x, ix);
}

CSVX_API double dlange_(const char *nm, const csvx_bi *m, const csvx_bi *n,
                        const double *A, const csvx_bi *lda, double *work) {
  typedef double (*T)(const char *, const csvx_bi *, const csvx_bi *,
                      const double *, const csvx_bi *, double *);
  CsvxRec *r = csvx_rec(CSVX_F_LANGE);
  double v;
  if (r) {
    r->flags[0] = *nm;
    CSVX_DIM4(r, *m, *n, *lda, 0);
    r->hin[1] = csvx_hmat(A, *m, *n, *lda);
    r->nin = 2;
    r->addr[0] = csvx_ad(A);
    r->narr = 1;
  }
  {
    T fp = (T)csvx_get(CSVX_F_LANGE);
    csvx_depth++;
    v = fp(nm, m, n, A, lda, work);
    csvx_depth--;
  }
  csvx_flip_call(r, CSVX_F_LANGE, &v, 1, 1);
  if (r) {
    r->hout[0] = csvx_hbytes(&v, sizeof v);
    r->nout = 1;
  }
  return v;
}

CSVX_API void dpotrf_(const char *ul, const csvx_bi *n, double *A,
                      const csvx_bi *lda, csvx_bi *info) {
  typedef void (*T)(const char *, const csvx_bi *, double *, const csvx_bi *,
                    csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_POTRF);
  if (r) {
    r->flags[0] = *ul;
    CSVX_DIM4(r, *n, *lda, 0, 0);
    r->hin[1] = csvx_htri(A, *n, *lda, *ul);
    r->nin = 2;
    r->addr[0] = csvx_ad(A);
    r->narr = 1;
  }
  CSVX_CALL(T, CSVX_F_POTRF, (ul, n, A, lda, info));
  csvx_flip_call(r, CSVX_F_POTRF, A, 1, 1);
  if (r) {
    r->hout[0] = csvx_htri(A, *n, *lda, *ul);
    r->hout[1] = csvx_hint(info, 1);
    r->nout = 2;
  }
}

CSVX_API void dpotrs_(const char *ul, const csvx_bi *n, const csvx_bi *nr,
                      const double *A, const csvx_bi *lda, double *B,
                      const csvx_bi *ldb, csvx_bi *info) {
  typedef void (*T)(const char *, const csvx_bi *, const csvx_bi *,
                    const double *, const csvx_bi *, double *,
                    const csvx_bi *, csvx_bi *);
  CsvxRec *r = csvx_rec(CSVX_F_POTRS);
  if (r) {
    r->flags[0] = *ul;
    CSVX_DIM4(r, *n, *nr, *lda, *ldb);
    r->hin[1] = csvx_htri(A, *n, *lda, *ul);
    r->hin[2] = csvx_hmat(B, *n, *nr, *ldb);
    r->nin = 3;
    r->addr[0] = csvx_ad(A);
    r->addr[1] = csvx_ad(B);
    r->narr = 2;
  }
  CSVX_CALL(T, CSVX_F_POTRS, (ul, n, nr, A, lda, B, ldb, info));
  csvx_flip_call(r, CSVX_F_POTRS, B, *n, 1);
  if (r) {
    r->hout[0] = csvx_hmat(B, *n, *nr, *ldb);
    r->hout[1] = csvx_hint(info, 1);
    r->nout = 2;
  }
}
#endif /* USE_LAPACK */

/* ----------------------------------------------------- startup settings */
__attribute__((constructor)) static void csvx_startup(void) {
  const char *e;
#ifdef USE_LAPACK
  int f;
  char nm[32];
  /* resolved once, so that no lookup runs (or allocates) during a solve */
  for (f = 1; f < CSVX_NF; ++f) {
    snprintf(nm, sizeof nm, "%s_", csvx_fname[f]);
    csvx_sym[f] = dlsym(RTLD_NEXT, nm);
  }
#endif
  csvx_out = getenv("CSVX_OUT");
  csvx_refpath = getenv("CSVX_REF");
  csvx_tag = getenv("CSVX_TAG");
  csvx_kind = getenv("CSVX_KIND");
  csvx_dumpdir = getenv("CSVX_DUMPDIR");
  csvx_shapes = getenv("CSVX_SHAPES");
  if ((e = getenv("CSVX_MAXDUMPS")) != 0) {
    csvx_maxdumps = atoi(e);
  }
  if ((e = getenv("CSVX_FLIP_CALL")) != 0 && *e) {
    char ws[8] = {0}, fn[32] = {0};
    if (sscanf(e, "%d:%7[^:]:%31[^:]:%d:%ld", &fc_exec, ws, fn, &fc_k,
               &fc_elem) == 5 &&
        (fc_func = csvx_fid(fn)) > 0) {
      fc_ws = csvx_wsarg(ws);
      fc_on = 1;
      fprintf(stderr, "csvx: TEST SWITCH CSVX_FLIP_CALL=%s\n", e);
    } else {
      fprintf(stderr, "csvx: cannot parse CSVX_FLIP_CALL=%s\n", e);
      exit(3);
    }
  }
  if ((e = getenv("CSVX_FLIP_STEP")) != 0 && *e) {
    char ws[8] = {0}, mk[32] = {0};
    if (sscanf(e, "%d:%7[^:]:%31[^:]:%d:%d:%ld", &fs_exec, ws, mk, &fs_solve,
               &fs_iter, &fs_elem) == 6 &&
        (fs_mark = csvx_pid(mk)) > 0) {
      fs_ws = csvx_wsarg(ws);
      fs_on = 1;
      fprintf(stderr, "csvx: TEST SWITCH CSVX_FLIP_STEP=%s\n", e);
    } else {
      fprintf(stderr, "csvx: cannot parse CSVX_FLIP_STEP=%s\n", e);
      exit(3);
    }
  }
}

/* ------------------------------------------------- hooks (scs_trace.patch) */
CSVX_UNUSED static double csvx_now_ms(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec * 1e3 + ts.tv_nsec * 1e-6;
}
CSVX_UNUSED static void csvx_init_enter(int logging) {
  csvx_ws = csvx_armed ? (logging ? 1 : 0) : -1;
  csvx_solve = 0;
  csvx_iter = -1;
  csvx_phase = CSVX_P_INIT;
}
CSVX_UNUSED static void csvx_init_leave(const void *w) {
  if (csvx_armed && w && csvx_ws >= 0 &&
      csvx_nwt < (int)(sizeof csvx_wt / sizeof csvx_wt[0])) {
    csvx_wt[csvx_nwt].w = w;
    csvx_wt[csvx_nwt].id = csvx_ws;
    csvx_wt[csvx_nwt].solves = 0;
    csvx_nwt++;
  }
  csvx_ws = -1;
  csvx_phase = CSVX_P_NONE;
}
CSVX_UNUSED static void csvx_enter(const void *w, int phase, int new_solve) {
  int i;
  csvx_ws = -1;
  for (i = 0; csvx_armed && i < csvx_nwt; ++i) {
    if (csvx_wt[i].w == w) {
      if (new_solve) {
        csvx_wt[i].solves++;
      }
      csvx_ws = csvx_wt[i].id;
      csvx_solve = csvx_wt[i].solves;
      break;
    }
  }
  csvx_iter = -1;
  csvx_phase = phase;
}
CSVX_UNUSED static void csvx_leave(void) {
  csvx_ws = -1;
  csvx_phase = CSVX_P_NONE;
}
CSVX_UNUSED static void csvx_forget(const void *w) {
  int i;
  for (i = 0; i < csvx_nwt; ++i) {
    if (csvx_wt[i].w == w) {
      csvx_wt[i].w = 0;
    }
  }
  csvx_ws = -1;
}
CSVX_UNUSED static void csvx_set_iter(long i) { csvx_iter = (int)i; }
CSVX_UNUSED static void csvx_set_phase(int p) { csvx_phase = p; }

/* the state after step mk: up to four arrays (doubles) and four integers;
 * then the next step begins */
CSVX_UNUSED static void csvx_mark(int mk, int next, double *a0, long n0, double *a1,
                      long n1, double *a2, long n2, double *a3, long n3,
                      long i0, long i1, long i2, long i3) {
  int save = csvx_phase;
  CsvxRec *r;
  csvx_phase = mk; /* a mark is filed under the step it closes */
  r = csvx_rec(CSVX_F_MARK + mk);
  csvx_phase = save;
  if (r) {
    if (fs_on && mk == fs_mark && (!fs_exec || fs_exec == csvx_exec) &&
        (fs_ws == 2 || fs_ws == csvx_ws) && fs_solve == csvx_solve &&
        fs_iter == csvx_iter && a0 && n0 > 0) {
      uint64_t u;
      double *p = a0 + fs_elem % n0;
      memcpy(&u, p, 8);
      u ^= 1ULL;
      memcpy(p, &u, 8);
      csvx_flipped_step++;
    }
    r->hin[0] = a0 ? csvx_hvec(a0, n0, 1) : 0;
    r->hin[1] = a1 ? csvx_hvec(a1, n1, 1) : 0;
    r->hin[2] = a2 ? csvx_hvec(a2, n2, 1) : 0;
    r->hin[3] = a3 ? csvx_hvec(a3, n3, 1) : 0;
    r->nin = (uint8_t)(!!a0 + !!a1 + !!a2 + !!a3);
    CSVX_DIM4(r, i0, i1, i2, i3);
    r->addr[0] = csvx_ad(a0);
    r->addr[1] = csvx_ad(a1);
    r->addr[2] = csvx_ad(a2);
    r->addr[3] = csvx_ad(a3);
    r->narr = 4;
  }
  csvx_phase = next;
}

/* --------------------------------------------------------- comparison */
typedef struct {
  long idx;  /* index of the first differing record, -1: none */
  int cls;   /* 0 none, 1 i, 2 ii, 3 iii */
  const char *why;
  const CsvxRec *a, *b;
  long na, nb;
} CsvxDiv;
static const char *const csvx_cls[4] = {"none", "i", "ii", "iii"};

static int csvx_ineq(const CsvxRec *a, const CsvxRec *b) {
  int k;
  for (k = 0; k < 5; ++k) {
    if (a->hin[k] != b->hin[k]) {
      return 1;
    }
  }
  return a->func >= CSVX_F_MARK && memcmp(a->dims, b->dims, sizeof a->dims);
}
static int csvx_outeq(const CsvxRec *a, const CsvxRec *b) {
  return !memcmp(a->hout, b->hout, sizeof a->hout);
}
static void csvx_cmp(const CsvxRec *A, long na, const CsvxRec *B, long nb,
                     CsvxDiv *d) {
  long i, n = na < nb ? na : nb;
  memset(d, 0, sizeof *d);
  d->idx = -1;
  d->why = "";
  d->na = na;
  d->nb = nb;
  for (i = 0; i < n; ++i) {
    const CsvxRec *a = A + i, *b = B + i;
    if (a->func != b->func || a->solve != b->solve || a->phase != b->phase ||
        a->iter != b->iter) {
      d->cls = 3;
      d->why = "the sequences part (another routine, step or iteration) "
               "with every earlier record equal";
    } else if (a->func < CSVX_F_MARK &&
               (memcmp(a->dims, b->dims, sizeof a->dims) ||
                memcmp(a->flags, b->flags, 4))) {
      d->cls = 3;
      d->why = "a call with another shape with every earlier record equal";
    } else if (csvx_ineq(a, b)) {
      d->cls = 2;
      d->why = a->func >= CSVX_F_MARK
                   ? "SCS's state after this step differs, every earlier "
                     "record equal"
                   : "SCS passed this call other values, every earlier "
                     "record equal";
    } else if (!csvx_outeq(a, b)) {
      d->cls = 1;
      d->why = "equal inputs, other outputs";
    } else {
      continue;
    }
    d->idx = i;
    d->a = a;
    d->b = b;
    return;
  }
  if (na != nb) {
    d->cls = 3;
    d->idx = n;
    d->why = "one sequence is longer, every common record equal";
  }
}

/* -------------------------------------------------------------- output */
static char csvx_buf[1 << 16];
static size_t csvx_len;
static void csvx_p(const char *fmt, ...) __attribute__((format(printf, 1, 2)));
static void csvx_p(const char *fmt, ...) {
  va_list ap;
  int k;
  if (csvx_len >= sizeof csvx_buf - 1) {
    return;
  }
  va_start(ap, fmt);
  k = vsnprintf(csvx_buf + csvx_len, sizeof csvx_buf - csvx_len, fmt, ap);
  va_end(ap);
  if (k > 0) {
    csvx_len += (size_t)k;
    if (csvx_len > sizeof csvx_buf - 1) {
      csvx_len = sizeof csvx_buf - 1;
    }
  }
}
static void csvx_pstr(const char *s) {
  csvx_p("\"");
  for (; s && *s; ++s) {
    if (*s == '"' || *s == '\\') {
      csvx_p("\\%c", *s);
    } else if ((unsigned char)*s < 32) {
      csvx_p(" ");
    } else {
      csvx_p("%c", *s);
    }
  }
  csvx_p("\"");
}
static const char *csvx_what(const CsvxRec *r) {
  static char b[2][32];
  static int k;
  k ^= 1;
  if (r->func >= CSVX_F_MARK) {
    snprintf(b[k], sizeof b[k], "mark:%s",
             csvx_pname[(r->func - CSVX_F_MARK) % CSVX_NP]);
  } else {
    snprintf(b[k], sizeof b[k], "%s", csvx_fname[r->func % CSVX_NF]);
  }
  return b[k];
}
static void csvx_prec_short(const CsvxRec *r, const CsvxRec *o) {
  int k;
  csvx_p("{\"what\":\"%s\",\"solve\":%d,\"iter\":%d,\"phase\":\"%s\","
         "\"dims\":[%d,%d,%d,%d],\"flags\":\"%.4s\",\"addr\":[",
         csvx_what(r), r->solve, r->iter, csvx_pname[r->phase % CSVX_NP],
         r->dims[0], r->dims[1], r->dims[2], r->dims[3], r->flags);
  for (k = 0; k < r->narr && k < 6; ++k) {
    csvx_p("%s%d", k ? "," : "", r->addr[k]);
  }
  csvx_p("]");
  if (o) {
    csvx_p(",\"in_eq\":[");
    for (k = 0; k < 5; ++k) {
      csvx_p("%s%d", k ? "," : "", r->hin[k] == o->hin[k]);
    }
    csvx_p("],\"out_eq\":[");
    for (k = 0; k < 4; ++k) {
      csvx_p("%s%d", k ? "," : "", r->hout[k] == o->hout[k]);
    }
    csvx_p("],\"query\":%d", r->query);
  }
  csvx_p("}");
}
static void csvx_pdiv(const char *key, const CsvxDiv *d, const CsvxRec *A) {
  csvx_p(",\"%s\":", key);
  if (d->cls == 0) {
    csvx_p("null");
    return;
  }
  csvx_p("{\"cls\":\"%s\",\"idx\":%ld,\"n\":[%ld,%ld],\"why\":",
         csvx_cls[d->cls], d->idx, d->na, d->nb);
  csvx_pstr(d->why);
  if (d->a && d->b) {
    const CsvxRec *r = d->a;
    long j;
    csvx_p(",\"what\":\"%s\",\"step\":", csvx_what(r));
    csvx_pstr(r->func >= CSVX_F_MARK ? csvx_step[r->phase % CSVX_NP]
                                     : csvx_pname[r->phase % CSVX_NP]);
    csvx_p(",\"solve\":%d,\"iter\":%d,\"a\":", r->solve, r->iter);
    csvx_prec_short(d->a, d->b);
    csvx_p(",\"b\":");
    csvx_prec_short(d->b, d->a);
    /* the four records before it (all equal), this side */
    csvx_p(",\"before\":[");
    for (j = d->idx < 4 ? 0 : d->idx - 4; j < d->idx; ++j) {
      csvx_p("%s", j > (d->idx < 4 ? 0 : d->idx - 4) ? "," : "");
      csvx_prec_short(A + j, 0);
    }
    csvx_p("]");
  }
  csvx_p("}");
}

/* placement: calls (not marks) whose arrays sit at another address mod 64 /
 * mod 4096 on the two sides, all and those the test's BLAS probe does not
 * sample (everything but ddot, dnrm2, daxpy, and dscal, which is element
 * by element) */
static void csvx_pplace(const char *key, const CsvxRec *A, long na,
                        const CsvxRec *B, long nb) {
  long i, n = na < nb ? na : nb, c = 0, d64 = 0, d4k = 0, u = 0, u64 = 0,
          u4k = 0;
  long by64[CSVX_NF];
  int k, f, first = 1;
  memset(by64, 0, sizeof by64);
  for (i = 0; i < n; ++i) {
    const CsvxRec *a = A + i, *b = B + i;
    int x64 = 0, x4k = 0, unp;
    if (a->func >= CSVX_F_MARK || a->func != b->func) {
      continue;
    }
    for (k = 0; k < a->narr && k < 6; ++k) {
      x64 |= (a->addr[k] & 63) != (b->addr[k] & 63);
      x4k |= a->addr[k] != b->addr[k];
    }
    unp = a->func != CSVX_F_DOT && a->func != CSVX_F_NRM2 &&
          a->func != CSVX_F_AXPY && a->func != CSVX_F_SCAL;
    c++;
    d64 += x64;
    d4k += x4k;
    if (unp) {
      u++;
      u64 += x64;
      u4k += x4k;
    }
    if (x64) {
      by64[a->func % CSVX_NF]++;
    }
  }
  csvx_p(",\"%s\":{\"calls\":%ld,\"apart64\":%ld,\"apart4k\":%ld,"
         "\"unprobed\":%ld,\"unprobed_apart64\":%ld,\"unprobed_apart4k\":%ld,"
         "\"by64\":{",
         key, c, d64, d4k, u, u64, u4k);
  for (f = 1; f < CSVX_NF; ++f) {
    if (by64[f]) {
      csvx_p("%s\"%s\":%ld", first ? "" : ",", csvx_fname[f], by64[f]);
      first = 0;
    }
  }
  csvx_p("}}");
}

static uint64_t csvx_digest(const CsvxRec *A, long n) {
  CsvxH s = CSVX_H_INIT;
  long i;
  for (i = 0; i < n; ++i) {
    /* everything but the addresses */
    csvx_hupd(&s, A[i].hin, sizeof A[i].hin + sizeof A[i].hout +
                                sizeof A[i].iter + sizeof A[i].dims);
    csvx_hupd(&s, &A[i].func, 3);
    csvx_hupd(&s, A[i].flags, 4);
  }
  return csvx_hfin(&s);
}

/* reference execution (CSVX_REF): header then the records of both sides */
typedef struct {
  char magic[8];
  int64_t recsize, n0, n1;
} CsvxHdr;
static const CsvxRec *csvx_ref[2];
static long csvx_refn[2];
static int csvx_refstate; /* 0 not tried, 1 loaded, -1 absent */
static void csvx_ref_load(void) {
  int fd;
  struct stat st;
  void *p;
  const CsvxHdr *h;
  if (!csvx_refpath || !*csvx_refpath) {
    csvx_refstate = -1;
    return;
  }
  fd = open(csvx_refpath, O_RDONLY);
  if (fd < 0) {
    return; /* not written yet */
  }
  if (fstat(fd, &st) != 0 || st.st_size < (off_t)sizeof(CsvxHdr)) {
    close(fd);
    return;
  }
  p = mmap(0, (size_t)st.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
  close(fd);
  if (p == MAP_FAILED) {
    return;
  }
  h = (const CsvxHdr *)p;
  if (memcmp(h->magic, "CSVXREC1", 8) || h->recsize != sizeof(CsvxRec) ||
      (off_t)(sizeof(CsvxHdr) + (h->n0 + h->n1) * sizeof(CsvxRec)) !=
          st.st_size) {
    fprintf(stderr, "csvx: %s is not a reference file of this build\n",
            csvx_refpath);
    munmap(p, (size_t)st.st_size);
    csvx_refstate = -1;
    return;
  }
  csvx_ref[0] = (const CsvxRec *)(h + 1);
  csvx_ref[1] = csvx_ref[0] + h->n0;
  csvx_refn[0] = (long)h->n0;
  csvx_refn[1] = (long)h->n1;
  csvx_refstate = 1;
}
static int csvx_write_recs(const char *path, int excl) {
  CsvxHdr h;
  int fd = open(path, O_WRONLY | O_CREAT | (excl ? O_EXCL : O_TRUNC), 0644);
  ssize_t ok = 1;
  if (fd < 0) {
    return -1;
  }
  memset(&h, 0, sizeof h);
  memcpy(h.magic, "CSVXREC1", 8);
  h.recsize = sizeof(CsvxRec);
  h.n0 = csvx_n[0];
  h.n1 = csvx_n[1];
  ok = write(fd, &h, sizeof h) == (ssize_t)sizeof h &&
       write(fd, csvx_recs[0], csvx_n[0] * sizeof(CsvxRec)) ==
           (ssize_t)(csvx_n[0] * sizeof(CsvxRec)) &&
       write(fd, csvx_recs[1], csvx_n[1] * sizeof(CsvxRec)) ==
           (ssize_t)(csvx_n[1] * sizeof(CsvxRec));
  close(fd);
  return ok ? 0 : -1;
}

/* the calls of workspace 0 by routine, flags and shape, with counts (one
 * line each: routine flags d0 d1 d2 d3 query count), for probe_blas.c */
static void csvx_write_shapes(const char *path) {
  static struct {
    int f, q;
    int32_t d[4];
    char fl[4];
    long c;
  } t[4096];
  int nt = 0, k, fd;
  long i;
  for (i = 0; i < csvx_n[0]; ++i) {
    const CsvxRec *r = &csvx_recs[0][i];
    if (r->func >= CSVX_F_MARK) {
      continue;
    }
    for (k = 0; k < nt; ++k) {
      if (t[k].f == r->func && t[k].q == r->query &&
          !memcmp(t[k].d, r->dims, sizeof t[k].d) &&
          !memcmp(t[k].fl, r->flags, 4)) {
        break;
      }
    }
    if (k == nt) {
      if (nt == 4096) {
        continue;
      }
      t[nt].f = r->func;
      t[nt].q = r->query;
      memcpy(t[nt].d, r->dims, sizeof t[nt].d);
      memcpy(t[nt].fl, r->flags, 4);
      t[nt].c = 0;
      nt++;
    }
    t[k].c++;
  }
  fd = open(path, O_WRONLY | O_CREAT | O_TRUNC, 0644);
  if (fd < 0) {
    return;
  }
  for (k = 0; k < nt; ++k) {
    char line[160], fl[5];
    int j, len;
    for (j = 0; j < 4; ++j) {
      fl[j] = t[k].fl[j] ? t[k].fl[j] : '-';
    }
    fl[4] = 0;
    len = snprintf(line, sizeof line, "%s %s %d %d %d %d %d %ld\n",
                   csvx_fname[t[k].f % CSVX_NF], fl, t[k].d[0], t[k].d[1],
                   t[k].d[2], t[k].d[3], t[k].q, t[k].c);
    if (len > 0 && write(fd, line, (size_t)len) != len) {
      break;
    }
  }
  close(fd);
}

/* solve j's results from its final mark on side w: iter, status, scale
 * updates, and the hashes of x, y, s */
static const CsvxRec *csvx_final(int w, int solve) {
  long i;
  for (i = csvx_n[w] - 1; i >= 0; --i) {
    const CsvxRec *r = &csvx_recs[w][i];
    if (r->func == CSVX_F_MARK + CSVX_P_FINAL && r->solve == solve) {
      return r;
    }
  }
  return 0;
}

CSVX_API void csvx_begin(void) {
  csvx_exec++;
  csvx_n[0] = csvx_n[1] = 0;
  csvx_dropped[0] = csvx_dropped[1] = 0;
  csvx_nwt = 0;
  csvx_ws = -1;
  csvx_phase = CSVX_P_NONE;
  memset(csvx_kcount, 0, sizeof csvx_kcount);
  csvx_flipped_call = csvx_flipped_step = 0;
  csvx_t0 = csvx_now_ms();
  csvx_armed = 1;
}

CSVX_API void csvx_end(const char *msg, int skipped) {
  double ms = csvx_now_ms() - csvx_t0;
  CsvxDiv dws, dx0, dx1;
  int isref = 0, j, fd, w;
  const char *verdict = skipped ? "SKIP" : (msg ? "FAIL" : "PASS");
  csvx_armed = 0;
  csvx_ws = -1;
  if (csvx_refstate == 0) {
    csvx_ref_load();
    if (csvx_refstate == 0 && csvx_refpath && *csvx_refpath && !skipped &&
        csvx_n[0] > 0 && csvx_n[1] > 0) {
      if (csvx_write_recs(csvx_refpath, 1) == 0) {
        isref = 1;
      }
      csvx_ref_load();
    }
  }
  if (isref && csvx_shapes && *csvx_shapes) {
    csvx_write_shapes(csvx_shapes);
  }
  csvx_cmp(csvx_recs[0], csvx_n[0], csvx_recs[1], csvx_n[1], &dws);
  if (dws.cls == 0 && msg && !skipped) {
    dws.cls = 3;
    dws.why = "the test failed with identical traces";
  }
  memset(&dx0, 0, sizeof dx0);
  memset(&dx1, 0, sizeof dx1);
  if (csvx_refstate == 1) {
    csvx_cmp(csvx_recs[0], csvx_n[0], csvx_ref[0], csvx_refn[0], &dx0);
    csvx_cmp(csvx_recs[1], csvx_n[1], csvx_ref[1], csvx_refn[1], &dx1);
  }
  csvx_len = 0;
  csvx_p("{\"tag\":");
  csvx_pstr(csvx_tag ? csvx_tag : "");
  csvx_p(",\"kind\":");
  csvx_pstr(csvx_kind ? csvx_kind : "");
  csvx_p(",\"pid\":%ld,\"exec\":%ld,\"ms\":%.1f,\"verdict\":\"%s\",\"msg\":",
         (long)getpid(), csvx_exec, ms, verdict);
  csvx_pstr(msg && !skipped ? msg : "");
  csvx_p(",\"n\":[%ld,%ld],\"dropped\":[%ld,%ld],\"isref\":%d,\"ref\":%d",
         csvx_n[0], csvx_n[1], csvx_dropped[0], csvx_dropped[1], isref,
         csvx_refstate == 1);
  csvx_p(",\"digest\":[\"%016llx\",\"%016llx\"]",
         (unsigned long long)csvx_digest(csvx_recs[0], csvx_n[0]),
         (unsigned long long)csvx_digest(csvx_recs[1], csvx_n[1]));
  csvx_p(",\"solves\":[");
  for (j = 1; j <= 2; ++j) {
    const CsvxRec *f0 = csvx_final(0, j), *f1 = csvx_final(1, j);
    csvx_p("%s", j > 1 ? "," : "");
    if (!f0 || !f1) {
      csvx_p("null");
      continue;
    }
    csvx_p("{\"iter\":[%d,%d],\"status\":[%d,%d],\"scale_updates\":[%d,%d],"
           "\"x_eq\":%d,\"y_eq\":%d,\"s_eq\":%d}",
           f0->dims[0], f1->dims[0], f0->dims[1], f1->dims[1], f0->dims[2],
           f1->dims[2], f0->hin[0] == f1->hin[0], f0->hin[1] == f1->hin[1],
           f0->hin[2] == f1->hin[2]);
  }
  csvx_p("]");
  csvx_pdiv("ws", &dws, csvx_recs[0]);
  if (csvx_refstate == 1) {
    csvx_pdiv("x0", &dx0, csvx_recs[0]);
    csvx_pdiv("x1", &dx1, csvx_recs[1]);
  } else {
    csvx_p(",\"x0\":null,\"x1\":null");
  }
  csvx_pplace("place_ws", csvx_recs[0], csvx_n[0], csvx_recs[1], csvx_n[1]);
  if (csvx_refstate == 1) {
    csvx_pplace("place_x0", csvx_recs[0], csvx_n[0], csvx_ref[0],
                csvx_refn[0]);
    csvx_pplace("place_x1", csvx_recs[1], csvx_n[1], csvx_ref[1],
                csvx_refn[1]);
  }
  csvx_p(",\"flipped\":[%d,%d]", csvx_flipped_call, csvx_flipped_step);
  csvx_p("}\n");
  if (csvx_out && *csvx_out) {
    fd = open(csvx_out, O_WRONLY | O_CREAT | O_APPEND, 0644);
    if (fd >= 0) {
      if (write(fd, csvx_buf, csvx_len) != (ssize_t)csvx_len) {
        fprintf(stderr, "csvx: short write to %s\n", csvx_out);
      }
      close(fd);
    } else {
      fprintf(stderr, "csvx: cannot open %s: %s\n", csvx_out,
              strerror(errno));
    }
  }
  printf("csvx: exec %ld %s ws %s x0 %s x1 %s n %ld %ld %.0f ms%s\n",
         csvx_exec, verdict, csvx_cls[dws.cls], csvx_cls[dx0.cls],
         csvx_cls[dx1.cls], csvx_n[0], csvx_n[1], ms,
         isref ? " (reference written)" : "");
  /* full records of a differing execution, at most CSVX_MAXDUMPS per tag */
  if ((dws.cls || dx0.cls || dx1.cls) && csvx_dumpdir && *csvx_dumpdir) {
    char path[1024];
    for (w = 0; w < csvx_maxdumps; ++w) {
      char *c;
      snprintf(path, sizeof path, "%s/dump_%s_%d.bin", csvx_dumpdir,
               csvx_tag ? csvx_tag : "x", w);
      for (c = path + strlen(csvx_dumpdir) + 1; *c; ++c) {
        if (*c == '/' || *c == ' ') {
          *c = '_';
        }
      }
      if (csvx_write_recs(path, 1) == 0) {
        printf("csvx: records of this execution in %s\n", path);
        break;
      }
    }
  }
}

#endif /* CSVX_RT_C */
