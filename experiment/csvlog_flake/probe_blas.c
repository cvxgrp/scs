/* csvlog flake experiment (scratch branch, never merged; see README.md).
 *
 * Probe of the BLAS / LAPACK this binary links (-llapack -lblas: Apple's
 * Accelerate; or OpenBLAS): does it give the same inputs other bits
 *   (a) at another address: PLACEMENTS placements (the first is the
 *       reference), the first 16 moving every array 16 bytes at a time
 *       (0..240), the rest putting each array at its own pseudo-random offset
 *       (a multiple of 16 bytes below 4096), or
 *   (b) when the call is repeated at the same address (REPEATS times right
 *       after the first call, and once more after all placements)?
 * Shapes: each line of the shape files given (routine flags d0 d1 d2 d3
 * query count, written by csvx_rt.c from test_csv_log's own calls), so the
 * probe runs every routine at exactly the shapes and flags the test uses.
 * Inputs are pseudo-random with a fixed seed per shape (the same in every
 * job, so output hashes can be compared between runners).
 *
 * Output: one JSON line per shape on stdout. Exit status 0 unless the probe
 * could not run (bad arguments, out of memory). */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef int bi;
extern double ddot_(const bi *, const double *, const bi *, const double *,
                    const bi *);
extern double dnrm2_(const bi *, const double *, const bi *);
extern void daxpy_(const bi *, const double *, const double *, const bi *,
                   double *, const bi *);
extern void dscal_(const bi *, const double *, double *, const bi *);
extern void dgemv_(const char *, const bi *, const bi *, const double *,
                   const double *, const bi *, const double *, const bi *,
                   const double *, double *, const bi *);
extern void dgemm_(const char *, const char *, const bi *, const bi *,
                   const bi *, const double *, const double *, const bi *,
                   const double *, const bi *, const double *, double *,
                   const bi *);
extern void dsyev_(const char *, const char *, const bi *, double *,
                   const bi *, double *, double *, const bi *, bi *);
extern void dsyevd_(const char *, const char *, const bi *, double *,
                    const bi *, double *, double *, const bi *, bi *,
                    const bi *, bi *);
extern void dsyrk_(const char *, const char *, const bi *, const bi *,
                   const double *, const double *, const bi *, const double *,
                   double *, const bi *);
extern void dgeqp3_(const bi *, const bi *, double *, const bi *, bi *,
                    double *, double *, const bi *, bi *);
extern void dormqr_(const char *, const char *, const bi *, const bi *,
                    const bi *, const double *, const bi *, const double *,
                    double *, const bi *, double *, const bi *, bi *);
extern void dgesv_(const bi *, const bi *, double *, const bi *, bi *,
                   double *, const bi *, bi *);
extern void dgetrs_(const char *, const bi *, const bi *, const double *,
                    const bi *, const bi *, double *, const bi *, bi *);
extern void dtrsv_(const char *, const char *, const char *, const bi *,
                   const double *, const bi *, double *, const bi *);
extern void dtrmv_(const char *, const char *, const char *, const bi *,
                   const double *, const bi *, double *, const bi *);
extern double dlange_(const char *, const bi *, const bi *, const double *,
                      const bi *, double *);
extern void dpotrf_(const char *, const bi *, double *, const bi *, bi *);
extern void dpotrs_(const char *, const bi *, const bi *, const double *,
                    const bi *, double *, const bi *, bi *);

/* PROBE_PLACEMENTS (default 64, at least 17) and PROBE_REPEATS (default
 * 128) from the environment */
static int PLACEMENTS = 64, REPEATS = 128;
#define MAXARR 6

static uint64_t rs;
static double rnd(void) {
  rs ^= rs << 13;
  rs ^= rs >> 7;
  rs ^= rs << 17;
  return (double)(rs >> 11) / 9007199254740992.0 - 0.5;
}
static uint64_t hbytes(uint64_t h, const void *p, size_t nb) {
  const unsigned char *c = (const unsigned char *)p;
  size_t i;
  for (i = 0; i < nb; ++i) {
    h = (h ^ c[i]) * 1099511628211ULL;
  }
  return h;
}

/* one probed call: arrays arr[0..na) (inputs are copied in before each run,
 * outputs read back after), the routine's own integer arguments */
typedef struct {
  char name[16], fl[5];
  int d[4];
  long len[MAXARR];   /* doubles (or ints, for int arrays) per array */
  int isint[MAXARR];  /* array k holds ints */
  int na;
  double *src[MAXARR];  /* input contents */
  double *buf[MAXARR];  /* 4096-aligned buffers, len + 512 doubles */
  double *at[MAXARR];   /* the placed arrays */
  double *out;          /* concatenated outputs */
  long nout;
  double ret;
  int lwork, liwork;
} Call;

static double *alloc_al(long n) {
  void *p = 0;
  if (posix_memalign(&p, 4096, (size_t)(n + 512) * sizeof(double)) != 0) {
    return 0;
  }
  memset(p, 0, (size_t)(n + 512) * sizeof(double));
  return (double *)p;
}

static int notr(char c) { return c == 'N' || c == 'n'; }

/* run the call once on the placed arrays; outputs into c->out */
static void run(Call *c) {
  int k;
  long o = 0;
  bi info = 0;
  const char *nm = c->name;
  char f0[2] = {c->fl[0], 0}, f1[2] = {c->fl[1], 0}, f2[2] = {c->fl[2], 0};
  for (k = 0; k < c->na; ++k) {
    memcpy(c->at[k], c->src[k], (size_t)c->len[k] * sizeof(double));
  }
#define OUT(p, n)                                                              \
  do {                                                                         \
    memcpy(c->out + o, (p), (size_t)(n) * sizeof(double));                     \
    o += (n);                                                                  \
  } while (0)
  if (!strcmp(nm, "ddot")) {
    bi n = c->d[0], ix = c->d[1], iy = c->d[2];
    c->ret = ddot_(&n, c->at[0], &ix, c->at[1], &iy);
    OUT(&c->ret, 1);
  } else if (!strcmp(nm, "dnrm2")) {
    bi n = c->d[0], ix = c->d[1];
    c->ret = dnrm2_(&n, c->at[0], &ix);
    OUT(&c->ret, 1);
  } else if (!strcmp(nm, "daxpy")) {
    bi n = c->d[0], ix = c->d[1], iy = c->d[2];
    double a = c->src[2][0];
    daxpy_(&n, &a, c->at[0], &ix, c->at[1], &iy);
    OUT(c->at[1], c->len[1]);
  } else if (!strcmp(nm, "dscal")) {
    bi n = c->d[0], ix = c->d[1];
    double a = c->src[1][0];
    dscal_(&n, &a, c->at[0], &ix);
    OUT(c->at[0], c->len[0]);
  } else if (!strcmp(nm, "dgemv")) {
    bi m = c->d[0], n = c->d[1], lda = c->d[2], ix = c->d[3] / 65536,
       iy = c->d[3] % 65536;
    double al = -1, be = 1;
    dgemv_(f0, &m, &n, &al, c->at[0], &lda, c->at[1], &ix, &be, c->at[2],
           &iy);
    OUT(c->at[2], c->len[2]);
  } else if (!strcmp(nm, "dgemm")) {
    bi m = c->d[0], n = c->d[1], kk = c->d[2], lda = c->d[3] & 0x3ff,
       ldb = (c->d[3] >> 10) & 0x3ff, ldc = (c->d[3] >> 20) & 0x3ff;
    double al = 1, be = 0;
    dgemm_(f0, f1, &m, &n, &kk, &al, c->at[0], &lda, c->at[1], &ldb, &be,
           c->at[2], &ldc);
    OUT(c->at[2], c->len[2]);
  } else if (!strcmp(nm, "dsyev")) {
    bi n = c->d[0], lda = c->d[1], lw = c->lwork;
    dsyev_(f0, f1, &n, c->at[0], &lda, c->at[1], c->at[2], &lw, &info);
    OUT(c->at[0], c->len[0]);
    OUT(c->at[1], c->len[1]);
  } else if (!strcmp(nm, "dsyevd")) {
    bi n = c->d[0], lda = c->d[1], lw = c->lwork, liw = c->liwork;
    dsyevd_(f0, f1, &n, c->at[0], &lda, c->at[1], c->at[2], &lw,
            (bi *)c->at[3], &liw, &info);
    OUT(c->at[0], c->len[0]);
    OUT(c->at[1], c->len[1]);
  } else if (!strcmp(nm, "dsyrk")) {
    bi n = c->d[0], kk = c->d[1], lda = c->d[2], ldc = c->d[3];
    double al = 1, be = 0;
    dsyrk_(f0, f1, &n, &kk, &al, c->at[0], &lda, &be, c->at[1], &ldc);
    OUT(c->at[1], c->len[1]);
  } else if (!strcmp(nm, "dgeqp3")) {
    bi m = c->d[0], n = c->d[1], lda = c->d[2], lw = c->lwork;
    dgeqp3_(&m, &n, c->at[0], &lda, (bi *)c->at[1], c->at[2], c->at[3], &lw,
            &info);
    OUT(c->at[0], c->len[0]);
    OUT(c->at[1], c->len[1]);
    OUT(c->at[2], c->len[2]);
  } else if (!strcmp(nm, "dormqr")) {
    bi m = c->d[0], n = c->d[1], kk = c->d[2],
       lda = (c->fl[0] == 'L' || c->fl[0] == 'l') ? m : n, ldc = m,
       lw = c->lwork;
    dormqr_(f0, f1, &m, &n, &kk, c->at[0], &lda, c->at[1], c->at[2], &ldc,
            c->at[3], &lw, &info);
    OUT(c->at[2], c->len[2]);
  } else if (!strcmp(nm, "dgesv")) {
    bi n = c->d[0], nr = c->d[1], lda = c->d[2], ldb = c->d[3];
    dgesv_(&n, &nr, c->at[0], &lda, (bi *)c->at[1], c->at[2], &ldb, &info);
    OUT(c->at[0], c->len[0]);
    OUT(c->at[2], c->len[2]);
  } else if (!strcmp(nm, "dgetrs")) {
    bi n = c->d[0], nr = c->d[1], lda = c->d[2], ldb = c->d[3];
    dgetrs_(f0, &n, &nr, c->at[0], &lda, (const bi *)c->at[1], c->at[2],
            &ldb, &info);
    OUT(c->at[2], c->len[2]);
  } else if (!strcmp(nm, "dtrsv") || !strcmp(nm, "dtrmv")) {
    bi n = c->d[0], lda = c->d[1], ix = c->d[2];
    if (nm[3] == 's') {
      dtrsv_(f0, f1, f2, &n, c->at[0], &lda, c->at[1], &ix);
    } else {
      dtrmv_(f0, f1, f2, &n, c->at[0], &lda, c->at[1], &ix);
    }
    OUT(c->at[1], c->len[1]);
  } else if (!strcmp(nm, "dlange")) {
    bi m = c->d[0], n = c->d[1], lda = c->d[2];
    c->ret = dlange_(f0, &m, &n, c->at[0], &lda, c->at[1]);
    OUT(&c->ret, 1);
  } else if (!strcmp(nm, "dpotrf")) {
    bi n = c->d[0], lda = c->d[1];
    dpotrf_(f0, &n, c->at[0], &lda, &info);
    OUT(c->at[0], c->len[0]);
  } else if (!strcmp(nm, "dpotrs")) {
    bi n = c->d[0], nr = c->d[1], lda = c->d[2], ldb = c->d[3];
    dpotrs_(f0, &n, &nr, c->at[0], &lda, c->at[1], &ldb, &info);
    OUT(c->at[1], c->len[1]);
  }
#undef OUT
  c->nout = o;
}

static void fill(double *x, long n) {
  long i;
  for (i = 0; i < n; ++i) {
    x[i] = rnd();
  }
}
static void fill_sym(double *a, int n, int lda, double shift) {
  int i, j;
  for (j = 0; j < n; ++j) {
    for (i = 0; i <= j; ++i) {
      a[(long)j * lda + i] = a[(long)i * lda + j] = rnd();
    }
    a[(long)j * lda + j] += shift;
  }
}

/* set up arrays and inputs for one shape; returns 0 if the routine or
 * shape is not one the probe knows (it is then reported as skipped) */
static int setup(Call *c) {
  const char *nm = c->name;
  int k;
  long need;
  memset(c->len, 0, sizeof c->len);
  memset(c->isint, 0, sizeof c->isint);
  c->na = 0;
  c->lwork = c->liwork = 0;
  if (!strcmp(nm, "ddot") || !strcmp(nm, "daxpy")) {
    long n = c->d[0], ix = abs(c->d[1]), iy = abs(c->d[2]);
    c->len[0] = n * (ix ? ix : 1) + 1;
    c->len[1] = iy ? n * iy + 1 : 1;
    c->len[2] = 1; /* alpha */
    c->na = !strcmp(nm, "ddot") ? 2 : 3;
  } else if (!strcmp(nm, "dnrm2") || !strcmp(nm, "dscal")) {
    long n = c->d[0], ix = abs(c->d[1]);
    c->len[0] = n * (ix ? ix : 1) + 1;
    c->len[1] = 1; /* alpha */
    c->na = 2;
  } else if (!strcmp(nm, "dgemv")) {
    long m = c->d[0], n = c->d[1], lda = c->d[2];
    int t = notr(c->fl[0]);
    c->len[0] = lda * n;
    c->len[1] = (t ? n : m) * (c->d[3] / 65536);
    c->len[2] = (t ? m : n) * (c->d[3] % 65536);
    c->na = 3;
  } else if (!strcmp(nm, "dgemm")) {
    long m = c->d[0], n = c->d[1], kk = c->d[2], lda = c->d[3] & 0x3ff,
         ldb = (c->d[3] >> 10) & 0x3ff, ldc = (c->d[3] >> 20) & 0x3ff;
    c->len[0] = lda * (notr(c->fl[0]) ? kk : m);
    c->len[1] = ldb * (notr(c->fl[1]) ? n : kk);
    c->len[2] = ldc * n;
    c->na = 3;
  } else if (!strcmp(nm, "dsyev") || !strcmp(nm, "dsyevd")) {
    long n = c->d[0], lda = c->d[1];
    c->len[0] = lda * n;
    c->len[1] = n;
    c->lwork = (int)(2 * n * n + 6 * n + 64);
    c->liwork = (int)(5 * n + 16);
    c->len[2] = c->lwork;
    c->len[3] = c->liwork;
    c->isint[3] = 1;
    c->na = !strcmp(nm, "dsyev") ? 3 : 4;
  } else if (!strcmp(nm, "dsyrk")) {
    long n = c->d[0], kk = c->d[1], lda = c->d[2], ldc = c->d[3];
    c->len[0] = lda * (notr(c->fl[1]) ? kk : n);
    c->len[1] = ldc * n;
    c->na = 2;
  } else if (!strcmp(nm, "dgeqp3")) {
    long m = c->d[0], n = c->d[1], lda = c->d[2];
    c->len[0] = lda * n;
    c->len[1] = n;
    c->isint[1] = 1;
    c->len[2] = m < n ? m : n;
    c->lwork = (int)(3 * n + 1 + 64 * (n + 1) + 64);
    c->len[3] = c->lwork;
    c->na = 4;
  } else if (!strcmp(nm, "dormqr")) {
    long m = c->d[0], n = c->d[1], kk = c->d[2];
    long nq = (c->fl[0] == 'L' || c->fl[0] == 'l') ? m : n;
    c->len[0] = nq * kk;
    c->len[1] = kk;
    c->len[2] = m * n;
    c->lwork = (int)(64 * (m > n ? m : n) + 4096);
    c->len[3] = c->lwork;
    c->na = 4;
  } else if (!strcmp(nm, "dgesv") || !strcmp(nm, "dgetrs")) {
    long n = c->d[0], nr = c->d[1], lda = c->d[2], ldb = c->d[3];
    c->len[0] = lda * n;
    c->len[1] = n;
    c->isint[1] = 1;
    c->len[2] = ldb * nr;
    c->na = 3;
  } else if (!strcmp(nm, "dtrsv") || !strcmp(nm, "dtrmv")) {
    long n = c->d[0], lda = c->d[1], ix = abs(c->d[2]);
    c->len[0] = lda * n;
    c->len[1] = n * (ix ? ix : 1);
    c->na = 2;
  } else if (!strcmp(nm, "dlange")) {
    long m = c->d[0], n = c->d[1], lda = c->d[2];
    c->len[0] = lda * n;
    c->len[1] = m + 1; /* work */
    c->na = 2;
  } else if (!strcmp(nm, "dpotrf") || !strcmp(nm, "dpotrs")) {
    long n = c->d[0];
    long lda = !strcmp(nm, "dpotrf") ? c->d[1] : c->d[2];
    c->len[0] = lda * n;
    c->len[1] = !strcmp(nm, "dpotrs") ? (long)c->d[3] * c->d[1] : 0;
    c->na = !strcmp(nm, "dpotrf") ? 1 : 2;
  } else {
    return 0;
  }
  need = 2;
  for (k = 0; k < c->na; ++k) {
    if (c->len[k] <= 0) {
      c->len[k] = 1;
    }
    c->src[k] = alloc_al(c->len[k]);
    c->buf[k] = alloc_al(c->len[k] + 600);
    if (!c->src[k] || !c->buf[k]) {
      fprintf(stderr, "probe_blas: out of memory\n");
      exit(2);
    }
    if (!c->isint[k]) {
      fill(c->src[k], c->len[k]);
    }
    need += c->len[k];
  }
  c->out = alloc_al(need);
  if (!c->out) {
    fprintf(stderr, "probe_blas: out of memory\n");
    exit(2);
  }
  /* structure some routines need */
  if (!strcmp(nm, "dsyev") || !strcmp(nm, "dsyevd")) {
    fill_sym(c->src[0], c->d[0], c->d[1], 0.0);
  } else if (!strcmp(nm, "dgesv")) {
    int i;
    for (i = 0; i < c->d[0]; ++i) {
      c->src[0][(long)i * c->d[2] + i] += 4.0;
    }
  } else if (!strcmp(nm, "dgetrs")) {
    /* LU factors and pivots from dgesv on a well-conditioned matrix */
    bi n = c->d[0], one = 1, lda = c->d[2], ldb = n, info = 0;
    double *b = alloc_al(n);
    int i;
    for (i = 0; i < n; ++i) {
      c->src[0][(long)i * lda + i] += 4.0;
    }
    dgesv_(&n, &one, c->src[0], &lda, (bi *)c->src[1], b, &ldb, &info);
    free(b);
  } else if (!strcmp(nm, "dormqr")) {
    /* Householder vectors and tau from dgeqp3 */
    long m = c->d[0], n = c->d[1], kk = c->d[2];
    bi qm = (bi)((c->fl[0] == 'L' || c->fl[0] == 'l') ? m : n), qk = (bi)kk,
       lw = 64 * (qm + 1) + 64, info = 0;
    bi *jp = calloc((size_t)qk + 1, sizeof(bi));
    double *w = alloc_al(lw);
    dgeqp3_(&qm, &qk, c->src[0], &qm, jp, c->src[1], w, &lw, &info);
    free(jp);
    free(w);
  } else if (!strcmp(nm, "dgeqp3")) {
    memset(c->src[1], 0, (size_t)c->len[1] * sizeof(double)); /* free cols */
  } else if (!strcmp(nm, "dtrsv") || !strcmp(nm, "dtrmv")) {
    int i;
    for (i = 0; i < c->d[0]; ++i) {
      c->src[0][(long)i * c->d[1] + i] += 4.0;
    }
  } else if (!strcmp(nm, "dpotrf") || !strcmp(nm, "dpotrs")) {
    long n = c->d[0];
    int lda = !strcmp(nm, "dpotrf") ? c->d[1] : c->d[2];
    fill_sym(c->src[0], (int)n, lda, 2.0 * n);
    if (!strcmp(nm, "dpotrs")) {
      bi nn = (bi)n, l = lda, info = 0;
      dpotrf_(c->fl, &nn, c->src[0], &l, &info);
    }
  }
  return 1;
}

/* placement p of array k, in doubles from the buffer start */
static long offset(int p, int k) {
  if (p < 16) {
    return 2L * p; /* 16 bytes apart, all arrays together */
  }
  return 2L * (long)((uint32_t)((p * 2654435761u) ^ (k * 40503u)) % 256u);
}

int main(int argc, char **argv) {
  static char seen[4096][96];
  int nseen = 0, a, any = 0, nshapes = 0;
  if (getenv("PROBE_PLACEMENTS")) {
    PLACEMENTS = atoi(getenv("PROBE_PLACEMENTS"));
  }
  if (getenv("PROBE_REPEATS")) {
    REPEATS = atoi(getenv("PROBE_REPEATS"));
  }
  if (PLACEMENTS < 17 || REPEATS < 1) {
    fprintf(stderr, "probe_blas: need PROBE_PLACEMENTS >= 17, PROBE_REPEATS >= 1\n");
    return 2;
  }
  for (a = 1; a < argc; ++a) {
    FILE *f = fopen(argv[a], "r");
    const char *base = strrchr(argv[a], '/') ? strrchr(argv[a], '/') + 1 : argv[a];
    char line[256];
    if (!f) {
      fprintf(stderr, "probe_blas: cannot open %s\n", argv[a]);
      return 2;
    }
    while (fgets(line, sizeof line, f)) {
      Call c;
      int q = 0, i, k, p, r, adiff = 0, rdiff = 0, dup = 0;
      long cnt = 0;
      double *ref;
      uint64_t h = 1469598103934665603ULL;
      char key[96];
      memset(&c, 0, sizeof c);
      if (sscanf(line, "%15s %4s %d %d %d %d %d %ld", c.name, c.fl, &c.d[0],
                 &c.d[1], &c.d[2], &c.d[3], &q, &cnt) != 8 ||
          q) {
        continue; /* workspace queries are not probed */
      }
      for (k = 0; k < 4; ++k) {
        if (c.fl[k] == '-') {
          c.fl[k] = 0;
        }
      }
      snprintf(key, sizeof key, "%s %s %d %d %d %d", c.name, c.fl, c.d[0],
               c.d[1], c.d[2], c.d[3]);
      for (i = 0; i < nseen; ++i) {
        if (!strcmp(seen[i], key)) {
          dup = 1;
        }
      }
      if (dup || nseen == 4096) {
        continue;
      }
      strcpy(seen[nseen++], key);
      rs = 88172645463325252ULL ^ hbytes(1469598103934665603ULL, key,
                                         strlen(key));
      if (!setup(&c)) {
        printf("{\"shape\":\"%s\",\"src\":\"%s\",\"count\":%ld,\"skipped\":1}\n",
               key, base, cnt);
        continue;
      }
      nshapes++;
      for (k = 0; k < c.na; ++k) {
        c.at[k] = c.buf[k] + offset(0, k);
      }
      run(&c);
      ref = alloc_al(c.nout);
      memcpy(ref, c.out, (size_t)c.nout * sizeof(double));
      for (r = 0; r < REPEATS; ++r) {
        run(&c);
        rdiff += memcmp(ref, c.out, (size_t)c.nout * sizeof(double)) != 0;
      }
      for (p = 1; p < PLACEMENTS; ++p) {
        for (k = 0; k < c.na; ++k) {
          c.at[k] = c.buf[k] + offset(p, k);
        }
        run(&c);
        adiff += memcmp(ref, c.out, (size_t)c.nout * sizeof(double)) != 0;
      }
      for (k = 0; k < c.na; ++k) {
        c.at[k] = c.buf[k] + offset(0, k);
      }
      run(&c);
      rdiff += memcmp(ref, c.out, (size_t)c.nout * sizeof(double)) != 0;
      h = hbytes(h, ref, (size_t)c.nout * sizeof(double));
      printf("{\"shape\":\"%s\",\"src\":\"%s\",\"count\":%ld,"
             "\"placements\":%d,\"addr_differs\":%d,\"repeats\":%d,"
             "\"repeat_differs\":%d,\"hash\":\"%016llx\"}\n",
             key, base, cnt, PLACEMENTS - 1, adiff, REPEATS + 1, rdiff,
             (unsigned long long)h);
      any |= adiff || rdiff;
      for (k = 0; k < c.na; ++k) {
        free(c.src[k]);
        free(c.buf[k]);
      }
      free(c.out);
      free(ref);
    }
    fclose(f);
  }
  fprintf(stderr, "probe_blas: %d shapes, any difference: %d\n", nshapes,
          any);
  return 0;
}
