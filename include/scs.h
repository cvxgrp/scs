/*
 * Public header containing the outward facing SCS API. It includes all the
 * input/output data structs and the API functions.  Make sure this file,
 * `scs_types.h` and `aa_stats.h` are somewhere appropriate and then use
 * `#include "scs.h"` to access the SCS public API.
 */

#ifndef SCS_H_GUARD
#define SCS_H_GUARD

#ifdef __cplusplus
extern "C" {
#endif

/* Contains definitions of primitive types `scs_int` and `scs_float`. */
#include "scs_types.h"
#include "aa_stats.h"

#define SCS_NULL 0 /* NULL type */

/* The following abstract structs are implemented later. */

/** Struct containing acceleration workspace. Implemented by acceleration. */
typedef struct ACCEL_WORK AaWork;
/** Struct containing cone projection workspace. Implemented by cones. */
typedef struct SCS_CONE_WORK ScsConeWork;
/** Struct containing linear system workspace. Implemented by linear solver. */
typedef struct SCS_LIN_SYS_WORK ScsLinSysWork;
/** Struct containing SCS workspace. Implemented in `scs_work.h`. */
typedef struct SCS_WORK ScsWork;

/* SCS returns one of the following integer exit flags:            */
#define SCS_INFEASIBLE_INACCURATE (-7)
#define SCS_UNBOUNDED_INACCURATE (-6)
#define SCS_SIGINT (-5)
#define SCS_FAILED (-4)        /* data/internal error, or iterate not finite */
#define SCS_INDETERMINATE (-3) /* limit reached, no estimate: x, y, s NaN */
#define SCS_INFEASIBLE (-2)    /* primal infeasible, dual unbounded   */
#define SCS_UNBOUNDED (-1)     /* primal unbounded, dual infeasible   */
#define SCS_UNFINISHED (0)     /* never returned, used as placeholder */
#define SCS_SOLVED (1)
#define SCS_SOLVED_INACCURATE (2)

/** This defines the data matrices which should be supplied in compressed
 *  sparse column format with zero based indexing. Row indices within a
 *  column need not be sorted, and a row may appear more than once in a
 *  column: SCS sorts each column of its own copy and sums repeated entries.
 *  The matrices passed in are not modified.
 */
typedef struct {
  /** Matrix values, size: number of non-zeros. */
  scs_float *x;
  /** Matrix row indices, size: number of non-zeros. */
  scs_int *i;
  /** Matrix column pointers, size: `n+1`. */
  scs_int *p;
  /** Number of rows. */
  scs_int m;
  /** Number of columns. */
  scs_int n;
} ScsMatrix;

/** Struct containing all settings. */
typedef struct {
  /** Whether to heuristically rescale the data before solve. */
  scs_int normalize;
  /** Initial dual scaling factor (may be updated if adaptive_scale is on). */
  scs_float scale;
  /** Whether to adaptively update `scale`. */
  scs_int adaptive_scale;
  /** Dynamic diagonal rescaling from residual profiles: 0 = off,
   *  1 = per-row (rescales the R_y diagonal from the row-wise primal
   *  residual profile; one value per non-polyhedral cone block, except
   *  that a real PSD block gets a rank-one form; the default). Requires `adaptive_scale` (silently disabled without
   *  it). */
  scs_int adaptive_diag_scale;
  /** Primal constraint scaling factor. */
  scs_float rho_x;
  /** Maximum iterations to take. */
  scs_int max_iters;
  /** Absolute convergence tolerance. */
  scs_float eps_abs;
  /** Relative convergence tolerance. */
  scs_float eps_rel;
  /** Infeasible convergence tolerance. */
  scs_float eps_infeas;
  /** Douglas-Rachford relaxation parameter. */
  scs_float alpha;
  /** Time limit in secs (can be fractional). */
  scs_float time_limit_secs;
  /** Whether to log progress to stdout. */
  scs_int verbose;
  /** Whether to use warm start (put initial guess in ScsSolution struct). */
  scs_int warm_start;
  /** Memory for acceleration. Set to 0 to disable AA. Must be nonnegative. */
  scs_int acceleration_lookback;
  /** Interval to apply acceleration. */
  scs_int acceleration_interval;
  /** Whether AA uses type-I (1) or type-II (0). */
  scs_int acceleration_type_1;
  /** Tikhonov regularization for the AA least-squares solve.
   *  See `aa_init` in include/aa.h for the sign-encoded modes. */
  scs_float acceleration_regularization;
  /** AA relaxation factor in [0, 2]. 1.0 recovers vanilla AA. */
  scs_float acceleration_relaxation;
  /** String, if set will dump raw prob data to this file. */
  const char *write_data_filename;
  /** String, if set will log data to this csv file (makes SCS very slow). */
  const char *log_csv_filename;
} ScsSettings;

/** Struct containing problem data. */
typedef struct {
  /** A has `m` rows. */
  scs_int m;
  /** A has `n` cols, P has `n` cols and `n` rows. */
  scs_int n;
  /** A is supplied in CSC format (size `m` x `n`). */
  ScsMatrix *A;
  /** P is supplied in CSC format (size `n` x `n`), must be symmetric positive
   * semidefinite. Only pass in the upper triangular entries. If `P = 0` then
   * set `P = SCS_NULL`. */
  ScsMatrix *P;
  /** Dense array for b (size `m`). */
  scs_float *b;
  /** Dense array for c (size `n`). */
  scs_float *c;
} ScsData;

/** Cone data. Rows of data matrix `A` must be specified in this exact order. */
typedef struct {
  /** Number of linear equality constraints (primal zero, dual free). */
  scs_int z;
  /** Number of positive orthant cones. */
  scs_int l;
  /** Upper box values, `len(bu) = len(bl) = max(bsize-1, 0)`. */
  scs_float *bu;
  /** Lower box values, `len(bu) = len(bl) = max(bsize-1, 0)`. */
  scs_float *bl;
  /** Total length of box cone (includes scale `t`). */
  scs_int bsize;
  /** Array of second-order cone constraints, `len(q) = qsize`. */
  scs_int *q;
  /** Length of second-order cone array `q`. */
  scs_int qsize;
  /** Array of semidefinite cone constraints, `len(s) = ssize`. */
  scs_int *s;
  /** Length of semidefinite constraints array `s`. */
  scs_int ssize;
  /** Array of complex semidefinite cone constraints, `len(cs) = cssize`. */
  scs_int *cs;
  /** Length of complex semidefinite constraints array `cs`. */
  scs_int cssize;
  /** Number of primal exponential cone triples. */
  scs_int ep;
  /** Number of dual exponential cone triples. */
  scs_int ed;
  /** Array of power cone params, must be in `[-1, 1]`, negative values are
   * interpreted as specifying the dual cone, `len(p) = psize ` */
  scs_float *p;
  /** Number of (primal and dual) power cone triples. */
  scs_int psize;
#ifdef USE_SPECTRAL_CONES
  /** Array of logdet cone constraints 'len(d) = dsize'. The dimension of a
   * log-det cone is "n" and not "n+2" if the matrix has dimension n */
  scs_int *d;
  /** Length of logdet cone constraints array `d`. */
  scs_int dsize;
  /** Array of nuc norm cone constraints 'len(nuc_m) = len(nuc_n) = nucsize.*/
  scs_int *nuc_m;
  scs_int *nuc_n;
  scs_int nucsize;
  /** Array of ell1-norm cone constraints 'len(ell1) = ell1_size */
  scs_int *ell1;
  scs_int ell1_size;
  /** Array of sum-of-largest-evals cone  */
  scs_int *sl_n;
  scs_int *sl_k;
  scs_int sl_size;
#endif
} ScsCone;

/** Contains primal-dual solution arrays or a certificate of infeasibility.
 *  Check the exit flag to determine whether this contains a solution or a
 *  certificate. If when passed into SCS the members `x`, `y`, `s` are
 *  NULL then SCS will allocate memory for them which should be managed
 *  by the user to prevent memory leaks.
 */
typedef struct {
  /** Primal variable. */
  scs_float *x;
  /** Dual variable. */
  scs_float *y;
  /** Slack variable. */
  scs_float *s;
} ScsSolution;

/** Contains information about the solve run at termination. */
typedef struct {
  /** Number of iterations taken. */
  scs_int iter;
  /** Status string, e.g. 'solved'. */
  char status[128];
  /** Linear system solver used. */
  char lin_sys_solver[128];
  /** Status as scs_int, one of the exit flags defined at the top of scs.h. */
  scs_int status_val;
  /** Number of updates to scale. */
  scs_int scale_updates;
  /** Primal objective. */
  scs_float pobj;
  /** Dual objective. */
  scs_float dobj;
  /** Primal equality residual. */
  scs_float res_pri;
  /** Dual equality residual. */
  scs_float res_dual;
  /** Duality gap. */
  scs_float gap;
  /** Infeasibility cert residual. */
  scs_float res_infeas;
  /** Unbounded cert residual. */
  scs_float res_unbdd_a;
  /** Unbounded cert residual. */
  scs_float res_unbdd_p;
  /** Time taken for setup phase (milliseconds). */
  scs_float setup_time;
  /** Time taken for solve phase (milliseconds). */
  scs_float solve_time;
  /** Final scale parameter. */
  scs_float scale;
  /** Complementary slackness. */
  scs_float comp_slack;
  /** Number of rejected AA steps. */
  scs_int rejected_accel_steps;
  /** Number of accepted AA steps. */
  scs_int accepted_accel_steps;
  /** Detailed Anderson acceleration diagnostics. */
  AaStats aa_stats;
  /** Total time (milliseconds) spent in the linear system solver. */
  scs_float lin_sys_time;
  /** Total time (milliseconds) spent in the cone projection. */
  scs_float cone_time;
  /** Total time (milliseconds) spent in the acceleration routine. */
  scs_float accel_time;
#ifdef SPECTRAL_TIMING_FLAG
  /** Average time (milliseconds) per iteration matrix cone projection */
  scs_float ave_time_matrix_cone_proj;
  /** Average time (milliseconds) per iteration for spectral vector cone
   * projection */
  scs_float ave_time_vector_cone_proj;
#endif
} ScsInfo;

/*
 * Main library API.
 */

/**
 * Initialize SCS and allocate memory.
 *
 * All the inputs must be already allocated in memory before calling. After
 * this function returns then the memory associated with `d`, `k`, and `stgs`
 * can be freed as SCS maintains deep copies of these internally.
 *
 * It performs:
 * - data and settings validation
 * - problem data scaling
 * - automatic parameters tuning (if enabled)
 * - setup linear system solver:
 *      - direct solver: KKT matrix factorization is performed here
 *      - indirect solver: KKT matrix preconditioning is performed here.
 *
 *
 * @param  d      Problem data.
 * @param  k      Cone data.
 * @param  stgs   SCS solve settings.
 * @return        Solver workspace.
 */
ScsWork *scs_init(const ScsData *d, const ScsCone *k, const ScsSettings *stgs);

/**
 * Update the `b` vector, `c` vector, or both, before another solve call.
 *
 * After a solve we can reuse the SCS workspace in another solve if the only
 * problem data that has changed are the `b` and `c` vectors.
 *
 * @param  w            SCS workspace from scs_init (modified in-place).
 * @param  b            New `b` vector (can be `SCS_NULL` if unchanged).
 * @param  c            New `c` vector (can be `SCS_NULL` if unchanged).
 *
 * @return              0 if update successful.
 */
scs_int scs_update(ScsWork *w, scs_float *b, scs_float *c);

/**
 * Change the settings that only the solve reads, before another solve call.
 *
 * Pass a complete settings struct: typically the one given to `scs_init`
 * with the fields you want to change edited. These fields take the new
 * values: `max_iters`, `eps_abs`, `eps_rel`, `eps_infeas`, `alpha`,
 * `time_limit_secs`, `verbose`, `log_csv_filename` and `warm_start` (the
 * last is always replaced by the `warm_start` argument of `scs_solve`). They
 * stay in force for every later solve on this workspace until changed again.
 *
 * Every other field is used by `scs_init` to set up the workspace (data
 * scaling, the factorized matrix, the acceleration memory, ...) and must
 * equal the value that was passed to `scs_init`; `scale` and
 * `adaptive_diag_scale` are compared with the values passed to `scs_init`,
 * not with the values the solver adapted them to. If any of them differs,
 * or a new value fails the same validation `scs_init` applies, an error
 * naming the field is printed, nothing is changed and a negative value is
 * returned. To change a setup setting, create a new workspace.
 *
 * This does not change the setup time reported in `ScsInfo`, does not
 * re-run any part of the setup, and does not reset what the workspace
 * carries from one solve to the next (the adapted `scale`, the
 * `adaptive_diag_scale` multipliers and the acceleration memory). Nothing
 * else in the workspace is touched, so it is deterministic and the same on
 * every linear solver backend. It must not be called while `scs_solve` is
 * running on the same workspace.
 *
 * @param  w     SCS workspace from scs_init (modified in-place).
 * @param  stgs  New settings (read only; SCS keeps its own copy of
 *               `log_csv_filename`).
 *
 * @return       0 if the settings were changed, negative if nothing was
 *               changed.
 */
scs_int scs_update_settings(ScsWork *w, const ScsSettings *stgs);

/**
 * Solve quadratic cone program initialized by scs_init.
 *
 * @param  w            Workspace allocated by scs_init.
 * @param  sol          Solution will be stored here. If members `x`, `y`, `s`
 *                      are NULL then SCS will allocate memory for them which
 *                      must be freed by the caller.
 * @param  info         Information about the solve will be stored here.
 * @param  warm_start   Whether to use the entries of `sol` as warm-start for
 *                      the solve.
 *
 * @return       Flag containing problem status (one of the exit flags
 *               defined at the top of \a scs.h).
 */
scs_int scs_solve(ScsWork *w, ScsSolution *sol, ScsInfo *info,
                  scs_int warm_start);

/**
 * Clean up allocated SCS workspace.
 *
 * @param  w  Workspace allocated by init, will be deallocated.
 */
void scs_finish(ScsWork *w);

/**
 * Solve quadratic cone program defined by data in d and cone k.
 *
 * All the inputs must already be allocated in memory before calling.
 *
 * @param  d      Problem data.
 * @param  k      Cone data.
 * @param  stgs   SCS solver settings.
 * @param  sol    Solution will be stored here. If members `x`, `y`, `s` are
 *                NULL then SCS will allocate memory for them.
 * @param  info   Information about the solve will be stored here.
 * @return        Flag containing problem status (one of the exit flags
 *                defined at the top of \a scs.h).
 */
scs_int scs(const ScsData *d, const ScsCone *k, const ScsSettings *stgs,
            ScsSolution *sol, ScsInfo *info);

/**
 * Helper function to set all settings to default values (see \a glbopts.h).
 *
 * @param  stgs   Settings struct that will be populated.
 */
void scs_set_default_settings(ScsSettings *stgs);

/**
 * Helper function simply returns the current version of SCS as a string.
 *
 * @return       SCS version as a string.
 */
const char *scs_version(void);

#ifdef __cplusplus
}
#endif
#endif
