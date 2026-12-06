# test_csv_log flake experiment

**Scratch branch `claude/csvlog-flake-experiment`. Never merge it.** It exists
to run one diagnostic workflow on GitHub's macOS runners. On this branch
`src/`, `include/`, `linsys/` and `test/` are identical to master; every
other workflow is deleted so that a push runs only this one.

## Why

`test_csv_log` solves the same problem in two workspaces, one without and one
with CSV logging, and requires the two to agree bit for bit. On master's
macOS CI it failed about 2 times in 1,180 executions, both on
macos-26-arm64 (macOS 26.7.2):

- CMake run 46701452130, attempt 1: QDLDL (direct), both workspaces 275 and
  200 iterations, results differ in the last bits.
- Build and Test run 47550453258, job mac (0, 1), the
  `SCS_FORCE_PSD_FALLBACK` step: CG (indirect), 101 against 100 iterations.

Hypotheses:

- **H1**: Accelerate returns other last bits for equal inputs, depending on
  the address of the arrays or from one call to the next.
- **H2**: SCS's own code turns equal values into different ones (an
  uninitialised read, an order that depends on something it should not).
- **H3**: the machine below the library (the VM or the hardware).

## What a job does

Each job builds one *arm* twice from the checkout: a stock copy and a traced
copy. The traced copy is a scratch copy of the tree with `scs_trace.patch`
applied, which `#include`s `csvx_rt.c` into `src/scs.c` and wraps
`test_csv_log`. Nothing in the checkout is changed. Steps (all in
`run_arm.sh`):

1. `info`: CPU, model, cores, memory, macOS, runner image (`env.txt`).
2. `build`: stock and traced builds, `otool -L` of every binary
   (`linkage.txt`), so the library each one runs on is on record.
3. `trace`: `csvx_driver_{indirect,direct}` run `test_csv_log` 5 times per
   process, in many processes. Every execution records, for both
   workspaces:
   - every BLAS/LAPACK call: routine, shape and flags, solve, iteration and
     step, a hash of each input it reads and of each output, and each array's
     address mod 64 and mod 4096;
   - SCS's state after every step of every iteration (setup, aa, normalize,
     linsys, cones, rsk, dual, safeguard, resid, check, log) and the solution
     at the end of each solve.

   It then compares workspace 0 with workspace 1, and each workspace with the
   same workspace of the job's first execution (the reference, one per build
   and linear solver), and classifies the first difference (below).
4. `tsuite`: the traced `run_tests_*` (the whole suite, `test_csv_log` traced
   inside it and compared with the same reference) in a loop for 4 minutes.
5. `suite`: the stock `run_tests_*` binaries, as CI runs them, in a loop for
   5 minutes, counting `test_csv_log` failures.
6. `probe`: `probe_blas.c` calls the library at every shape in `shapes.txt`
   and at the shapes this job's references recorded, at 64 placements of the
   arrays (16-byte steps and pseudo-random page offsets) and 128 repeats at
   one address, with the default threads and with one thread, and reports any
   output that differs. `ddot` with n = 1000, which SCS does not call here,
   is a positive control for Accelerate, whose dot products of 900 entries
   and more depend on alignment: on an Apple M4 60 of 63 placements gave
   other bits (OpenBLAS: 0 of 63), and no repeat did.
7. `summary`: `analyze.py --markdown` writes the job's table to the job
   summary.

The job uploads everything it wrote as the artifact
`csvlog-flake-<arm>-<shard>-attempt<n>` (kept 30 days; the attempt number
keeps a re-run from colliding with an earlier attempt's artifacts).
Findings never make a job fail. A step fails only if the experiment itself
cannot run (a build that does not compile, a driver that does not start).

## Classes of the first difference

- **i, library**: a BLAS/LAPACK call whose inputs all hash equal and whose
  outputs differ. This is H1 (or H3 below the library).
- **ii, SCS**: a record whose inputs differ while every earlier record matched:
  a step's state, or the values SCS passed to a call. This is H2.
- **iii, other**: the sequences part without an earlier value difference
  (another routine, shape, step or iteration), one is longer, or the test
  failed with identical traces.

Each difference also records whether the array addresses of that call were
equal mod 64 and mod 4096 in the two executions, which tells
address-dependent rounding from call-to-call variation.

## Arms and allocation

8 jobs on `macos-latest`, 40-minute limit, at most 4 at once. Each arm runs
in 2 jobs (shards 1 and 2). Shard is the first matrix key, so if GitHub
starts the matrix in order, as it usually does, shard 1 of every arm runs
first and the two shards of an arm run at different times, likely on
different machines. That is not guaranteed; `env.txt` records the runner
name either way.

| arm | builds (traced and stock) | trace variants | processes per variant per job |
|---|---|---|---|
| accel-make | Makefile `DLONG=0 USE_LAPACK=1`, and `USE_LAPACK=1 OPT="-O3 -march=native -fno-math-errno -DSCS_FORCE_PSD_FALLBACK"` (the CI fallback step); Accelerate | 4 (2 builds x CG, QDLDL) | 250 |
| accel-cmake | `cmake -DBUILD_TESTING=ON -DUSE_APPLE_ACCELERATE=ON` (the CMake mac job) | 2 (CG, QDLDL) | 500 |
| openblas | Makefile `DLONG=0 USE_LAPACK=1` linked to Homebrew OpenBLAS | 2 | 500 |
| nolapack | Makefile `DLONG=0 USE_LAPACK=0` (no BLAS/LAPACK calls at all) | 2 | 420 |

That is 5,000 executions per job planned (4,200 for nolapack), 10,000 per
arm (8,400). The trace step stops starting processes after 15 minutes
(`TRACE_SECONDS`) and says so in a warning. The openblas arm installs
OpenBLAS with `brew install openblas`; if that fails, the job warns, marks
the arm skipped (`SKIPPED` in the artifact) and succeeds.

The sizing comes from the trace step on an Apple M4 Mac (macOS 26.5.2),
1,000 executions per arm, process starts included: 63 ms per execution for
accel-make and accel-cmake, 62 ms for openblas (1,500 executions), 78 ms for
nolapack. On a runner 2 times slower the planned processes take 620 to 660
seconds; on one 3 times slower the 15-minute limit cuts them at about 3,800
to 4,800 executions per job, still more than 3,000 per arm.

## How to read the results

```sh
# the run of the latest push to the branch
gh run list -R cvxgrp/scs -b claude/csvlog-flake-experiment -w "csvlog flake experiment"
# all 8 artifacts into one directory: about 150 MB if nothing differs, each
# dump adds 3 to 13 MB (check df -h first)
gh run download <run-id> -R cvxgrp/scs -D /some/new/dir
python3 experiment/csvlog_flake/analyze.py /some/new/dir
```

`analyze.py` prints, per arm, the executions, the mismatches between the
workspaces and against the job's first execution, the first differences by
class and routine or step, the full-suite loops and the probe, then a
verdict per arm and overall:

- any class ii, any traced mismatch in the nolapack arm, or any
  `test_csv_log` failure in the nolapack arm's full suites: **H2** (the fix
  PR, which keeps the bit-for-bit comparison only without USE_LAPACK, is
  then not sufficient);
- class i only, in the Accelerate or OpenBLAS arms: **H1** (with the
  addresses, which separate address from call-to-call variation; H1 and H3
  cannot be told apart from inside the process);
- class iii only: neither is shown, read the examples;
- no traced difference, but `test_csv_log` failed in the full suites of a
  USE_LAPACK arm: **reproduced in the full suites, not traced**, naming the
  arms. That is consistent with H1 but does not show it;
- no difference anywhere: not reproduced. Each arm's line gives the
  probability of seeing none at the CI rate if executions failed
  independently; if the flake depends on the runner machine or on the
  full-suite context, that number is far too small.

Full-suite runs that exit non-zero without naming a failed test (a crash or
the watchdog) are listed separately; their output is in
`suite/run_<n>_full.log` or `tsuite/run_<n>_full.log`.

Each job's summary on GitHub is the same report for that job alone; the
verdict over every arm needs all the artifacts.

One job's directory (`$RUNNER_TEMP/csvx/out`, the artifact) holds:

| path | what |
|---|---|
| `env.txt`, `linkage.txt` | the runner and the libraries each binary links |
| `trace/<tag>.jsonl` | one JSON line per execution (verdict, iterations, first differences, addresses) |
| `trace/errors.txt`, `trace/failed_*.log` | processes that did not exit 0, executions whose test failed |
| `ref/<tag>.bin` | the reference records (the job's first execution) |
| `dumps/dump_<tag>_<n>.bin` | all records of the first 2 differing executions per tag |
| `shapes/<tag>.txt` | the shapes the reference called, input of the probe |
| `suite/`, `tsuite/` | one file per full-suite run (`rc`, the test lines) |
| `probe/<lib>_<threads>.jsonl` | the probe, one line per shape |

To see the records around a difference:
`python3 analyze.py --dump dumps/dump_<tag>_0.bin ref/<tag>.bin`.

### Repeating the run

A null result is weak. The stock suite loop, the only place a flake that
needs the untraced binaries can show, ran 7 to 9 suites a minute on an
Apple M4, so about 35 to 45 in its 5 minutes on a runner as fast, split
over 2 or 4 binaries; and the 4 Accelerate jobs sample only 4 runner
machines. Repeat with `gh run rerun <run-id> -R cvxgrp/scs` or another push
to the branch. Each attempt's artifacts carry its number; download all of
them into one directory (check that every attempt is there) and
`analyze.py` adds them up. `workflow_dispatch` does not work here: GitHub
dispatches only workflows whose file is on the default branch, and this one
never will be.

## Running it locally

```sh
ARM=accel-make WORK=/some/scratch/dir TRACE_PROCS=1 SUITE_SECONDS=60 \
  bash experiment/csvlog_flake/run_arm.sh build   # then trace, tsuite, suite, probe, summary
```

Test-only switches, which the workflow never sets, check that the trace
catches a difference: `CSVX_FLIP_CALL=exec:ws:routine:k:elem` flips the last
bit of one output of one library call, `CSVX_FLIP_STEP=exec:ws:mark:solve:iter:elem`
one value of SCS's state after a step (see the top of `csvx_rt.c`).
`analyze.py` warns if any execution ran with a flip.

## Files

| file | what |
|---|---|
| `scs_trace.patch` | hooks in `src/scs.c` and the wrapper in `test/problems/test_csv_log.h`, applied to a scratch copy |
| `csvx_rt.c` | the trace runtime: BLAS/LAPACK wrappers, step marks, comparison, output |
| `csvx_driver.c`, `driver_rules.mk`, `driver_rules.cmake` | the driver that runs `test_csv_log` N times, built like the test binaries |
| `probe_blas.c`, `shapes.txt`, `probe_control.txt` | the library probe and its shapes |
| `run_arm.sh` | one arm, one step at a time, as the workflow runs it |
| `analyze.py` | the report and the verdict |
