#!/bin/bash
# csvlog flake experiment (scratch branch, never merged; see README.md).
#
# One arm of the experiment, one step at a time, as the workflow runs it:
#   ARM=<arm> run_arm.sh info|build|trace|tsuite|suite|probe|summary
# Arms: accel-make, accel-cmake, openblas, nolapack (see README.md).
#
# Settings (environment):
#   ARM            the arm (required)
#   SRC            the source tree (default: this checkout)
#   WORK           scratch directory for the builds (default $RUNNER_TEMP/csvx)
#   OUT            results, uploaded as the artifact (default $WORK/out)
#   JOBS           make -j (default 3)
#   TRACE_PROCS    trace step: processes per variant (default 150)
#   TRACE_REPS     trace step: test_csv_log executions per process (default 5)
#   TRACE_SECONDS  trace step: stop starting processes after this (default 900)
#   TSUITE_SECONDS traced full suites: time budget (default 240)
#   SUITE_SECONDS  stock full suites: time budget (default 300)
#   PROC_TIMEOUT   kill any one process after this many seconds (default 300)
#   PROBE_PLACEMENTS, PROBE_REPEATS  probe_blas.c (defaults 64 and 128)
#
# Findings never make a step fail; only a step that cannot do its job (a build
# that fails, a binary that cannot start) exits non-zero.
set -uo pipefail

ARM=${ARM:?set ARM}
HERE=$(cd "$(dirname "$0")" && pwd)
SRC=${SRC:-$(cd "$HERE/../.." && pwd)}
E=$SRC/experiment/csvlog_flake
WORK=${WORK:-${RUNNER_TEMP:-/tmp}/csvx}
OUT=${OUT:-$WORK/out}
JOBS=${JOBS:-3}
TRACE_PROCS=${TRACE_PROCS:-150}
TRACE_REPS=${TRACE_REPS:-5}
TRACE_SECONDS=${TRACE_SECONDS:-900}
TSUITE_SECONDS=${TSUITE_SECONDS:-240}
SUITE_SECONDS=${SUITE_SECONDS:-300}
PROC_TIMEOUT=${PROC_TIMEOUT:-300}
FALLBACK_OPT="-O3 -march=native -fno-math-errno -DSCS_FORCE_PSD_FALLBACK"
B=$WORK/build
mkdir -p "$OUT" "$B"

# builds of this arm: name|kind (make or cmake)|make arguments
builds() {
  case $ARM in
  accel-make)
    echo "normal|make|DLONG=0 USE_LAPACK=1"
    echo "fallback|make|USE_LAPACK=1 OPT=$FALLBACK_OPT"
    ;;
  accel-cmake) echo "cmake|cmake|" ;;
  openblas)
    echo "openblas|make|DLONG=0 USE_LAPACK=1 BLASLDFLAGS=-L$(brew --prefix openblas 2>/dev/null)/lib -lopenblas"
    ;;
  nolapack) echo "nolapack|make|DLONG=0 USE_LAPACK=0" ;;
  *)
    echo "unknown ARM $ARM" >&2
    exit 2
    ;;
  esac
}

# where a build's binaries are (CMake puts them in build/) and where they run
# (the source copy: the tests read data files relative to it)
bindir() { if [ "$2" = cmake ]; then echo "$1/build/bin"; else echo "$1/out"; fi; }

# make with the arguments of a build line (OPT and BLASLDFLAGS hold spaces)
run_make() {
  local dir=$1 args=$2
  shift 2
  local a=()
  case $args in
  *OPT=*) a=(USE_LAPACK=1 "OPT=${args#*OPT=}") ;;
  *BLASLDFLAGS=*) a=(DLONG=0 USE_LAPACK=1 "BLASLDFLAGS=${args#*BLASLDFLAGS=}") ;;
  *) read -r -a a <<<"$args" ;;
  esac
  make -C "$dir" -j"$JOBS" "${a[@]}" "$@" </dev/null
}

copy_tree() {
  rm -rf "$2"
  mkdir -p "$2"
  rsync -a --exclude .git --exclude out --exclude build "$1/" "$2/"
}

step_info() {
  {
    echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "arm: $ARM shard: ${SHARD:-}"
    echo "cpu: $(sysctl -n machdep.cpu.brand_string)"
    echo "hw.model: $(sysctl -n hw.model)"
    echo "hw.ncpu: $(sysctl -n hw.ncpu)"
    echo "hw.perflevel0.physicalcpu: $(sysctl -n hw.perflevel0.physicalcpu 2>/dev/null)"
    echo "hw.perflevel1.physicalcpu: $(sysctl -n hw.perflevel1.physicalcpu 2>/dev/null)"
    echo "hw.memsize: $(sysctl -n hw.memsize)"
    echo "sw_vers: $(sw_vers -productVersion) $(sw_vers -buildVersion)"
    echo "kern.osversion: $(sysctl -n kern.osversion)"
    echo "ImageOS: ${ImageOS:-}"
    echo "ImageVersion: ${ImageVersion:-}"
    echo "runner: ${RUNNER_NAME:-} ${RUNNER_ARCH:-}"
    echo "run: ${GITHUB_RUN_ID:-} attempt ${GITHUB_RUN_ATTEMPT:-}"
    echo "cc: $(cc --version | head -1)"
    echo "sdk: $(xcrun --show-sdk-version 2>/dev/null)"
    echo "machdep.cpu.features: $(sysctl -n machdep.cpu.features 2>/dev/null)"
    sysctl hw.optional 2>/dev/null | grep -E 'FEAT_SME|FEAT_BF16|AdvSIMD|arm64' | tr '\n' ' '
    echo
  } | tee "$OUT/env.txt"
}

step_build() {
  local name kind args d t bd
  : >"$OUT/linkage.txt"
  while IFS='|' read -r -u 3 name kind args; do
    for t in stock trace; do
      d=$B/$name-$t
      echo "=== build $name ($kind) $t: $args"
      copy_tree "$SRC" "$d"
      if [ $t = trace ]; then
        (cd "$d" && patch -p1 -s <"$E/scs_trace.patch") || return 1
        [ -z "$(find "$d" -name '*.rej' -o -name '*.orig' | head -1)" ] || return 1
        if [ "$kind" = cmake ]; then
          cat "$E/driver_rules.cmake" >>"$d/CMakeLists.txt"
        else
          cat "$E/driver_rules.mk" >>"$d/Makefile"
        fi
      fi
      if [ "$kind" = cmake ]; then
        # the CMake mac job: cmake -DBUILD_TESTING=ON -DUSE_APPLE_ACCELERATE=ON
        cmake -S "$d" -B "$d/build" -DBUILD_TESTING=ON </dev/null \
          -DUSE_APPLE_ACCELERATE=ON -DCMAKE_INSTALL_PREFIX:PATH="$d/inst" \
          >"$OUT/cmake_$t.log" 2>&1 || { cat "$OUT/cmake_$t.log"; return 1; }
        grep -iE 'BLAS|LAPACK|Accelerate' "$OUT/cmake_$t.log" | head -20
        cmake --build "$d/build" -j "$JOBS" </dev/null >"$OUT/build_${name}_$t.log" 2>&1 ||
          { tail -50 "$OUT/build_${name}_$t.log"; return 1; }
      else
        if [ $t = trace ]; then
          run_make "$d" "$args" test out/csvx_driver_indirect \
            out/csvx_driver_direct >"$OUT/build_${name}_$t.log" 2>&1 ||
            { tail -50 "$OUT/build_${name}_$t.log"; return 1; }
        else
          run_make "$d" "$args" test >"$OUT/build_${name}_$t.log" 2>&1 ||
            { tail -50 "$OUT/build_${name}_$t.log"; return 1; }
        fi
      fi
      bd=$(bindir "$d" "$kind")
      for x in "$bd"/run_tests_indirect "$bd"/run_tests_direct \
        "$bd"/csvx_driver_indirect "$bd"/csvx_driver_direct \
        "$d"/build/lib/libscsindir.dylib "$d"/build/lib/libscsdir.dylib; do
        [ -f "$x" ] || continue
        echo "--- $name-$t/$(basename "$x")" >>"$OUT/linkage.txt"
        otool -L "$x" >>"$OUT/linkage.txt"
      done
    done
  done 3< <(builds)
  grep -E -- '---|Accelerate|vecLib|libBLAS|libLAPACK|openblas|libscs' "$OUT/linkage.txt" || true
  # every binary the later steps run must exist
  for v in $(variants | cut -d'|' -f2) $(suites stock | cut -d'|' -f2) $(suites trace | cut -d'|' -f2); do
    [ -x "$v" ] || { echo "missing $v" >&2; return 1; }
  done
}

# variants of the trace: tag|binary|working directory
variants() {
  local name kind args d bd s
  while IFS='|' read -r -u 3 name kind args; do
    d=$B/$name-trace
    bd=$(bindir "$d" "$kind")
    for s in indirect direct; do
      echo "$ARM.$name.$s|$bd/csvx_driver_$s|$d"
    done
  done 3< <(builds)
}

# one process under a watchdog: perl's alarm kills it after PROC_TIMEOUT s
watchdog() { perl -e 'alarm shift @ARGV; exec @ARGV or die "exec: $!"' "$PROC_TIMEOUT" "$@"; }

step_trace() {
  local tag bin wd p rc deadline=$((SECONDS + TRACE_SECONDS)) rounds=0 v
  local -a V
  mkdir -p "$OUT/trace" "$OUT/ref" "$OUT/dumps" "$OUT/shapes" "$WORK/wd"
  while IFS= read -r -u 3 v; do V+=("$v"); done 3< <(variants)
  for ((p = 1; p <= TRACE_PROCS; ++p)); do
    if [ $SECONDS -ge $deadline ]; then
      echo "::warning::trace step of $ARM stopped at its time budget after $rounds of $TRACE_PROCS rounds"
      break
    fi
    for v in "${V[@]}"; do
      IFS='|' read -r tag bin wd <<<"$v"
      mkdir -p "$WORK/wd/$tag"
      # the driver runs in its own directory (it writes test_csv_log.csv)
      (cd "$WORK/wd/$tag" && CSVX_OUT="$OUT/trace/$tag.jsonl" \
        CSVX_REF="$OUT/ref/$tag.bin" CSVX_TAG="$tag" CSVX_KIND=drv \
        CSVX_DUMPDIR="$OUT/dumps" CSVX_MAXDUMPS=2 \
        CSVX_SHAPES="$OUT/shapes/$tag.txt" \
        watchdog "$bin" "$TRACE_REPS" </dev/null >"$WORK/wd/$tag/last.log" 2>&1)
      rc=$?
      if [ $rc -ne 0 ]; then
        echo "process $p of $tag: exit status $rc" | tee -a "$OUT/trace/errors.txt"
        tail -20 "$WORK/wd/$tag/last.log" >>"$OUT/trace/errors.txt"
        if [ $p -eq 1 ]; then
          cat "$WORK/wd/$tag/last.log"
          return 1 # the driver does not run at all: a bug of the experiment
        fi
      fi
      if grep -q "FAILED: test_csv_log" "$WORK/wd/$tag/last.log"; then
        cp "$WORK/wd/$tag/last.log" "$OUT/trace/failed_${tag}_p$p.log"
      fi
    done
    rounds=$p
  done
  echo "rounds $rounds procs $TRACE_PROCS reps $TRACE_REPS seconds $SECONDS" >"$OUT/trace/rounds_$ARM.txt"
  wc -l "$OUT"/trace/*.jsonl || true
  return 0
}

# the full suites of a build kind (traced or stock): tag|binary|directory
suites() {
  local t=$1 name kind args d bd s
  while IFS='|' read -r -u 3 name kind args; do
    d=$B/$name-$t
    bd=$(bindir "$d" "$kind")
    for s in indirect direct; do
      echo "$ARM.$name.$s|$bd/run_tests_$s|$d"
    done
  done 3< <(builds)
}

# full suites in rotation for a time budget; one record file per run
loop_suites() {
  local t=$1 budget=$2 dir=$3 n=0 rc t0 tag bin wd v
  local -a V
  local deadline=$((SECONDS + budget))
  mkdir -p "$dir"
  while IFS= read -r -u 3 v; do V+=("$v"); done 3< <(suites "$t")
  while [ $SECONDS -lt $deadline ]; do
    for v in "${V[@]}"; do
      [ $SECONDS -lt $deadline ] || break
      IFS='|' read -r tag bin wd <<<"$v"
      n=$((n + 1))
      t0=$SECONDS
      (cd "$wd" && CSVX_OUT="$OUT/trace/$tag.jsonl" CSVX_REF="$OUT/ref/$tag.bin" \
        CSVX_TAG="$tag" CSVX_KIND=suite CSVX_DUMPDIR="$OUT/dumps" \
        CSVX_MAXDUMPS=2 watchdog "$bin" </dev/null >"$WORK/suite_last.log" 2>&1)
      rc=$?
      {
        echo "bin=$tag kind=$t rc=$rc secs=$((SECONDS - t0))"
        grep -E "test_csv_log|^csvx:|^FAILED|TEST FAILED|ALL TESTS PASSED|TEST COUNT|^Tests run" "$WORK/suite_last.log"
      } >"$dir/run_$(printf %04d $n).txt"
      if [ $rc -ne 0 ]; then
        cp "$WORK/suite_last.log" "$dir/run_$(printf %04d $n)_full.log"
      fi
    done
  done
  echo "$n full-suite runs"
}

step_tsuite() {
  mkdir -p "$OUT/trace" "$OUT/ref" "$OUT/dumps"
  loop_suites trace "$TSUITE_SECONDS" "$OUT/tsuite"
}

step_suite() { loop_suites stock "$SUITE_SECONDS" "$OUT/suite"; }

step_probe() {
  local libs=accelerate p
  mkdir -p "$OUT/probe" "$WORK/probe"
  cc -O2 -o "$WORK/probe/probe_accelerate" "$E/probe_blas.c" -llapack -lblas || return 1
  if [ "$ARM" = openblas ]; then
    cc -O2 -o "$WORK/probe/probe_openblas" "$E/probe_blas.c" \
      -L"$(brew --prefix openblas)/lib" -lopenblas || return 1
    libs="accelerate openblas"
  fi
  local shapes=("$E/probe_control.txt" "$E/shapes.txt")
  for p in "$OUT"/shapes/*.txt; do [ -f "$p" ] && shapes+=("$p"); done
  for p in $libs; do
    otool -L "$WORK/probe/probe_$p" | tail -n +2
    watchdog "$WORK/probe/probe_$p" "${shapes[@]}" >"$OUT/probe/${p}_default.jsonl" || return 1
    VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
      watchdog "$WORK/probe/probe_$p" "${shapes[@]}" >"$OUT/probe/${p}_1thread.jsonl" || return 1
    # the shapes that differ, if any (none is not an error)
    grep -v '"addr_differs":0,"repeats":[0-9]*,"repeat_differs":0' "$OUT/probe/${p}_default.jsonl" "$OUT/probe/${p}_1thread.jsonl" | head -20 || true
  done
  return 0
}

step_summary() { python3 "$E/analyze.py" --markdown "$OUT"; }

case ${1:-} in
info) step_info ;;
build) step_build ;;
trace) step_trace ;;
tsuite) step_tsuite ;;
suite) step_suite ;;
probe) step_probe ;;
summary) step_summary ;;
*)
  echo "usage: ARM=<arm> $0 info|build|trace|tsuite|suite|probe|summary" >&2
  exit 2
  ;;
esac
