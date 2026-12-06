#!/usr/bin/env python3
"""csvlog flake experiment (scratch branch, never merged; see README.md).

Reads the results of one job (the directory run_arm.sh writes) or of a whole
run (a directory of artifacts from `gh run download`), and prints, per arm
and overall: executions of test_csv_log, mismatches between the two
workspaces and against each job's first execution, the first divergences by
class (i library, ii SCS's own code, iii other) and routine or step, the
full-suite loops, the BLAS probe, and which hypothesis the data support.

  analyze.py DIR                 plain text, every job found under DIR
  analyze.py --markdown DIR      the same as Markdown (the job summary)
  analyze.py --dump DUMP REF     the records around the first difference
                                 between a dump and the reference file

Only the standard library; no network.
"""
import collections
import json
import math
import os
import re
import struct
import sys

CI_RATE = 2 / 1180  # test_csv_log failures per macOS execution in CI (findings)
ARMS = ["accel-make", "accel-cmake", "openblas", "nolapack"]
LAPACK_ARMS = {"accel-make", "accel-cmake", "openblas"}
ACCEL_ARMS = {"accel-make", "accel-cmake"}


def read_env(path):
    env = {}
    try:
        with open(path) as f:
            for line in f:
                if ":" in line:
                    k, v = line.split(":", 1)
                    env[k.strip()] = v.strip()
    except OSError:
        pass
    return env


def find_jobs(root):
    jobs = []
    for d, _dirs, files in os.walk(root):
        if "env.txt" in files:
            jobs.append(d)
    return sorted(jobs)


def div_key(d):
    """class and where: routine for (i), step or routine for (ii)"""
    if not d:
        return None
    what = d.get("what") or ""
    if d["cls"] == "i":
        return ("i", what)
    if d["cls"] == "ii":
        step = d.get("step") or ""
        return ("ii", what + (" after " + step if what.startswith("mark") else " in " + step))
    return ("iii", d.get("why", ""))


def load_job(d):
    job = {"dir": d, "env": read_env(os.path.join(d, "env.txt"))}
    arm = job["env"].get("arm", "").split()
    job["arm"] = arm[0] if arm else "?"
    job["shard"] = arm[2] if len(arm) > 2 else ""
    tags = collections.OrderedDict()
    bad = 0
    tdir = os.path.join(d, "trace")
    if os.path.isdir(tdir):
        for fn in sorted(os.listdir(tdir)):
            if not fn.endswith(".jsonl"):
                continue
            recs = []
            with open(os.path.join(tdir, fn)) as f:
                for line in f:
                    try:
                        recs.append(json.loads(line))
                    except ValueError:
                        bad += 1
            tags[fn[:-6]] = recs
    job["tags"] = tags
    job["bad_lines"] = bad
    job["errors"] = ""
    ep = os.path.join(tdir, "errors.txt")
    if os.path.exists(ep):
        with open(ep) as f:
            job["errors"] = f.read()
    job["suite"] = load_suites(os.path.join(d, "suite"))
    job["tsuite"] = load_suites(os.path.join(d, "tsuite"))
    job["probe"] = {}
    pdir = os.path.join(d, "probe")
    if os.path.isdir(pdir):
        for fn in sorted(os.listdir(pdir)):
            if fn.endswith(".jsonl"):
                rows = []
                with open(os.path.join(pdir, fn)) as f:
                    for line in f:
                        try:
                            rows.append(json.loads(line))
                        except ValueError:
                            pass
                job["probe"][fn[:-6]] = rows
    job["skipped"] = os.path.exists(os.path.join(d, "SKIPPED"))
    return job


def load_suites(d):
    runs = []
    if not os.path.isdir(d):
        return runs
    for fn in sorted(os.listdir(d)):
        if not re.match(r"run_\d+\.txt$", fn):
            continue
        with open(os.path.join(d, fn)) as f:
            lines = f.read().splitlines()
        if not lines:
            continue
        hdr = dict(kv.split("=", 1) for kv in lines[0].split() if "=" in kv)
        body = lines[1:]
        r = {
            "bin": hdr.get("bin", "?"),
            "rc": int(hdr.get("rc", "-1")),
            "secs": int(hdr.get("secs", "0")),
            "csv_failed": [l for l in body if l.startswith("FAILED: test_csv_log")],
            "failed": [l for l in body if l.startswith("FAILED:")],
            "csv_lines": [l for l in body if l.startswith("test_csv_log:")],
            "passed": any("ALL TESTS PASSED" in l for l in body),
            "csvx": [l for l in body if l.startswith("csvx:")],
        }
        # exited non-zero without naming a failed test: a crash, a signal or
        # the watchdog (run_<n>_full.log next to the record has the output)
        r["abnormal"] = r["rc"] != 0 and not r["failed"]
        runs.append(r)
    return runs


def tag_stats(recs):
    s = {
        "execs": len(recs), "drv": 0, "suite": 0, "verdict": collections.Counter(),
        "ws_mis": 0, "x_mis": 0, "first": collections.Counter(),
        "first_ws": collections.Counter(), "first_x": collections.Counter(),
        "digests": collections.Counter(), "dropped": 0, "flipped": 0,
        "place_ws_unprobed64": 0, "place_x_unprobed64": 0, "examples": [],
        "iters": collections.Counter(), "ms": [],
    }
    for r in recs:
        s[r.get("kind", "drv") if r.get("kind") in ("drv", "suite") else "drv"] += 1
        s["verdict"][r["verdict"]] += 1
        s["digests"][tuple(r.get("digest", []))] += 1
        s["dropped"] += sum(r.get("dropped", [0, 0]))
        s["flipped"] += sum(r.get("flipped", [0, 0]))
        s["ms"].append(r.get("ms", 0))
        sol = r.get("solves") or []
        s["iters"][tuple(tuple(x["iter"]) if x else None for x in sol)] += 1
        ws = r.get("ws")
        xs = [r.get("x0"), r.get("x1")]
        if ws:
            s["ws_mis"] += 1
            s["first_ws"][div_key(ws)] += 1
        if any(xs):
            s["x_mis"] += 1
            for x in xs:
                if x:
                    s["first_x"][div_key(x)] += 1
        for d in [ws] + xs:
            if d:
                s["first"][div_key(d)] += 1
        if (ws or any(xs)) and len(s["examples"]) < 3:
            s["examples"].append(r)
        pw = r.get("place_ws") or {}
        if pw.get("unprobed_apart64"):
            s["place_ws_unprobed64"] += 1
        if any((r.get(k) or {}).get("unprobed_apart64") for k in ("place_x0", "place_x1")):
            s["place_x_unprobed64"] += 1
    return s


def fmt_div(d):
    if not d:
        return "none"
    out = "class %s: %s (%s)" % (d["cls"], d.get("what", ""), d.get("why", ""))
    if d.get("a"):
        a, b = d["a"], d["b"]
        out += "; solve %s iteration %s, step %s, dims %s flags %r" % (
            d.get("solve"), d.get("iter"), d.get("step"), a.get("dims"), a.get("flags"))
        out += "; addresses mod 4096 %s vs %s (mod 64 %s vs %s)" % (
            a.get("addr"), b.get("addr"), [x % 64 for x in a.get("addr", [])],
            [x % 64 for x in b.get("addr", [])])
        out += "; inputs equal %s, outputs equal %s" % (a.get("in_eq"), a.get("out_eq"))
    return out


def poisson_zero(n, rate):
    return math.exp(-n * rate)


def analyze(root):
    jobs = [load_job(d) for d in find_jobs(root)]
    arms = collections.OrderedDict((a, []) for a in ARMS)
    for j in jobs:
        arms.setdefault(j["arm"], []).append(j)
    report = {"jobs": jobs, "arms": collections.OrderedDict()}
    for arm, js in arms.items():
        A = {
            "jobs": len(js), "skipped_jobs": sum(j["skipped"] for j in js),
            "execs": 0, "drv": 0, "suite_execs": 0, "ws_mis": 0, "x_mis": 0,
            "fail": 0, "first": collections.Counter(), "first_ws": collections.Counter(),
            "first_x": collections.Counter(), "cls": collections.Counter(),
            "suite_runs": 0, "suite_csv_fail": 0, "suite_other_fail": 0,
            "suite_abnormal": 0, "tsuite_runs": 0, "tsuite_csv_fail": 0,
            "tsuite_abnormal": 0, "cpus": collections.Counter(),
            "os": collections.Counter(), "images": collections.Counter(),
            "examples": [], "dropped": 0, "flipped": 0, "bad_lines": 0,
            "errors": 0, "per_tag": collections.OrderedDict(),
            "place_ws_unprobed64": 0, "place_x_unprobed64": 0,
            "probe": collections.Counter(), "probe_diffs": [], "probe_control": [],
        }
        for j in js:
            env = j["env"]
            A["cpus"][env.get("cpu", "?") + ", " + env.get("hw.ncpu", "?") + " cpus, " +
                      env.get("hw.model", "?")] += 1
            A["os"][env.get("sw_vers", "?")] += 1
            A["images"][env.get("ImageOS", "?") + " " + env.get("ImageVersion", "?")] += 1
            A["bad_lines"] += j["bad_lines"]
            A["errors"] += j["errors"].count("exit status")
            for tag, recs in j["tags"].items():
                s = tag_stats(recs)
                T = A["per_tag"].setdefault(tag, {"execs": 0, "ws_mis": 0, "x_mis": 0,
                                                  "fail": 0, "digests": collections.Counter(),
                                                  "jobs_digest": [], "iters": collections.Counter(),
                                                  "ms": []})
                T["execs"] += s["execs"]
                T["ws_mis"] += s["ws_mis"]
                T["x_mis"] += s["x_mis"]
                T["fail"] += s["verdict"].get("FAIL", 0)
                T["digests"].update(s["digests"])
                T["iters"].update(s["iters"])
                T["ms"] += s["ms"]
                if s["digests"]:
                    T["jobs_digest"].append((j["dir"], s["digests"].most_common(1)[0][0]))
                A["execs"] += s["execs"]
                A["drv"] += s["drv"]
                A["suite_execs"] += s["suite"]
                A["ws_mis"] += s["ws_mis"]
                A["x_mis"] += s["x_mis"]
                A["fail"] += s["verdict"].get("FAIL", 0)
                A["first"].update(s["first"])
                A["first_ws"].update(s["first_ws"])
                A["first_x"].update(s["first_x"])
                A["dropped"] += s["dropped"]
                A["flipped"] += s["flipped"]
                A["place_ws_unprobed64"] += s["place_ws_unprobed64"]
                A["place_x_unprobed64"] += s["place_x_unprobed64"]
                for k, v in s["first"].items():
                    A["cls"][k[0]] += v
                for ex in s["examples"]:
                    if len(A["examples"]) < 4:
                        A["examples"].append(ex)
            for r in j["suite"]:
                A["suite_runs"] += 1
                A["suite_csv_fail"] += bool(r["csv_failed"])
                A["suite_other_fail"] += bool(set(r["failed"]) - set(r["csv_failed"]))
                A["suite_abnormal"] += r["abnormal"]
            for r in j["tsuite"]:
                A["tsuite_runs"] += 1
                A["tsuite_csv_fail"] += bool(r["csv_failed"])
                A["tsuite_abnormal"] += r["abnormal"]
            for name, rows in j["probe"].items():
                for row in rows:
                    if row.get("skipped"):
                        A["probe"]["skipped"] += 1
                        continue
                    if row.get("src") == "probe_control.txt":
                        A["probe_control"].append((name, row["shape"], row["addr_differs"],
                                                   row["placements"], row["repeat_differs"],
                                                   row["repeats"]))
                        continue
                    A["probe"][name + " shapes"] += 1
                    if row["addr_differs"]:
                        A["probe"][name + " address-differs"] += 1
                    if row["repeat_differs"]:
                        A["probe"][name + " repeat-differs"] += 1
                    if row["addr_differs"] or row["repeat_differs"]:
                        A["probe_diffs"].append((name, row["shape"], row["addr_differs"],
                                                 row["placements"], row["repeat_differs"],
                                                 row["repeats"]))
        report["arms"][arm] = A
    report["probe_cross"] = probe_cross(jobs)
    report["verdict"] = verdict(report)
    return report


def probe_cross(jobs):
    """probe outputs (reference placement) compared between runners (the same
    library and thread setting in different jobs) and between thread settings
    (default and one thread in the same job)"""
    by = collections.defaultdict(dict)
    for j in jobs:
        for name, rows in j["probe"].items():
            lib, _, threads = name.partition("_")
            for row in rows:
                if "hash" in row and row.get("src") != "probe_control.txt":
                    by[(lib, row["shape"])][(j["dir"], threads)] = row["hash"]
    runners, threads = [], []
    for (lib, shape), hs in by.items():
        for th in ("default", "1thread"):
            vals = [h for (d, t), h in hs.items() if t == th]
            if len(set(vals)) > 1:
                runners.append((lib + " " + th, shape, len(set(vals)), len(vals)))
        for (d, t), h in hs.items():
            if t == "default" and (d, "1thread") in hs and hs[(d, "1thread")] != h:
                threads.append((lib, shape, d))
    return {"compared": len(by), "differ": runners, "threads": threads}


def suite_fails(a):
    """test_csv_log failures in an arm's full-suite loops (stock and traced)"""
    return a["suite_csv_fail"] + a["tsuite_csv_fail"]


def runs_word(n):
    return "%d run%s" % (n, "" if n == 1 else "s")


def suite_note(a):
    """an arm's full-suite loops in one phrase, for the verdict"""
    if a["suite_runs"] + a["tsuite_runs"] == 0:
        return "no full-suite runs"
    s = ("test_csv_log failed in %d of %d stock and %d of %d traced full-suite runs"
         % (a["suite_csv_fail"], a["suite_runs"], a["tsuite_csv_fail"], a["tsuite_runs"]))
    ab = a["suite_abnormal"] + a["tsuite_abnormal"]
    if ab:
        s += ("; %s exited non-zero without naming a failed test (a crash or the "
              "watchdog: read suite/ and tsuite/run_*_full.log)" % runs_word(ab))
    return s


def verdict(rep):
    lines = []
    arms = rep["arms"]
    tot = {k: sum(a[k] for a in arms.values()) for k in ("execs", "ws_mis", "x_mis")}
    cls = collections.Counter()
    for a in arms.values():
        cls.update(a["cls"])
    per_arm = {}
    for name, a in arms.items():
        if a["jobs"] == 0:
            continue
        note = suite_note(a)
        mis = a["ws_mis"] + a["x_mis"]
        h2 = "; in this no-LAPACK arm that counts for H2" if name == "nolapack" else ""
        if a["execs"] == 0:
            per_arm[name] = "no traced executions%s" % (
                " (arm skipped: brew install openblas failed)" if a["skipped_jobs"] else "")
            if a["suite_runs"] + a["tsuite_runs"]:
                per_arm[name] += "; " + note
                if suite_fails(a):
                    per_arm[name] = "REPRODUCED IN THE FULL SUITES, NOT TRACED: " + per_arm[name] + h2
            continue
        if mis == 0 and suite_fails(a):
            per_arm[name] = (
                "REPRODUCED IN THE FULL SUITES, NOT TRACED: %s, while none of the %d traced "
                "executions differed%s" % (note, a["execs"], h2))
        elif mis == 0:
            p = poisson_zero(a["execs"], CI_RATE)
            per_arm[name] = (
                "no difference in %d traced executions (%d workspace pairs and %d against the "
                "job's first execution); at the CI rate of about 2 in 1,180 one would expect "
                "%.2g failing executions and, if executions failed independently of each "
                "other and of the runner, none at all with probability %.2g; %s"
                % (a["execs"], a["execs"], a["execs"], a["execs"] * CI_RATE, p, note))
        else:
            parts = ", ".join("%s: %d" % ("class " + k, v) for k, v in sorted(a["cls"].items()))
            top = "; ".join("%s %s (%d)" % (k[0], k[1], v) for k, v in a["first"].most_common(4))
            per_arm[name] = ("%d of %d traced executions differ between the workspaces, %d from "
                             "the job's first execution; first divergences %s; most common: %s; %s"
                             % (a["ws_mis"], a["execs"], a["x_mis"], parts, top, note))
    nl = arms.get("nolapack") or {}
    nl_have = bool(nl.get("jobs")) and bool(nl.get("execs") or nl.get("suite_runs")
                                            or nl.get("tsuite_runs"))
    nl_mis = (nl["ws_mis"] + nl["x_mis"]) if nl_have else 0
    nl_suite = suite_fails(nl) if nl_have else 0
    accel_i = sum(arms[a]["cls"].get("i", 0) for a in arms if a in ACCEL_ARMS)
    ob_i = arms["openblas"]["cls"].get("i", 0) if "openblas" in arms else 0
    n_ii = cls.get("ii", 0)
    n_iii = cls.get("iii", 0)
    suite_fail = sum(suite_fails(a) for a in arms.values())
    runs = (sum(a["suite_runs"] for a in arms.values()),
            sum(a["tsuite_runs"] for a in arms.values()))
    fail_arms = [(name, a) for name, a in arms.items() if suite_fails(a)]
    if fail_arms:
        suites = ("In the full-suite loops test_csv_log failed in %s."
                  % "; ".join("%s: %d of %d stock and %d of %d traced runs"
                              % (name, a["suite_csv_fail"], a["suite_runs"],
                                 a["tsuite_csv_fail"], a["tsuite_runs"])
                              for name, a in fail_arms))
    elif sum(runs):
        suites = ("test_csv_log did not fail in any of the %d stock and %d traced full-suite "
                  "runs." % runs)
    else:
        suites = "No full-suite runs were recorded."
    traced = ("none of the %d traced executions differed" % tot["execs"] if tot["execs"]
              else "no traced executions were recorded")
    # the control, as the H1 and suite-only verdicts use it (there nl_mis and
    # nl_suite are 0)
    if not nl_have:
        control = "the no-LAPACK arm has no results"
    else:
        control = ("the no-LAPACK arm had %s and no test_csv_log failure in %d stock and "
                   "%d traced full-suite runs"
                   % ("no mismatch in %d traced executions" % nl["execs"] if nl["execs"]
                      else "no traced executions", nl["suite_runs"], nl["tsuite_runs"]))
    if tot["execs"] == 0 and not suite_fail:
        overall = ("No traced executions and no full-suite failures were found: nothing to "
                   "conclude. %s" % suites)
    elif n_ii or nl_mis or nl_suite:
        if nl_have:
            nl_part = ("in the no-LAPACK arm, which makes no BLAS/LAPACK call, %d traced "
                       "executions differed and test_csv_log failed in %s of the full suites"
                       % (nl_mis, runs_word(nl_suite)))
        else:
            nl_part = "the no-LAPACK arm has no results"
        overall = ("H2 is supported: SCS's own code gave different bits. %d first divergences "
                   "are of class ii (equal inputs, other result in SCS's code); %s. Skipping "
                   "the comparison under USE_LAPACK is then NOT sufficient: look at the class "
                   "ii steps and the no-LAPACK arm above. %s" % (n_ii, nl_part, suites))
    elif accel_i or ob_i:
        overall = ("H1 is supported: every first divergence is a library call with equal "
                   "inputs and other outputs (class i: %d in the Accelerate arms, %d in the "
                   "OpenBLAS arm), none is SCS's own code (class ii: 0), and %s. The "
                   "routines are listed per arm above; whether the addresses differed tells "
                   "address-dependent rounding from call-to-call variation, which this data "
                   "cannot split further into the library (H1) or the machine below it (H3). "
                   "The fix that compares bit for bit only without USE_LAPACK covers this. %s"
                   % (accel_i, ob_i, control, suites))
    elif n_iii:
        overall = ("Only class iii divergences (%d): the call sequences part without an "
                   "earlier value difference, or the test failed with identical traces. Read "
                   "the examples; neither H1 nor H2 is shown. %s" % (n_iii, suites))
    elif suite_fail:
        overall = ("REPRODUCED IN THE FULL SUITES, NOT TRACED. %s But %s, so the trace cannot "
                   "say whether the library or SCS's own code caused these failures. All of "
                   "them are in arms built with USE_LAPACK (%s), which the fix PR covers, and "
                   "%s: that is consistent with H1 but does not show it. Re-run the workflow "
                   "(gh run rerun) to try to catch one in the trace; the output of each failed "
                   "run is in suite/ or tsuite/run_*_full.log."
                   % (suites, traced, ", ".join(name for name, _a in fail_arms), control))
    else:
        overall = ("Not reproduced: no difference in %d traced executions over all arms. %s "
                   "The data neither support nor rule out H1 or H2 on their own; see the probe "
                   "for the library on these runners." % (tot["execs"], suites))
    pr = rep["probe_cross"]
    probe_note = ""
    probe_diffs = sum(len(a["probe_diffs"]) for a in arms.values())
    if probe_diffs:
        probe_note = ("The BLAS probe found %d shape/library/thread combinations that give other "
                      "bits at another address or on a repeat (listed above)." % probe_diffs)
    elif not any(a["probe"] or a["probe_control"] for a in arms.values()):
        probe_note = "No BLAS probe results were found."
    else:
        probe_note = "The BLAS probe found no shape that gives other bits at another address or on a repeat."
    if pr["differ"]:
        probe_note += (" %d shape/library/thread combinations gave other bits on different "
                       "runners." % len(pr["differ"]))
    if pr["threads"]:
        probe_note += (" %d shapes gave other bits with one thread than with the default."
                       % len(pr["threads"]))
    lines.append(overall)
    abn = [(name, a["suite_abnormal"] + a["tsuite_abnormal"]) for name, a in arms.items()
           if a["suite_abnormal"] + a["tsuite_abnormal"]]
    if abn:
        lines.append("Full-suite runs that exited non-zero without naming a failed test (a "
                     "crash or the watchdog; not counted above, read suite/ and "
                     "tsuite/run_*_full.log): %s."
                     % "; ".join("%s %s" % (name, runs_word(n)) for name, n in abn))
    lines.append(probe_note)
    missing = [name for name, a in arms.items() if a["jobs"] == 0]
    if len(rep["jobs"]) == 1:
        lines.append("This covers one job only (the job summary); run analyze.py on all of the "
                     "run's artifacts for the verdict over every arm.")
    elif missing:
        lines.append("No results for: %s." % ", ".join(missing))
    return {"per_arm": per_arm, "overall": lines}


def print_report(rep, md):
    out = []
    P = out.append
    arms = rep["arms"]
    if md:
        P("## test_csv_log flake experiment\n")
        P("| arm | jobs | executions (driver + traced suites) | workspace mismatches | "
          "mismatches vs first execution | first divergences by class | first divergences by "
          "routine or step | test failures (traced) | "
          "stock full suites: runs / test_csv_log failures | traced suites: runs / failures | CPU | OS |")
        P("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for name, a in arms.items():
            if a["jobs"] == 0:
                continue
            cls = ", ".join("%s %d" % (k, v) for k, v in sorted(a["cls"].items())) or "none"
            where = "; ".join("%s %s: %d" % (k[0], k[1], v)
                              for k, v in a["first"].most_common(4)) or "none"
            P("| %s | %d%s | %d (%d + %d) | %d | %d | %s | %s | %d | %d / %d | %d / %d | %s | %s |" % (
                name, a["jobs"], " (%d skipped)" % a["skipped_jobs"] if a["skipped_jobs"] else "",
                a["execs"], a["drv"], a["suite_execs"], a["ws_mis"], a["x_mis"], cls,
                where.replace("|", "/"), a["fail"],
                a["suite_runs"], a["suite_csv_fail"], a["tsuite_runs"], a["tsuite_csv_fail"],
                "; ".join(a["cpus"]) or "-", "; ".join(a["os"]) or "-"))
        P("")
    for name, a in arms.items():
        if a["jobs"] == 0:
            continue
        P(("### %s\n" if md else "== %s") % name)
        P("- jobs: %d; images: %s" % (a["jobs"], "; ".join(a["images"])))
        P("- executions: %d (driver %d, traced full suites %d); test failed in %d"
          % (a["execs"], a["drv"], a["suite_execs"], a["fail"]))
        P("- workspace 0 vs 1 mismatches: %d; mismatches vs the job's first execution: %d"
          % (a["ws_mis"], a["x_mis"]))
        P("- executions in which a call that test_csv_log's own placement probe does not "
          "cover (any routine but ddot, dnrm2, daxpy and dscal) had an array at another "
          "address mod 64 in the two workspaces: %d; against the job's first execution: %d"
          % (a["place_ws_unprobed64"], a["place_x_unprobed64"]))
        if a["first"]:
            P("- first divergences (workspaces and cross-execution together):")
            for k, v in a["first"].most_common():
                P("  - class %s, %s: %d" % (k[0], k[1], v))
        P("- stock full suites: %d runs, test_csv_log failed in %d, other tests failed in %d, "
          "non-zero exit without a failed test in %d"
          % (a["suite_runs"], a["suite_csv_fail"], a["suite_other_fail"], a["suite_abnormal"]))
        P("- traced full suites: %d runs, test_csv_log failed in %d, non-zero exit without a "
          "failed test in %d" % (a["tsuite_runs"], a["tsuite_csv_fail"], a["tsuite_abnormal"]))
        if a["probe"]:
            P("- probe: " + ", ".join("%s %d" % kv for kv in sorted(a["probe"].items())))
            for d in a["probe_diffs"][:20]:
                P("  - %s %s: address differs %d/%d, repeat differs %d/%d" % d)
        for d in a["probe_control"][:4]:
            P("- probe control (not a call of the test) %s %s: address differs %d/%d, "
              "repeat differs %d/%d" % d)
        if a["dropped"] or a["flipped"] or a["bad_lines"] or a["errors"]:
            P("- WARNING: dropped records %d, flips %d (test switches must be 0 in CI), "
              "unreadable lines %d, process errors %d"
              % (a["dropped"], a["flipped"], a["bad_lines"], a["errors"]))
        for tag, T in a["per_tag"].items():
            ms = sorted(T["ms"])
            med = ms[len(ms) // 2] if ms else 0
            P("  - %s: %d executions, %d workspace / %d cross mismatches, %d failed, %d distinct "
              "digests, iterations %s, median %.0f ms per execution"
              % (tag, T["execs"], T["ws_mis"], T["x_mis"], T["fail"], len(T["digests"]),
                 dict((str(k), v) for k, v in T["iters"].most_common(3)), med))
            modal = set(d for _job, d in T["jobs_digest"])
            if len(modal) > 1:
                P("    - the jobs' most common digests differ between runners: %d distinct" % len(modal))
        for ex in a["examples"]:
            P("  - example: %s pid %s exec %s %s %s" % (ex["tag"], ex["pid"], ex["exec"], ex["kind"], ex["verdict"]))
            for k in ("ws", "x0", "x1"):
                if ex.get(k):
                    P("    - %s: %s" % (k, fmt_div(ex[k])))
        P("")
    pr = rep["probe_cross"]
    if pr["differ"]:
        P("Probe shapes whose output differs between runners: %d" % len(pr["differ"]))
        for d in pr["differ"][:20]:
            P("  - %s %s: %d distinct outputs over %d jobs" % d)
    if pr["threads"]:
        P("Probe shapes whose output differs between the default and one thread: %d" % len(pr["threads"]))
        for d in pr["threads"][:20]:
            P("  - %s %s in %s" % d)
    P(("### Verdict\n" if md else "== Verdict"))
    for name, v in rep["verdict"]["per_arm"].items():
        P("- %s: %s" % (name, v))
    for l in rep["verdict"]["overall"]:
        P("")
        P(l)
    print("\n".join(out))


REC = struct.Struct("<5Q4Qi4i6H8B4s4x")
FNAMES = ["?", "ddot", "dnrm2", "daxpy", "dscal", "dgemv", "dgemm", "dsyev", "dsyevd", "dsyrk",
          "dgeqp3", "dormqr", "dgesv", "dgetrs", "dtrsv", "dtrmv", "dlange", "dpotrf", "dpotrs"]
PNAMES = ["none", "init", "update", "setup", "loop", "aa", "normalize", "linsys", "cones", "rsk",
          "dual", "safeguard", "resid", "check", "log", "final"]


def read_recs(path):
    with open(path, "rb") as f:
        data = f.read()
    magic, recsize, n0, n1 = struct.unpack_from("<8sqqq", data, 0)
    assert magic == b"CSVXREC1" and recsize == REC.size, (magic, recsize)
    off = 32
    recs = [[], []]
    for w, n in ((0, n0), (1, n1)):
        for i in range(n):
            recs[w].append(REC.unpack_from(data, off))
            off += REC.size
    return recs


def rec_str(r):
    hin, hout = r[0:5], r[5:9]
    it, dims, addr = r[9], r[10:14], r[14:20]
    func, solve, phase = r[20], r[21], r[22]
    what = "mark:" + PNAMES[func - 64] if func >= 64 else FNAMES[func]
    return "%-14s solve %d iter %4d %-9s dims %s addr %s in %s out %s" % (
        what, solve, it, PNAMES[phase], list(dims), [a for a in addr],
        " ".join("%04x" % (h & 0xffff) for h in hin), " ".join("%04x" % (h & 0xffff) for h in hout))


def dump_diff(dump, ref, around=6):
    a, b = read_recs(dump), read_recs(ref)
    for w in (0, 1):
        n = min(len(a[w]), len(b[w]))
        i = next((i for i in range(n) if a[w][i][:14] != b[w][i][:14] or a[w][i][20:23] != b[w][i][20:23]), None)
        print("workspace %d: %d vs %d records, first difference at %s" % (w, len(a[w]), len(b[w]), i))
        if i is None:
            continue
        for k in range(max(0, i - around), min(n, i + 2)):
            print("  dump %6d %s" % (k, rec_str(a[w][k])))
            print("  ref  %6d %s" % (k, rec_str(b[w][k])))


def main(argv):
    if len(argv) >= 2 and argv[1] == "--dump":
        dump_diff(argv[2], argv[3])
        return 0
    md = "--markdown" in argv
    args = [a for a in argv[1:] if not a.startswith("--")]
    if not args:
        print(__doc__)
        return 2
    rep = analyze(args[0])
    if not rep["jobs"]:
        print("no job results (env.txt) found under %s" % args[0])
        return 0
    print_report(rep, md)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
