.. _benchmarks:

Benchmarks
==========

SCS 3.4 is fast on large problems and reliable across problem classes, and a
single solver covers linear, quadratic, second-order cone, semidefinite,
exponential cone and power cone programs. This page compares SCS 3.4.0 with
the leading open-source solvers on standard quadratic program (QP), linear
program (LP) and semidefinite program (SDP) test sets, using the open
`solver_benchmarks <https://github.com/bodono/solver_benchmarks>`_ harness:
every solver gets the same problem in its native form and the same time limit,
and every solver, SCS included, has each returned solution checked
independently against the problem data. The raw results, the campaign
configuration and the scripts that make the figures and tables are in
`bodono/solver_benchmarks_results
<https://github.com/bodono/solver_benchmarks_results>`_ (campaign
``scs340_2026-12``), so every number here can be regenerated.

The highlights, at a target accuracy of :math:`10^{-4}` (SCS's default
tolerance):

* **Most verified solves on the largest problems.** With the cuDSS GPU
  backend, SCS verifies 39 of the 40 largest QPs and 85 of the 89 largest LPs,
  more than any other solver tested, and it has the lowest geometric mean
  solve time on the largest LPs. NVIDIA cuOpt verifies 38 of the largest QPs,
  in less time, and is first on them at the tighter :math:`10^{-5}` and
  :math:`10^{-6}` targets.
* **Large LPs.** On Hans Mittelmann's set of large LPs, SCS verifies 27 of the
  37 instances on both backends, more than any other solver; cuOpt verifies
  25, in less time.
* **Ahead of the other first-order solvers.** On every QP and LP set each of
  them ran, both SCS backends verify more problems than OSQP, ProxQP and
  OR-Tools PDLP, in less time. On the LP sets SCS also verifies more problems
  than cuOpt, and in less time except on the Mittelmann set.
* **Competitive with interior-point and simplex solvers.** On the CPU, SCS
  verifies more of the largest LPs and of the Mittelmann LPs than Clarabel,
  PIQP or HiGHS, in less time, and over all 354 LPs SCS with cuDSS verifies
  the most problems of any solver (344).
* **Semidefinite programs.** SCS verifies more of the 94 SDPs than any other
  solver shown: 87 on the CPU and 83 with cuDSS, against 75 for SDPA. On the
  31 large sparse relaxations, SDPA verifies 30 and SCS 29 on both backends,
  while Clarabel and CVXOPT, which hit memory, array-size or time limits on
  many of them, verify 19 each.
* **Infeasibility.** SCS returns certificates of infeasibility or
  unboundedness that can be checked against the problem data. At a target of
  :math:`10^{-8}` it certifies 27 of the 29 infeasible Netlib LPs with cuDSS
  and 26 on the CPU, more than any other solver at that tolerance (HiGHS and
  OR-Tools PDLP 24, Clarabel 23), and 26 or more at every target from
  :math:`10^{-4}` to :math:`10^{-8}`.

Over all 157 QPs, most of them small, the interior-point solvers, cuOpt's GPU
barrier among them, verify as many problems as SCS or a few more, in less
time: cuOpt 154, PIQP 153 and Clarabel 152, against 152 for SCS on both
backends.
Interior-point solvers are also usually faster on small problems and on the
SDPs they can solve, and they pull further ahead at tighter accuracy; the
sections below show where.

.. _bench_headline:

Headline results
----------------

The three rows a user of a large-scale solver is most likely to care about,
at a target accuracy of :math:`10^{-4}`: the largest quarter of the QP test
sets, the largest quarter of the LP test sets, and the Mittelmann large-LP
set. Left, the fraction of problems solved within a factor :math:`\tau` of the
fastest solver on each problem; right, the shifted geometric mean solve time
with the number of verified solves. In this and every other bar chart on the
page the solvers are ordered by verified solves, then by geometric mean time,
so a bar can be shorter than the one above it. SCS with cuDSS verifies the
most problems in all three rows (level with SCS on the CPU on the largest QPs
and on the Mittelmann set) and has the lowest geometric mean time on the
largest LPs; NVIDIA cuOpt has the lowest time on the largest QPs and on the
Mittelmann set, with one and two fewer verified solves. The same figure is on
the front page; the sections below give the full test sets, the
tighter-tolerance results and the methodology.

.. figure:: ../files/bench/landing_grid.png
   :width: 100 %
   :align: center

.. _bench_method:

Methodology
-----------

**Verification.** No solver's "optimal" status is taken at face value. The
harness recomputes the relative primal residual, dual residual and duality gap
of every returned solution from the problem data, and a solve counts only when
all three are below ten times the target accuracy of the plot or table
(:math:`10^{-3}` for the :math:`10^{-4}` target), whatever tolerance the run
requested: a reported optimum that fails counts as a failure, and a return
reported inaccurate or timed out that passes counts as a success. Solvers
define "tolerance" differently, and first-order methods, SCS included,
occasionally stop on badly scaled problems where the unscaled residuals are
large, so the same independent check for every solver keeps the comparison
fair.

**Tolerances and the runs shown.** Each solver was run at two or three
requested tolerances, listed in the table below. SCS used its default settings
apart from ``eps_abs = eps_rel = tol``, the time limit and an iteration limit
raised to :math:`10^{6}`; its default tolerance, :math:`10^{-4}`, is the
headline target. A requested tolerance means different things to different
solvers, so at each target SCS, OSQP and cuOpt are shown from the run
requested at the target, and PDLP and ProxQP from their next tighter run where
there is one, which comes closer to the target in achieved accuracy. The
interior-point and simplex solvers are not loosened to the target: each is
shown from its tightest run, at or near its default accuracy (HiGHS at its
default :math:`10^{-7}`, Clarabel and PIQP from their :math:`10^{-6}` runs,
and on the SDPs Clarabel at its default :math:`10^{-8}` and SDPA and CVXOPT
from their :math:`10^{-6}` runs, CVXOPT with its feasibility tolerance at its
default :math:`10^{-7}`), so their verified solutions are usually far more
accurate than the target (second table below). Their own defaults lie between
:math:`10^{-6}` and :math:`10^{-9}`, each in its own measure of the residual.

.. list-table:: Runs made (requested tolerance) and the run shown at each target accuracy; the 1e-4 target is used on every set, 1e-5 on the QP, LP and Mittelmann sets, and 1e-6 on the QP, LP and SDP sets (the infeasibility runs are described under Infeasible and unbounded problems)
   :header-rows: 1
   :widths: 26 34 16 12 12

   * - Solver
     - runs
     - shown at 1e-4
     - at 1e-5
     - at 1e-6
   * - SCS (CPU and GPU)
     - 1e-4, 1e-5, 1e-6 (Mittelmann: 1e-4, 1e-5; SDP: 1e-4, 1e-6)
     - 1e-4
     - 1e-5
     - 1e-6
   * - OSQP (QP, LP)
     - 1e-4, 1e-5, 1e-6
     - 1e-4
     - 1e-5
     - 1e-6
   * - cuOpt (QP, LP, Mittelmann)
     - 1e-4, 1e-5, 1e-6 (Mittelmann: 1e-4, 1e-5)
     - 1e-4
     - 1e-5
     - 1e-6
   * - ProxQP (QP)
     - 1e-4, 1e-5, 1e-6
     - 1e-5
     - 1e-6
     - 1e-6
   * - PDLP (LP, Mittelmann)
     - 1e-4, 1e-5, 1e-6 (Mittelmann: 1e-4, 1e-5)
     - 1e-5
     - 1e-6 (Mittelmann: 1e-5)
     - 1e-6
   * - Clarabel
     - 1e-4, 1e-6 (SDP: also 1e-8)
     - 1e-6 (SDP: 1e-8)
     - 1e-6
     - 1e-6 (SDP: 1e-8)
   * - PIQP (QP, LP, Mittelmann)
     - 1e-4, 1e-6
     - 1e-6
     - 1e-6
     - 1e-6
   * - HiGHS (QP, LP, Mittelmann)
     - 1e-4, 1e-6, 1e-7 (its default)
     - 1e-7
     - 1e-7
     - 1e-7
   * - SDPA, CVXOPT (SDP)
     - 1e-4, 1e-6
     - 1e-6
     - --
     - 1e-6

The table below gives the accuracy that the runs shown at the
:math:`10^{-4}` target actually achieved, measured the same way for everyone:
the largest of the three relative residuals over each solver's verified
solves.

.. list-table:: Achieved accuracy of the runs shown at the 1e-4 target: median and 90th percentile of the largest relative KKT residual over each solver's verified solves (returns that fail the check are excluded for every solver)
   :header-rows: 2
   :widths: 20 10 11 11 11 11 11 11 11 11

   * - Solver
     - run
     - QP
     -
     - LP
     -
     - Mittelmann
     -
     - SDP
     -
   * -
     -
     - median
     - 90th
     - median
     - 90th
     - median
     - 90th
     - median
     - 90th
   * - SCS (CPU)
     - 1e-4
     - 1e-5
     - 9e-5
     - 2e-5
     - 8e-5
     - 4e-5
     - 9e-5
     - 9e-5
     - 1e-4
   * - SCS (GPU, cuDSS)
     - 1e-4
     - 1e-5
     - 8e-5
     - 2e-5
     - 8e-5
     - 3e-5
     - 9e-5
     - 9e-5
     - 1e-4
   * - OSQP
     - 1e-4
     - 5e-5
     - 1e-4
     - 6e-5
     - 1e-4
     - --
     - --
     - --
     - --
   * - PDLP (OR-Tools)
     - 1e-5
     - --
     - --
     - 1e-5
     - 1e-4
     - 2e-5
     - 2e-4
     - --
     - --
   * - cuOpt (GPU)
     - 1e-4
     - 3e-8
     - 3e-7
     - 2e-13
     - 1e-4
     - 1e-4
     - 7e-4
     - --
     - --
   * - ProxQP
     - 1e-5
     - 2e-6
     - 8e-6
     - --
     - --
     - --
     - --
     - --
     - --
   * - Clarabel
     - 1e-6 (1e-8 SDP)
     - 2e-7
     - 1e-6
     - 1e-7
     - 2e-6
     - 3e-7
     - 2e-6
     - 8e-8
     - 2e-6
   * - PIQP
     - 1e-6
     - 2e-7
     - 8e-7
     - 1e-7
     - 4e-6
     - 9e-8
     - 8e-5
     - --
     - --
   * - HiGHS
     - 1e-7
     - 5e-8
     - 4e-5
     - 7e-16
     - 1e-12
     - 2e-14
     - 5e-11
     - --
     - --
   * - SDPA
     - 1e-6
     - --
     - --
     - --
     - --
     - --
     - --
     - 2e-7
     - 5e-6
   * - CVXOPT
     - 1e-6
     - --
     - --
     - --
     - --
     - --
     - --
     - 1e-8
     - 3e-7

**Timing.** The reported time is wall-clock time for the solver call,
including any presolve, factorization and GPU transfer, but not reading the
problem from disk or the worker's warm-up (under Hardware). The time limits
are 300 s for QPs and LPs, 900 s for SDPs and 1800 s for the Mittelmann LPs,
passed to each solver's own time-limit setting where it has one (PIQP, ProxQP,
SDPA and CVXOPT have none, and the harness stops them); a solve counts only if
its time is at most 1.01 times the limit (3 s over at 300 s, 9 s at 900 s, 18 s
at 1800 s), whatever status it reported (``LATE_GRACE`` in the harness's
``tools/make_figures.py``). A solver that stops itself at its limit reports a
time-limit status and fails anyway; the 1% admits a solve that converges on
the iteration that crosses the limit (solvers check the clock only between
iterations), or a stop at the limit whose point passes the independent check.
A solver that ignores its limit gets the same 1%, which is kept that small so
it cannot buy much. A performance profile shows the fraction of the problems
each solver solves within a factor :math:`\tau` of the fastest solver on each
problem, so the height of a curve at the right edge is the solver's success
rate. The shifted geometric mean uses a shift of 10 s and charges each failure
three times the time limit, more than any successful solve costs. Times below
10 ms are floored at 10 ms before computing ratios.

**Hardware.** Every solve ran on Modal, on one CPU type for the CPU solvers
and one GPU type for the GPU solvers, so that no solver's times depend on
which machine a job happened to land on (a container that started on any
other hardware handed its job back). The CPU solvers ran in 4-core Linux
x86-64 containers on AMD EPYC Zen 3 ("Milan") hosts, with every threading
library limited to 4 threads; SCS used MKL Pardiso, the linear system solver
the ``scs`` wheel selects by default on Linux, in a multithreaded build of the
3.4.0 sources (a static MKL on its OpenMP threading layer, SCS's own OpenMP and
the parallel PSD projection, on the 4 threads; the ``scs`` wheel on PyPI uses a
sequential MKL and no OpenMP). The two GPU solvers, SCS with cuDSS and NVIDIA
cuOpt, ran on an NVIDIA A100-SXM4-80GB with 8 cores of an AMD EPYC Zen 3 host;
their times include host-device transfer and cuDSS analysis. Each worker was
warmed up before its first timed solve (the solver imported and a tiny problem
of the same kind solved, which on the GPU also loads the CUDA libraries and
creates the GPU context, about half a second for SCS with cuDSS), so a
program's first GPU solve takes longer than the times here show. On the 20
smallest QPs SCS with cuDSS takes a median 0.02 s per solve, against 0.002 s
on the CPU.

**Solvers.** SCS 3.4.0 (CPU with MKL Pardiso, and GPU with cuDSS 1.0.0),
Clarabel 0.11.1, PIQP 0.8.1, OSQP 1.1.3, ProxQP 0.8.4 (proxsuite), HiGHS
1.16.1, PDLP from OR-Tools 9.15, NVIDIA cuOpt 26.10.1, CVXOPT 1.3.3 and SDPA via
sdpa-python 0.2.3. Apart from SCS, each was the latest release on PyPI when
these runs began; every solver was run for this page in December 2026, on the
hardware above. On the GPU, SCS ran cuDSS without pivoting, matching or
iterative refinement, so that, like the CPU direct solver, it computes a plain
LDL\ :sup:`T` factorization of the quasi-definite KKT matrix; this is the
change in `cvxgrp/scs#525 <https://github.com/cvxgrp/scs/pull/525>`_ (see
:ref:`cudss_solver`). Commercial solvers were not included.

**Problem sets.** QP: Maros-Meszaros (138) and the QPLIB continuous convex
subset (19), each QPLIB instance posed as qplib.zib.de poses it. LP: Netlib
(feasible, 93), Kennington (16) and the root LP relaxations of the 245
instances on either published list (v1 or v2) of the MIPLIB 2017 benchmark
set; the Mittelmann LP set is its own section. SDP: the 88 feasible SDPLIB
instances and the 6 Mittelmann SDPs. The 29 infeasible Netlib LPs and SDPLIB's
four infeasible instances are used only in :ref:`bench_infeasible`. "Largest
quartile" means the quarter of each family with the most nonzeros in the
constraint matrix (plus the Hessian for QPs).

**Exclusions.** Every failure counts against the solver, whatever its cause.
Clarabel exceeded the 64 GB memory limit on ``equalG11``, ``equalG51``,
``maxG55`` and ``G40mc`` in the September campaign, so with the same version
and memory it was not run on them again; its worker aborted on ``maxG60``.
cuOpt's QP path stopped with a numerical error on the QPLIB instance ``9002``
in every run, and PIQP's worker crashed on the QPLIB instance ``9008``. All of
these count as failures.

.. _bench_qp:

Quadratic programs
------------------

157 problems: Maros-Meszaros (138) and the convex continuous QPLIB instances
(19). On the largest quarter (the top row of the headline figure), SCS
verifies 39 of the 40 on both backends at :math:`10^{-4}`, more than any other
solver; cuOpt verifies 38, with the lowest geometric mean time (3.6 s,
against 7.4 s for SCS with cuDSS and 8.3 s on the CPU), and Clarabel and PIQP
verify 37 each, in more time than SCS. Over all 157 problems, most of them
small, the interior-point solvers, cuOpt's GPU barrier among them, verify as
many as SCS or a few more, in less time: cuOpt 154 (1.3 s), PIQP 153 (2.5 s)
and Clarabel 152 (2.8 s), against 152 for SCS on both backends (3.5 s on the
CPU, 3.6 s with cuDSS). On the smallest problems SCS with cuDSS takes about
0.02 s per solve, against 0.002 s on the CPU. Both SCS backends verify more
QPs than the first-order solvers OSQP (140) and ProxQP (113), in less time,
over all problems and on the largest quarter.

.. figure:: ../files/bench/qp_1e-4_pair.png
   :width: 100 %
   :align: center

At the tighter :math:`10^{-6}` target the interior-point solvers pull ahead on
the largest QPs, as expected against a first-order method: cuOpt and PIQP
verify 37 of the 40. SCS verifies 35 on both backends, as many as Clarabel,
and stays well ahead of the other first-order solvers (OSQP 31, ProxQP 15).
Over all 157 problems PIQP verifies 153, cuOpt 152, Clarabel 149 and SCS 148
on both backends.

.. figure:: ../files/bench/qp_1e-6_pair_largest.png
   :width: 100 %
   :align: center

.. list-table:: QP: verified solves and shifted geometric mean time (s); all 157 problems / largest quartile (40)
   :header-rows: 1
   :widths: 26 12 12 12 12 12 12 12 12

   * - Solver
     - solved 1e-4
     - gm 1e-4
     - solved 1e-4 (largest)
     - gm 1e-4 (largest)
     - solved 1e-6
     - gm 1e-6
     - solved 1e-6 (largest)
     - gm 1e-6 (largest)
   * - cuOpt (GPU)
     - 154
     - 1.3
     - 38
     - 3.6
     - 152
     - 1.9
     - 37
     - 5.1
   * - PIQP
     - 153
     - 2.5
     - 37
     - 11.6
     - 153
     - 2.5
     - 37
     - 11.6
   * - Clarabel
     - 152
     - 2.8
     - 37
     - 10.9
     - 149
     - 3.8
     - 35
     - 14.4
   * - SCS (CPU, MKL Pardiso)
     - 152
     - 3.5
     - 39
     - 8.3
     - 148
     - 6.1
     - 35
     - 16.4
   * - SCS (GPU, cuDSS)
     - 152
     - 3.6
     - 39
     - 7.4
     - 148
     - 6.1
     - 35
     - 14.2
   * - OSQP
     - 140
     - 9.7
     - 31
     - 31.9
     - 126
     - 23.8
     - 31
     - 41.9
   * - ProxQP
     - 113
     - 33.7
     - 17
     - 185.1
     - 113
     - 33.1
     - 15
     - 224.1
   * - HiGHS
     - 105
     - 50.6
     - 12
     - 363.4
     - 87
     - 79.0
     - 8
     - 459.3

.. _bench_lp:

Linear programs
---------------

354 problems: Netlib (93), Kennington (16) and the root LP relaxations of the
245 MIPLIB 2017 benchmark instances on either published list (v1 or v2). On
the largest quarter (89), SCS with cuDSS verifies the most problems of any
solver (85) and has the lowest geometric mean time, and SCS on the CPU is
second in both (82), ahead of HiGHS (76) and of the interior-point solvers
Clarabel (74) and PIQP (62). Over all 354 LPs, SCS with cuDSS again verifies
the most (344), SCS on the CPU verifies as many as HiGHS (341), and HiGHS has
the lowest geometric mean time, 5.28 s against 5.33 s for SCS with cuDSS.
OR-Tools PDLP (305) and cuOpt (298) trail SCS by a wide margin under
independent verification (see the notes below). At :math:`10^{-6}`, SCS with
cuDSS still verifies the most of the largest LPs (77), with HiGHS (76) the
fastest. The first figure is the full 354-problem set at :math:`10^{-4}`; the
second is the largest quarter at :math:`10^{-6}`.

.. figure:: ../files/bench/lp_1e-4_pair.png
   :width: 100 %
   :align: center

.. figure:: ../files/bench/lp_1e-6_pair_largest.png
   :width: 100 %
   :align: center

.. list-table:: LP: verified solves and shifted geometric mean time (s); all 354 problems / largest quartile (89)
   :header-rows: 1
   :widths: 26 12 12 12 12 12 12 12 12

   * - Solver
     - solved 1e-4
     - gm 1e-4
     - solved 1e-4 (largest)
     - gm 1e-4 (largest)
     - solved 1e-6
     - gm 1e-6
     - solved 1e-6 (largest)
     - gm 1e-6 (largest)
   * - SCS (GPU, cuDSS)
     - 344
     - 5.3
     - 85
     - 18.5
     - 333
     - 9.8
     - 77
     - 36.8
   * - HiGHS
     - 341
     - 5.3
     - 76
     - 32.4
     - 341
     - 5.3
     - 76
     - 32.4
   * - SCS (CPU, MKL Pardiso)
     - 341
     - 6.3
     - 82
     - 26.3
     - 331
     - 10.8
     - 75
     - 46.8
   * - Clarabel
     - 334
     - 9.0
     - 74
     - 60.6
     - 320
     - 12.1
     - 68
     - 75.7
   * - PIQP
     - 317
     - 9.6
     - 62
     - 55.0
     - 292
     - 16.0
     - 53
     - 85.1
   * - PDLP (OR-Tools)
     - 305
     - 23.9
     - 55
     - 133.7
     - 266
     - 38.8
     - 40
     - 224.5
   * - cuOpt (GPU)
     - 298
     - 11.5
     - 52
     - 63.8
     - 282
     - 16.1
     - 42
     - 107.6
   * - OSQP
     - 263
     - 41.9
     - 44
     - 223.5
     - 178
     - 128.8
     - 20
     - 469.9

.. _bench_lpbig:

Large linear programs: the Mittelmann set
-----------------------------------------

The LP test sets above are dominated by small and medium instances, so we also
ran the 37 problems of `Hans Mittelmann's LP benchmark set
<https://plato.asu.edu/ftp/lptestset/>`_, the standard collection of large,
hard LPs: between 100,000 and 126 million nonzeros, with several instances of
10 to 40 million variables. Every solver ran with an 1800 s limit in 64 GB
containers (4 cores, or an A100 80GB for the two GPU solvers) and is shown at
the target of :math:`10^{-4}` from the run chosen as described under
Methodology: Clarabel and PIQP from their :math:`10^{-6}` runs, HiGHS from its
:math:`10^{-7}` run, PDLP from its :math:`10^{-5}` run, and SCS and cuOpt from
their :math:`10^{-4}` runs. OSQP was not run on this set. Mittelmann's own
runs allow several hours per instance and use faster machines, so the simplex
and interior-point codes time out here far more often than they do in his
tables; the point of this set for us is the size of the problems, not a
re-run of his benchmark.

SCS verifies 27 of the 37 on both backends, more than any other solver. With
cuDSS its geometric mean time is 178 s, against 228 s on the CPU and about a
quarter of that of the best of the interior-point solvers, Clarabel (21
verified, 672 s). NVIDIA cuOpt verifies 25, with the lowest geometric mean
time, 110 s; it reports all 37 instances optimal, and 12 of those returns fail
the check (see the notes below). OR-Tools PDLP, the other first-order solver
run on this set, verifies 21.

.. figure:: ../files/bench/lpbig_1e-4_pair.png
   :width: 100 %
   :align: center

At the tighter :math:`10^{-5}` target, at which SCS, PDLP and cuOpt were also
run on this set, SCS still verifies the most, 25 on both backends, and SCS
with cuDSS now also has the lowest geometric mean time; Clarabel verifies 21
(from the same run), cuOpt 16 and PDLP 14:

.. figure:: ../files/bench/lpbig_1e-5_pair.png
   :width: 100 %
   :align: center

.. list-table:: Mittelmann LP set: verified solves out of 37 and shifted geometric mean time (s), tolerance 1e-4, 1800 s limit
   :header-rows: 1
   :widths: 40 20 20

   * - Solver
     - verified solves
     - geometric mean (s)
   * - SCS (GPU, cuDSS)
     - 27
     - 178
   * - SCS (CPU, MKL Pardiso)
     - 27
     - 228
   * - cuOpt (GPU)
     - 25
     - 110
   * - Clarabel
     - 21
     - 672
   * - PDLP (OR-Tools)
     - 21
     - 676
   * - HiGHS
     - 15
     - 1697
   * - PIQP
     - 11
     - 1684

Failures specific to this set, all counted as failures: Clarabel ran out of
the 64 GB of memory on ``L1_sixm1000obs`` in the run shown; OR-Tools PDLP
cannot load ``Dual2_5000`` and ``dlr2`` because the model exceeds the 2 GB
protobuf limit; SCS with cuDSS stopped with an allocation error while setting
up ``thk_48`` and ``L1_sixm1000obs``; and PIQP's worker crashed on both
``L1_sixm`` problems. On ``Dual2_5000`` and ``dlr2``, the two largest files,
reading and converting the problem (about 5 to 8 and 3 minutes) counted
against the harness's clock, so solvers still running there were stopped
before their 1800 s were up (on
``L2CTA3D`` and ``thk_48`` this can have mattered only by seconds); cuOpt, the
only solver to solve either, finishes ``Dual2_5000`` in about a minute. Four
instances (``bdry2``, ``Linf_520c`` and the two ``L1_sixm`` problems) are
distributed in Netlib's compressed EMPS format and were decoded with ``emps``
before use.

.. _bench_infeasible:

Infeasible and unbounded problems
---------------------------------

A solver should also recognise when a problem has no solution, and SCS says so
with a certificate of infeasibility or unboundedness that anyone can check
against the problem data. We ran every LP solver on the 29 infeasible LPs of
the Netlib collection and every SDP solver on the four infeasible SDPLIB
instances (two primal infeasible, two unbounded). These are small problems, a
median of 460 variables, so this tests detection rather than speed at scale.

Each solver ran with the same general settings as on the other sets,
infeasibility detection included, at targets of :math:`10^{-4}`,
:math:`10^{-6}` and :math:`10^{-8}`. A solve counts only when the solver
returns a certificate (a Farkas ray) that passes the independent check at ten
times the target (:math:`10^{-3}`, :math:`10^{-5}` and :math:`10^{-7}`); a
verified certificate of either kind counts as correct (``cplex1`` and
``mondou2`` are both primal and dual infeasible), and everything else is a
failure, with the same charge as on the other sets. SCS, OSQP and PDLP are
shown from the run at the target; at :math:`10^{-4}` and
:math:`10^{-6}` Clarabel and PIQP are shown from their :math:`10^{-6}` runs
and HiGHS from its :math:`10^{-7}` run, and at :math:`10^{-8}` each from its
own :math:`10^{-8}` run. The figure is at :math:`10^{-8}`; the first table
gives all three targets, with the solvers in the figure's order (verified
certificates at :math:`10^{-8}`, then time).

At :math:`10^{-8}`, SCS certifies 27 of the 29 LPs with cuDSS and 26 on the
CPU, more than any other solver at that tolerance: HiGHS and OR-Tools PDLP
certify 24, Clarabel 23 and PIQP 21. SCS certifies 26 or more at every target.
Clarabel certifies 27 at :math:`10^{-4}` and :math:`10^{-6}` from its
:math:`10^{-6}` run, but four certificates of its :math:`10^{-8}` run miss the
:math:`10^{-7}` check; HiGHS certifies 25 from its :math:`10^{-7}` run, and
its :math:`10^{-8}` run ends in a solver error on ``klein1`` and ``klein3``.
cuOpt returns no certificate, so its infeasibility answers cannot be checked;
it scores 0 and is left off the figure. On the four infeasible SDPs (target
:math:`10^{-4}`, SCS from its :math:`10^{-4}` run and the interior-point
solvers from the runs shown on the SDP set: Clarabel from its
:math:`10^{-8}` run, SDPA and CVXOPT from their :math:`10^{-6}` runs), both
SCS backends, Clarabel, SDPA and CVXOPT certify all four.

.. figure:: ../files/bench/infeas_pair.png
   :width: 100 %
   :align: center

.. list-table:: Infeasibility detection, Netlib infeasible LPs (29 problems): verified certificates of infeasibility or unboundedness at each target, checked at ten times the target, and shifted geometric mean time (s) with failures charged three times the 300 s limit
   :header-rows: 1
   :widths: 28 12 12 12 12 12 12

   * - Solver
     - certified 1e-4
     - gm 1e-4
     - certified 1e-6
     - gm 1e-6
     - certified 1e-8
     - gm 1e-8
   * - SCS (GPU, cuDSS)
     - 27
     - 5.26
     - 26
     - 6.28
     - 27
     - 5.45
   * - SCS (CPU, MKL Pardiso)
     - 26
     - 6.15
     - 26
     - 6.14
     - 26
     - 6.13
   * - HiGHS
     - 25
     - 9.10
     - 25
     - 9.10
     - 24
     - 12.96
   * - PDLP (OR-Tools)
     - 24
     - 30.51
     - 24
     - 30.57
     - 24
     - 30.83
   * - Clarabel
     - 27
     - 3.90
     - 27
     - 3.90
     - 23
     - 15.92
   * - PIQP
     - 24
     - 12.02
     - 23
     - 15.71
     - 21
     - 25.48
   * - OSQP
     - 16
     - 72.06
     - 17
     - 64.88
     - 15
     - 88.81
   * - cuOpt (GPU)
     - 0
     - 900.00
     - 0
     - 900.00
     - 0
     - 900.00

.. list-table:: Infeasibility detection, SDPLIB infeasible SDPs (4 problems): verified certificates at a target of 1e-4 (checked at 1e-3), and shifted geometric mean time (s)
   :header-rows: 1
   :widths: 40 20 20

   * - Solver
     - certified
     - gm time
   * - SCS (CPU, MKL Pardiso)
     - 4
     - 0.01
   * - SDPA
     - 4
     - 0.02
   * - SCS (GPU, cuDSS)
     - 4
     - 0.03
   * - Clarabel
     - 4
     - 0.13
   * - CVXOPT
     - 4
     - 0.17

.. _bench_sdp:

Semidefinite programs
---------------------

94 problems: the 88 feasible SDPLIB instances and the 6 Mittelmann SDPs. SCS
verifies more of them than any other solver shown: 87 on the CPU and 83 with
cuDSS, against 75 for SDPA, 71 for Clarabel and 66 for CVXOPT. On the 31
large sparse combinatorial relaxations (``theta``, ``mcp``, ``maxG``,
``qpG``, ``equalG`` and the Mittelmann ``G40mc``), SDPA verifies 30 and SCS
29 on both backends, while Clarabel and CVXOPT verify 19 each, hitting
CVXOPT's ``INT_MAX`` array-size limit, the memory limit or the time limit on
most of the rest.

Where an interior-point solver does solve an SDP, it is usually faster: the
fastest of them beats SCS on the CPU on 76 of the 86 SDPs that SCS on the CPU
and at least one of them verify. SDPA has the lowest geometric mean time over
all the SDPs, and on the largest quarter SDPA and CVXOPT take 47 s and 118 s
against 319 s for SCS on the CPU. SCS on the CPU fails on seven: the badly
conditioned ``control2`` and ``gpp500-2``, ``biggs``, ``ss30``, the truss
design problem ``trto3``, and the two largest max-cut relaxations, ``maxG55``
and ``maxG60`` (PSD blocks of order 5000 and 7000); SDPA solves ``maxG55``
but not ``maxG60`` within the limit. At the tighter :math:`10^{-6}` target the
interior-point solvers verify more: Clarabel 69, SDPA 68 and CVXOPT 66,
against 65 for SCS with cuDSS and 62 on the CPU. The GPU backend does not help
on SDPs: the time goes into the eigendecompositions of the cone projection,
not the linear system.

.. figure:: ../files/bench/sdp_1e-4_pair.png
   :width: 100 %
   :align: center

.. list-table:: SDP: verified solves and shifted geometric mean time (s); all 94 problems / largest quartile (24)
   :header-rows: 1
   :widths: 26 12 12 12 12

   * - Solver
     - solved 1e-4
     - gm 1e-4
     - solved 1e-4 (largest)
     - gm 1e-4 (largest)
   * - SCS (CPU, MKL Pardiso)
     - 87
     - 52.0
     - 22
     - 318.7
   * - SCS (GPU, cuDSS)
     - 83
     - 55.9
     - 19
     - 332.1
   * - SDPA
     - 75
     - 36.7
     - 20
     - 46.7
   * - Clarabel
     - 71
     - 61.9
     - 12
     - 288.1
   * - CVXOPT
     - 66
     - 104.0
     - 19
     - 118.5

.. _bench_sens:

Sensitivity to the requested tolerance
--------------------------------------

The headline plots target :math:`10^{-4}`. To show what a tighter target
costs, the same three rows are repeated with a target of :math:`10^{-5}`,
every solve verified at :math:`10^{-4}`, and each solver shown from the run
given for that target in the table under :ref:`bench_method`. The
interior-point and simplex solvers are shown from the same runs as at
:math:`10^{-4}`, but the tighter check still costs Clarabel and HiGHS some
solves.

.. figure:: ../files/bench/landing_grid_1e-5.png
   :width: 100 %
   :align: center

SCS with cuDSS keeps the most verified solves and the lowest geometric mean
time on the largest LPs (82 of 89) and on the Mittelmann set (25 of 37, level
with SCS on the CPU). On the largest QPs SCS verifies 38 of the 40 on both
backends, as does cuOpt, which is first there on time (3.7 s against 9.6 s
for SCS with cuDSS); Clarabel and PIQP verify 37. On the Mittelmann set cuOpt
and PDLP lose about a third of their solves (25 to 16 and 21 to 14), against
2 of 27 for SCS, so SCS's margin over them widens there. On the largest LPs
OSQP loses a quarter of its solves (44 to 33), cuOpt and PDLP lose 4 each (52
to 48 and 55 to 51), and SCS 3 on each backend (85 to 82 and 82 to 79). The
table gives both targets, with each set's solvers in the figure's order
(verified solves at :math:`10^{-5}`, then time).

.. list-table:: Verified solves and shifted geometric mean time (s) at the 1e-4 and 1e-5 targets; the interior-point and simplex solvers are shown from the same run at both
   :header-rows: 1
   :widths: 30 24 12 12 12 12

   * - Problem set
     - Solver
     - solved 1e-4
     - time 1e-4
     - solved 1e-5
     - time 1e-5
   * - Maros-Meszaros and QPLIB QPs, largest quartile (40)
     - cuOpt (GPU)
     - 38
     - 4
     - 38
     - 4
   * - 
     - SCS (GPU, cuDSS)
     - 39
     - 7
     - 38
     - 10
   * - 
     - SCS (CPU, MKL Pardiso)
     - 39
     - 8
     - 38
     - 12
   * - 
     - Clarabel
     - 37
     - 11
     - 37
     - 11
   * - 
     - PIQP
     - 37
     - 12
     - 37
     - 12
   * - 
     - OSQP
     - 31
     - 32
     - 31
     - 37
   * - 
     - ProxQP
     - 17
     - 185
     - 16
     - 205
   * - 
     - HiGHS
     - 12
     - 363
     - 9
     - 412
   * - Netlib, Kennington and MIPLIB-relaxation LPs, largest quartile (89)
     - SCS (GPU, cuDSS)
     - 85
     - 19
     - 82
     - 25
   * - 
     - SCS (CPU, MKL Pardiso)
     - 82
     - 26
     - 79
     - 38
   * - 
     - HiGHS
     - 76
     - 32
     - 76
     - 32
   * - 
     - Clarabel
     - 74
     - 61
     - 70
     - 72
   * - 
     - PIQP
     - 62
     - 55
     - 61
     - 57
   * - 
     - PDLP (OR-Tools)
     - 55
     - 134
     - 51
     - 162
   * - 
     - cuOpt (GPU)
     - 52
     - 64
     - 48
     - 77
   * - 
     - OSQP
     - 44
     - 223
     - 33
     - 346
   * - Mittelmann LP set (37)
     - SCS (GPU, cuDSS)
     - 27
     - 178
     - 25
     - 253
   * - 
     - SCS (CPU, MKL Pardiso)
     - 27
     - 228
     - 25
     - 336
   * - 
     - Clarabel
     - 21
     - 672
     - 21
     - 672
   * - 
     - cuOpt (GPU)
     - 25
     - 110
     - 16
     - 412
   * - 
     - HiGHS
     - 15
     - 1697
     - 15
     - 1697
   * - 
     - PDLP (OR-Tools)
     - 21
     - 676
     - 14
     - 1207
   * - 
     - PIQP
     - 11
     - 1684
     - 10
     - 1743

Notes on individual solvers
---------------------------

* **cuOpt.** Run with its default LP method and default settings apart from
  the tolerance and time limit. It reports every LP optimal in its
  :math:`10^{-4}` run (354 of 354), but 56 of those fail the infinity-norm
  residual check used here, 49 of them Kennington and MIPLIB problems: its
  PDLP stops on an L2-relative rule, which can leave larger residuals in the
  infinity norm. The LP answers that pass are very accurate (median residual
  around :math:`10^{-13}`), and its :math:`10^{-4}`, :math:`10^{-5}` and
  :math:`10^{-6}` runs verify 298, 311 and 310 of the 354 LPs at
  :math:`10^{-3}`. Its QP path is a barrier method on the GPU: its
  :math:`10^{-4}` run reports 155 of the 157 QPs optimal, 154 of which pass
  the check, stops with a numerical error on ``9002`` and reaches the time
  limit on ``9008``.
* **PDLP (OR-Tools).** The same L2-relative termination rule applies, with a
  milder effect: at a requested :math:`10^{-4}`, 30 of its 313 "optimal" LP
  returns have infinity-norm residuals above :math:`10^{-3}`. It is shown
  from its :math:`10^{-5}` run, where 4 of 300 do.
* **HiGHS.** Run at its default tolerance, :math:`10^{-7}`. Its QP solver is
  an active-set method and is slow on the larger QPs; its LP simplex has the
  lowest geometric mean time over the full LP set.
* **ProxQP.** Run with its default dense/sparse backend selection; it times
  out on many of the larger problems.
* **Clarabel.** Shown from its :math:`10^{-6}` run on QP and LP and from its
  default :math:`10^{-8}` run on SDP. Each SDPLIB instance with a PSD block of
  order 500 or more that it was run on had a 64 GB container of its own.
* **SDPA and CVXOPT.** Interior-point SDP solvers; SDPA has the lowest
  geometric mean time on the SDP set. Neither takes a time limit, so the
  harness stops a solve that runs past it.
