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
  solve time on the largest LPs (18.5 s, against 32.4 s for HiGHS).
* **Large LPs.** On Hans Mittelmann's set of large, hard LPs (up to 126 million
  nonzeros), SCS verifies 27 of the 37 instances on both backends, more than
  any other solver; at the tighter :math:`10^{-5}` target it still verifies the
  most (25 on both backends).
* **Ahead of the other first-order solvers.** On every QP and LP set each of
  them ran, both SCS backends verify more problems than OSQP, ProxQP and
  OR-Tools PDLP, in less time. On the LP sets SCS also verifies more problems
  than cuOpt's PDLP, and in less time except on the Mittelmann set.
* **Ahead of interior-point and simplex solvers on large LPs.** On the CPU, SCS
  verifies more of the largest LPs and of the Mittelmann LPs than Clarabel,
  PIQP or HiGHS, in less time, and over all 354 LPs SCS with cuDSS verifies
  the most problems of any solver (344).
* **Semidefinite programs.** SCS verifies more of the 94 SDPs than any other
  solver shown: 87 on the CPU and 83 with cuDSS, against 71 for Clarabel, 67
  for CVXOPT and 61 for SDPA. On the 31 large sparse relaxations, SCS verifies
  29 on both backends, SDPA 30, and Clarabel and CVXOPT, which hit memory,
  array-size or time limits on many of them, 19 and 20.
* **Infeasibility.** SCS returns certificates of infeasibility or
  unboundedness that can be checked against the problem data. At a target of
  :math:`10^{-8}` it certifies 27 of the 29 infeasible Netlib LPs with cuDSS
  and 26 on the CPU, more than any other solver at that tolerance (HiGHS
  24, OR-Tools PDLP 24, Clarabel 23, PIQP 18), and 26 or more at every
  target from :math:`10^{-4}` to :math:`10^{-8}`.

Over all 157 QPs, most of them small, the interior-point solvers, cuOpt's GPU
barrier among them, verify as many problems as SCS or a few more: cuOpt's
barrier 154, PIQP 152 and Clarabel 152, against 152 for SCS on both backends.
The sections below give every result, including the tighter targets.

.. _bench_headline:

Headline results
----------------

The three rows a user of a large-scale solver is most likely to care about,
at a target accuracy of :math:`10^{-4}`: the largest quarter of the QP test
sets, the largest quarter of the LP test sets, and the Mittelmann large-LP
set. The largest quarter is the quarter of each set with the most nonzeros in
the constraint matrix, plus the Hessian for QPs. Left, the fraction of
problems solved within a factor :math:`\tau` of the fastest solver on each
problem; right, two bar panels with the solvers in the same order and
colours: the number of verified solves (higher is better) and the shifted
geometric mean solve time (lower is better). In this and every other bar
chart on the page the solvers are ordered by verified solves, then by
geometric mean time, so a time bar can be longer than the one below it.
SCS with cuDSS verifies the most problems in all three rows (level with
SCS on the CPU on the largest QPs and on the Mittelmann set) and has the
lowest geometric mean time on the largest LPs. The same figure is on the
front page; the sections below give the full test sets, the
tighter-tolerance results and the methodology.

.. figure:: ../files/bench/landing_grid.png
   :width: 100 %
   :align: center
   :alt: Performance profiles, verified solves and geometric mean solve times on the largest QPs, the largest LPs and the Mittelmann LP set at a target of 1e-4

.. _bench_method:

Methodology
-----------

Every solver gets the same problem, in its native form, and the same time
limit: 300 s for QPs and LPs, 900 s for SDPs and 1800 s for the Mittelmann
LPs. CPU solvers ran on 4 cores of an AMD EPYC Zen 3 host; SCS with cuDSS and
cuOpt on an NVIDIA A100 80GB. SCS used MKL Pardiso in a 4-thread build (the
PyPI wheel uses one thread).

**Settings.** First-order solvers (SCS, OSQP, ProxQP, OR-Tools PDLP and
cuOpt's PDLP) run with their tolerance set to the target accuracy.
Interior-point and simplex solvers (Clarabel, PIQP, HiGHS, SDPA, CVXOPT and
cuOpt's barrier) run at their defaults; for Clarabel, PIQP, HiGHS, SDPA and
CVXOPT these are at least as tight as every optimality target
(:math:`10^{-4}` to :math:`10^{-6}`). SCS, OSQP and ProxQP have their
iteration limits raised to :math:`10^{6}`. Infeasibility detection is on for
every solver that has it, with its certificate tolerance at the tighter of the
target (down to :math:`10^{-8}`) and its default. The table lists each
solver's version and settings.

.. list-table:: Solvers, the test sets each ran and their settings; "target" is the accuracy of the plot or table (1e-4, 1e-5 or 1e-6 on the optimality sets, down to 1e-8 for certificates)
   :header-rows: 1
   :widths: 30 26 44

   * - Solver
     - test sets
     - settings
   * - SCS 3.4.0, CPU (MKL Pardiso) and GPU (cuDSS 1.0.0)
     - all
     - target tolerance; iteration limit 1e6
   * - OSQP 1.1.3
     - QP, LP, Mittelmann, infeasible LP
     - target tolerance; iteration limit 1e6
   * - ProxQP 0.8.4 (proxsuite)
     - QP
     - target tolerance; iteration limit 1e6
   * - OR-Tools PDLP 9.15
     - LP, Mittelmann, infeasible LP
     - target tolerance (its default is 1e-6)
   * - cuOpt 26.10.1, PDLP (method forced to PDLP)
     - LP, Mittelmann
     - target tolerance
   * - cuOpt 26.10.1, barrier (method forced to barrier)
     - QP
     - its default tolerances; one run, scored at every QP target
   * - Clarabel 0.11.1
     - all
     - defaults (1e-8)
   * - PIQP 0.8.1
     - QP, LP, Mittelmann, infeasible LP
     - defaults (1e-8 absolute, 1e-9 relative); certificate tolerance 1e-6 and 1e-8 at those targets
   * - HiGHS 1.16.1
     - QP, LP, Mittelmann, infeasible LP
     - defaults (1e-7); 1e-8 at the 1e-8 certificate target
   * - SDPA (sdpa-python 0.2.3)
     - SDP, infeasible SDP
     - defaults (1e-7); objective bounds widened from ±1e5 to ±1e30
   * - CVXOPT 1.3.3
     - SDP, infeasible SDP
     - defaults (abstol 1e-7, reltol 1e-6, feastol 1e-7)

PDLP in OR-Tools 9.15 accepts only diagonal QP objectives, and OSQP, ProxQP,
PDLP, PIQP, HiGHS and cuOpt have no semidefinite cone. cuOpt appears as two
single methods, with its ``method`` setting forced: PDLP, a first-order
method, on the LPs, and barrier, an interior-point method, on the QPs (cuOpt
26.10.1 solves every problem with a quadratic objective by barrier); its
default concurrent mode, which races several methods on an LP, is in the
results repository.

**Verification.** Whatever status a solver reports, the harness recomputes
each answer's relative primal residual, dual residual and duality gap, or a
certificate's residual, from the problem data. A solve counts only if these
are all below ten times the target and it finished within 1.01 times the time
limit. Every other outcome is a failure, whatever its cause.

**Scoring.** Solvers are ranked by verified solves, then by shifted geometric
mean time (shift 10 s, as in Hans Mittelmann's benchmarks; each failure
charged three times the limit). Time is the solver call's wall-clock time
after a warm-up, including presolve, factorization and GPU transfer. Each
problem was run once.

.. _bench_qp:

Quadratic programs
------------------

157 problems: Maros-Meszaros (138) and the convex continuous QPLIB instances
(19), each QPLIB instance posed as qplib.zib.de poses it. On the largest
quarter (the top row of the headline figure), SCS verifies 39 of the 40 on both
backends at :math:`10^{-4}`, more than any other solver; cuOpt's barrier
verifies 38, Clarabel 37 and PIQP 36. Over all 157 problems, most of them
small, SCS verifies 152 on both backends, against 154 for cuOpt's barrier, 152
for PIQP and 152 for Clarabel. Both SCS backends verify more QPs than the
first-order solvers OSQP (140) and ProxQP (116), in less time, over all
problems and on the largest quarter.

.. figure:: ../files/bench/qp_1e-4_pair.png
   :width: 100 %
   :align: center
   :alt: Performance profile, verified solves and geometric mean solve times on the 157 QPs at a target of 1e-4

At the tighter :math:`10^{-6}` target, SCS verifies 35 of the 40 largest QPs on
both backends, against 38 for cuOpt's barrier, 36 for PIQP and 36 for Clarabel,
and stays well ahead of the other first-order solvers (OSQP 31, ProxQP 15).
Over all 157 problems cuOpt's barrier verifies 153, PIQP 152, Clarabel 151 and
SCS 148 on both backends.

.. figure:: ../files/bench/qp_1e-6_pair_largest.png
   :width: 100 %
   :align: center
   :alt: Performance profile, verified solves and geometric mean solve times on the 40 largest QPs at a target of 1e-6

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
   * - cuOpt barrier (GPU)
     - 154
     - 1.3
     - 38
     - 3.6
     - 153
     - 1.6
     - 38
     - 3.6
   * - PIQP
     - 152
     - 2.8
     - 36
     - 13.0
     - 152
     - 2.8
     - 36
     - 13.0
   * - Clarabel
     - 152
     - 3.0
     - 37
     - 11.5
     - 151
     - 3.3
     - 36
     - 13.8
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
     - 116
     - 30.0
     - 17
     - 181.8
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
245 MIPLIB 2017 benchmark instances on either published list (v1 or v2).
On the largest quarter (89), SCS with cuDSS verifies the most problems of
any solver (85) and has the lowest geometric mean time, and SCS on the CPU
is second in both (82), ahead of HiGHS (76) and of the interior-point
solvers Clarabel (73) and PIQP (61). Over all 354 LPs, SCS with cuDSS
again verifies the most (344), SCS on the CPU verifies as many as HiGHS
(341), and HiGHS and SCS with cuDSS take about the same geometric mean time
(5.28 s and 5.33 s). The other first-order solvers, OR-Tools PDLP (285),
OSQP (263) and cuOpt's PDLP (212), trail SCS by a wide margin under
independent verification (see the notes below). At :math:`10^{-6}`, SCS with
cuDSS still verifies the most of the 89 largest LPs (77), ahead of HiGHS
(76). The first figure is the full 354-problem set at :math:`10^{-4}`;
the second is the largest quarter at :math:`10^{-6}`.

.. figure:: ../files/bench/lp_1e-4_pair.png
   :width: 100 %
   :align: center
   :alt: Performance profile, verified solves and geometric mean solve times on the 354 LPs at a target of 1e-4

.. figure:: ../files/bench/lp_1e-6_pair_largest.png
   :width: 100 %
   :align: center
   :alt: Performance profile, verified solves and geometric mean solve times on the 89 largest LPs at a target of 1e-6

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
     - 335
     - 8.7
     - 73
     - 62.4
     - 329
     - 10.1
     - 72
     - 64.6
   * - PIQP
     - 322
     - 8.5
     - 61
     - 56.2
     - 315
     - 9.9
     - 58
     - 62.7
   * - PDLP (OR-Tools)
     - 285
     - 25.7
     - 45
     - 156.6
     - 266
     - 38.8
     - 40
     - 224.5
   * - OSQP
     - 263
     - 41.9
     - 44
     - 223.5
     - 178
     - 128.8
     - 20
     - 469.9
   * - cuOpt PDLP (GPU)
     - 212
     - 55.5
     - 47
     - 89.4
     - 239
     - 38.6
     - 51
     - 75.3

.. _bench_lpbig:

Large linear programs: the Mittelmann set
-----------------------------------------

The LP test sets above are dominated by small and medium instances, so we also
ran the 37 problems of `Hans Mittelmann's LP benchmark set
<https://plato.asu.edu/ftp/lptestset/>`_, the standard collection of large,
hard LPs: between 100,000 and 126 million nonzeros, with several instances of
10 to 40 million variables. Every solver ran with an 1800 s limit in 64 GB
containers (4 cores, or an A100 80GB for the two GPU solvers), with the
settings described under Methodology. With an 1800 s limit the simplex and
interior-point codes time out here more often than in Mittelmann's own
tables, which allow hours per instance; the point of this set for us is the
size of the problems, not a re-run of his benchmark.

SCS verifies 27 of the 37 on both backends, more than any other solver.
With cuDSS its geometric mean time is 178 s, against 228 s on the CPU
and about a quarter of that of the best of the interior-point solvers,
Clarabel (21 verified, 743 s). cuOpt's PDLP verifies 24 of the 37,
OR-Tools PDLP 18 and OSQP 17.

.. figure:: ../files/bench/lpbig_1e-4_pair.png
   :width: 100 %
   :align: center
   :alt: Performance profile, verified solves and geometric mean solve times on the 37 Mittelmann LPs at a target of 1e-4

At the tighter :math:`10^{-5}` target (the first-order solvers run at that
target, the others held to the tighter check), SCS still verifies the most, 25
of the 37 on both backends; Clarabel verifies 21, cuOpt's PDLP 21, HiGHS 15,
OR-Tools PDLP 14, OSQP 14 and PIQP 12:

.. figure:: ../files/bench/lpbig_1e-5_pair.png
   :width: 100 %
   :align: center
   :alt: Performance profile, verified solves and geometric mean solve times on the 37 Mittelmann LPs at a target of 1e-5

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
   * - cuOpt PDLP (GPU)
     - 24
     - 123
   * - Clarabel
     - 21
     - 743
   * - PDLP (OR-Tools)
     - 18
     - 739
   * - OSQP
     - 17
     - 1146
   * - HiGHS
     - 15
     - 1697
   * - PIQP
     - 12
     - 1384

Every failure counts, including running out of memory (Clarabel on
``L1_sixm1000obs``; SCS with cuDSS on ``thk_48`` and ``L1_sixm1000obs``),
OR-Tools PDLP's 2 GB model limit (``Dual2_5000``, ``dlr2``), solver errors
(OSQP on four problems, Clarabel on three) and worker crashes (PIQP on both
``L1_sixm`` problems). On ``Dual2_5000`` and ``dlr2``, the two largest files,
reading the file counted against the clock, so solvers still running there were
stopped 3 to 8 minutes early; only cuOpt's PDLP solved one of them
(``Dual2_5000``).

.. _bench_infeasible:

Infeasible and unbounded problems
---------------------------------

A solver should also recognise when a problem has no solution, and SCS says so
with a certificate of infeasibility or unboundedness that anyone can check
against the problem data. We ran SCS, HiGHS, OR-Tools PDLP, OSQP, Clarabel
and PIQP on the 29 infeasible LPs of the Netlib collection, and SCS, Clarabel,
SDPA and CVXOPT on the four infeasible SDPLIB instances (two primal
infeasible, two unbounded). cuOpt is not in this section: it returns no
certificate, so its infeasibility answers cannot be checked, and its
single-method runs were made on the feasible sets only. These are small
problems, a median of 460 variables, so this tests detection rather than speed
at scale.

Each solver ran with the same general settings as on the other sets,
infeasibility detection included, at targets of :math:`10^{-4}`,
:math:`10^{-6}` and :math:`10^{-8}`, following the rule under Methodology:
the certificate tolerance is the tighter of the target and the solver's
default. A solve counts only when the solver returns a certificate (a Farkas
ray) that passes the independent check at ten times the target
(:math:`10^{-3}`, :math:`10^{-5}` and :math:`10^{-7}`); a verified
certificate of either kind counts as correct (``cplex1`` and ``mondou2`` are
both primal and dual infeasible), and everything else is a failure, with the
same charge as on the other sets. The figure is at :math:`10^{-8}`; the first
table gives all three targets, with the solvers in the figure's order
(verified certificates at :math:`10^{-8}`, then time).

At :math:`10^{-8}`, SCS certifies 27 of the 29 LPs with cuDSS and 26 on the
CPU, more than any other solver at that tolerance: HiGHS certifies 24, OR-Tools
PDLP 24, Clarabel 23 and PIQP 18. SCS certifies 26 or more at every target.
Clarabel, at its default tolerances throughout, certifies 27 of the 29 at
:math:`10^{-4}` and 27 at :math:`10^{-6}`, but 4 of those certificates miss the
:math:`10^{-7}` check; HiGHS certifies 25 at :math:`10^{-4}` and 25 at
:math:`10^{-6}` from its default run, and its :math:`10^{-8}` run ends in a
solver error on ``klein1`` and ``klein3``. On the four infeasible SDPs (target
:math:`10^{-4}`, each solver with its settings from the SDP set), both SCS
backends, Clarabel, SDPA and CVXOPT certify all four.

.. figure:: ../files/bench/infeas_pair.png
   :width: 100 %
   :align: center
   :alt: Performance profile, verified certificates and geometric mean time on the 29 infeasible Netlib LPs at a target of 1e-8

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
     - 3.92
     - 27
     - 3.92
     - 23
     - 15.92
   * - PIQP
     - 27
     - 3.77
     - 24
     - 12.00
     - 18
     - 45.71
   * - OSQP
     - 16
     - 72.06
     - 17
     - 64.88
     - 15
     - 88.81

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

94 problems: the 88 feasible SDPLIB instances and the 6 Mittelmann SDPs. At
:math:`10^{-4}`, SCS verifies more of them than any other solver shown: 87 on
the CPU and 83 with cuDSS, against 71 for Clarabel, 67 for CVXOPT and 61 for
SDPA. On the 31 large sparse combinatorial relaxations (``theta``, ``mcp``,
``maxG``, ``qpG``, ``equalG`` and the Mittelmann ``G40mc``), SCS verifies 29 on
both backends, against 30 for SDPA, 20 for CVXOPT and 19 for Clarabel; Clarabel
fails on the rest at the memory or time limit, and CVXOPT at the time limit or
its ``INT_MAX`` array-size limit. SCS on the CPU fails on 7 of the 94: the
badly conditioned ``control2`` and ``gpp500-2``, ``biggs``, ``ss30``, the truss
design problem ``trto3``, and the two largest max-cut relaxations, ``maxG55``
and ``maxG60`` (PSD blocks of order 5000 and 7000); SDPA solves ``maxG55`` but
not ``maxG60`` within the limit. At the tighter :math:`10^{-6}` target the
counts out of the 94 are: Clarabel 69, CVXOPT 67 and SDPA 60, against 65 for
SCS with cuDSS and 62 on the CPU. The GPU backend does not help on SDPs: the
time goes into the eigendecompositions of the cone projection, not the linear
system.

.. figure:: ../files/bench/sdp_1e-4_pair.png
   :width: 100 %
   :align: center
   :alt: Performance profile, verified solves and geometric mean solve times on the 94 SDPs at a target of 1e-4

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
   * - Clarabel
     - 71
     - 61.9
     - 12
     - 288.1
   * - CVXOPT
     - 67
     - 101.8
     - 19
     - 116.9
   * - SDPA
     - 61
     - 93.2
     - 15
     - 144.0

.. _bench_sens:

Sensitivity to the requested tolerance
--------------------------------------

The headline plots target :math:`10^{-4}`. To show what a tighter target
costs, the same three rows are repeated with a target of :math:`10^{-5}`,
every solve verified at :math:`10^{-4}`. The first-order solvers run at the
new target; the interior-point and simplex solvers run at their defaults at
both targets, so only the tighter check changes their counts.

.. figure:: ../files/bench/landing_grid_1e-5.png
   :width: 100 %
   :align: center
   :alt: Performance profiles, verified solves and geometric mean solve times on the largest QPs, the largest LPs and the Mittelmann LP set at a target of 1e-5

SCS with cuDSS keeps the most verified solves and the lowest geometric mean
time on the largest LPs (82 of 89), and SCS keeps the most verified solves on
the Mittelmann set (25 of 37 on both backends). On the largest QPs SCS verifies
38 of the 40 on both backends, as does cuOpt's barrier; Clarabel verifies 37
and PIQP 36. On the 37 Mittelmann LPs the counts go from :math:`10^{-4}` to
:math:`10^{-5}` as follows: cuOpt's PDLP 24 to 21, OR-Tools PDLP 18 to 14 and
OSQP 17 to 14, against 27 to 25 for SCS on both backends, so SCS's margin over
the PDLP solvers widens there. On the 89 largest LPs: OSQP 44 to 33, OR-Tools
PDLP 45 to 39, cuOpt's PDLP 47 to 52, and SCS 85 to 82 with cuDSS and 82 to 79
on the CPU. The table gives both targets, with each set's solvers in the
figure's order (verified solves at :math:`10^{-5}`, then time).

.. list-table:: Verified solves and shifted geometric mean time (s) at the 1e-4 and 1e-5 targets
   :header-rows: 1
   :widths: 30 24 12 12 12 12

   * - Problem set
     - Solver
     - solved 1e-4
     - time 1e-4
     - solved 1e-5
     - time 1e-5
   * - Maros-Meszaros and QPLIB QPs, largest quartile (40)
     - cuOpt barrier (GPU)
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
     - 12
     - 37
     - 12
   * - 
     - PIQP
     - 36
     - 13
     - 36
     - 13
   * - 
     - OSQP
     - 31
     - 32
     - 31
     - 37
   * - 
     - ProxQP
     - 17
     - 182
     - 17
     - 185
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
     - 73
     - 62
     - 73
     - 62
   * - 
     - PIQP
     - 61
     - 56
     - 60
     - 58
   * - 
     - cuOpt PDLP (GPU)
     - 47
     - 89
     - 52
     - 68
   * - 
     - PDLP (OR-Tools)
     - 45
     - 157
     - 39
     - 213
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
     - cuOpt PDLP (GPU)
     - 24
     - 123
     - 21
     - 202
   * - 
     - Clarabel
     - 21
     - 743
     - 21
     - 743
   * - 
     - HiGHS
     - 15
     - 1697
     - 15
     - 1697
   * - 
     - PDLP (OR-Tools)
     - 18
     - 739
     - 14
     - 1207
   * - 
     - OSQP
     - 17
     - 1146
     - 14
     - 1673
   * - 
     - PIQP
     - 12
     - 1384
     - 12
     - 1384

Notes on individual solvers
---------------------------

* **cuOpt.** Shown with its ``method`` setting forced to a single method (its
  default, concurrent, races several methods on an LP): PDLP on the LP and
  Mittelmann sets, at the target tolerance, and barrier on the QPs, at its
  default tolerances. At :math:`10^{-4}` its PDLP reports 349 of the 354 LPs
  optimal, and 137 of those fail the check; on the Mittelmann set 36 of the 37,
  and 12 fail. Two things contribute, the second the larger on the 354
  LPs. Like OR-Tools PDLP, it stops on a relative L2-norm rule, which can
  leave larger residuals in the infinity norm used here. And cuOpt is scored
  on the constraint duals it returns. The harness gives cuOpt each variable
  bound as a constraint row, so the multiplier of an active bound has to come
  back as a constraint dual; in cuOpt 26.10.1 the bundled PSLP presolver's
  postsolve can leave the multiplier of a bound that presolve derived from a
  constraint row in the variables' reduced costs instead, and the returned
  duals then fail the dual residual check. Failed returns whose dual residual
  is at least 100 times the one cuOpt reports for its presolved problem, the
  mark of this defect, make up 77 of the 137 on the LPs and 5 of the 12 on
  the Mittelmann set. The defect is fixed in PSLP 0.3 and in cuOpt's
  development branch, but in no cuOpt release as of December 2026. Its
  barrier reports 155 of the 157 QPs optimal at :math:`10^{-4}`, and the check
  rejects 1 of them; it stops with a numerical error on the QPLIB instance
  ``9002`` and reaches the time limit on ``9008``.
* **PDLP (OR-Tools).** The same L2-relative termination rule applies, with a
  milder effect: at a requested :math:`10^{-4}`, 28 of its 311 "optimal" LP
  returns fail the :math:`10^{-3}` check, and at a requested :math:`10^{-5}`,
  33 of 298 fail the :math:`10^{-4}` check.
* **HiGHS.** Run at its default tolerance, :math:`10^{-7}`. Its QP solver is an
  active-set method and is slow on the larger QPs; its LP simplex is about as
  fast as SCS with cuDSS over the full LP set.
* **ProxQP.** Run with its default dense/sparse backend selection; it times
  out on many of the larger problems.
* **Clarabel.** Run at its defaults (:math:`10^{-8}`). Each SDPLIB instance
  with a PSD block of order 500 or more that it was run on had a 64 GB
  container of its own. It exceeded the 64 GB memory limit on ``equalG11``,
  ``equalG51``, ``maxG55`` and ``G40mc`` in an earlier run of this benchmark,
  so with the same version and memory it was not run on them again (they count
  as failures); its worker aborted on ``maxG60``.
* **PIQP.** Run at its defaults, which include an iteration limit of 250,
  with its certificate tolerance tightened to the target on the infeasible
  LPs; its worker crashed on the QPLIB instance ``9008``.
* **SDPA and CVXOPT.** Interior-point SDP solvers, run at their defaults
  (SDPA with its objective bounds widened, see the table under Methodology).
  Neither takes a time limit, so the harness stops a solve that runs past it.
