.. _benchmarks:

Benchmarks
==========

SCS 3.4 is fast on large problems and reliable across problem classes. This
page compares SCS 3.4.0 with the leading open-source solvers on standard
quadratic program (QP), linear program (LP) and semidefinite program (SDP) test
sets, using the open `solver_benchmarks
<https://github.com/bodono/solver_benchmarks>`_ harness, which checks every
returned solution independently against the problem data. The raw results, the
configuration and the scripts behind every figure and table are in
`bodono/solver_benchmarks_results
<https://github.com/bodono/solver_benchmarks_results/tree/main/scs340_2026-12_corrected>`_,
so every number here can be regenerated.

Highlights among the solvers shown, at SCS's default tolerance of
:math:`10^{-4}`:

* **Best on the largest LPs.** With the cuDSS GPU backend, SCS verifies 85 of
  the 89 largest LPs, more than any other solver, with the lowest geometric
  mean solve time. SCS on the CPU is second in both (82).
* **Large, hard LPs.** On Hans Mittelmann's 37 LPs (up to 126 million
  nonzeros), SCS verifies 27 on both backends, more than any other solver.
* **Large QPs.** SCS verifies 39 of the 40 largest QPs on both backends. Only
  cuOpt's GPU barrier verifies more (40), and SCS on the CPU verifies the most
  of the CPU solvers, in the least time.
* **Ahead of the other first-order solvers.** On the QP, LP and Mittelmann
  sets, both SCS backends verify more problems than OSQP, ProxQP and OR-Tools
  PDLP, in less time. On the LP sets SCS also verifies more than cuOpt's GPU
  PDLP, in less time except on the Mittelmann set.
* **Ahead of Clarabel, PIQP and HiGHS on large LPs.** On the CPU, SCS verifies
  more of the largest LPs and of the Mittelmann LPs than any of the three, in
  less time; over all 354 LPs, SCS with cuDSS verifies the most (344).
* **Semidefinite programs.** SCS on the CPU verifies 87 of the 94 SDPs, level
  with SDPA (the faster of the two) and well ahead of Clarabel (72) and CVXOPT
  (67).
* **Infeasibility.** SCS certifies at least 26 of the 29 infeasible Netlib LPs
  at every target from :math:`10^{-4}` to :math:`10^{-8}`. At :math:`10^{-8}`
  it certifies 27 with cuDSS, behind only HiGHS (28).

.. _bench_headline:

Headline results
----------------

Three rows for large problems, at a target of :math:`10^{-4}`: the largest
quarter of the QP test sets, the largest quarter of the LP test sets and the
Mittelmann large-LP set. The largest quarter is the quarter of each set with
the most nonzeros in the constraint matrix, plus the Hessian for QPs. Left:
performance profiles. Middle: verified solves. Right: shifted geometric mean
solve time. Here and in every bar chart below, solvers are ordered by verified
solves, then by geometric mean time.

.. figure:: ../files/bench/landing_grid.png
   :width: 100 %
   :align: center
   :alt: Performance profiles, verified solves and geometric mean solve times on the largest QPs, the largest LPs and the Mittelmann LP set at a target of 1e-4

.. _bench_method:

Methodology
-----------

Every solver gets the same problem, posed in the form the solver takes
natively, and the same time limit: 300 s for QPs and LPs, 900 s for SDPs and
1800 s for the Mittelmann LPs. CPU solvers ran on 4 cores of an AMD EPYC Zen 3
host; SCS with cuDSS and cuOpt on an NVIDIA A100 80GB. SCS used MKL Pardiso in
a :ref:`4-thread source build <python_mkl_threaded_install>`. Clarabel, PIQP,
HiGHS, SDPA and OR-Tools PDLP were set to 4 threads.

**Settings.** First-order solvers (SCS, OSQP, ProxQP, OR-Tools PDLP and cuOpt's
PDLP) run at the target tolerance. Interior-point and simplex solvers
(Clarabel, PIQP, HiGHS, SDPA, CVXOPT and cuOpt's barrier) run at their
defaults, given in the table. Infeasibility detection is on for every solver
that has it; on the infeasible problems its certificate tolerance is the
tighter of the target (down to :math:`10^{-8}`) and its default.

.. list-table:: Solvers, their test sets and settings; "target" is the accuracy of the plot or table (1e-4, 1e-5 or 1e-6 on the optimality sets, down to 1e-8 for certificates)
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
     - target tolerance
   * - cuOpt 26.10.1, PDLP (method forced to PDLP)
     - LP, Mittelmann
     - target tolerance
   * - cuOpt 26.10.1, barrier (method forced to barrier)
     - QP
     - its default tolerances
   * - Clarabel 0.11.1
     - all
     - defaults (1e-8)
   * - PIQP 0.8.1
     - QP, LP, Mittelmann, infeasible LP
     - defaults (1e-8 absolute, 1e-9 relative); on the infeasible LPs, certificate tolerance 1e-6 and 1e-8 at those targets
   * - HiGHS 1.16.1
     - QP, LP, Mittelmann, infeasible LP
     - defaults (1e-7); 1e-8 at the 1e-8 certificate target
   * - SDPA (sdpa-python 0.2.3)
     - SDP, infeasible SDP
     - defaults (1e-7); objective bounds widened from ±1e5 to ±1e30
   * - CVXOPT 1.3.3
     - SDP, infeasible SDP
     - defaults (abstol 1e-7, reltol 1e-6, feastol 1e-7)

cuOpt's ``method`` setting, which by default races several methods on an LP, is
forced to a single one: PDLP on the LPs and barrier on the QPs.

**Verification.** Whatever status a solver reports, the harness recomputes,
from the problem data and in the infinity norm, the relative primal residual,
dual residual and duality gap of each solution, or the residual of each
certificate. A solve counts only if these are all below ten times the target
and it finished within 1.01 times the time limit; everything else counts as a
failure.

**Scoring.** Solvers are ranked by verified solves, then by shifted geometric
mean time (shift 10 s, as in Hans Mittelmann's benchmarks; each failure charged
three times the limit). Time is the solver call's wall-clock time after a
warm-up, including presolve, factorization and GPU transfer. Each problem was
run once.

The results were last updated on 28 December 2026; their README lists what
changed.

.. _bench_qp:

Quadratic programs
------------------

157 problems: Maros-Meszaros (138) and the convex continuous QPLIB instances
(19). At :math:`10^{-4}`, SCS verifies 39 of the 40 largest on both backends
(the top row of the headline figure); cuOpt's GPU barrier verifies all 40 and
Clarabel 37. Over all 157, SCS verifies 152 on both backends, cuOpt's barrier
157, Clarabel 152 and PIQP 151. Both SCS backends verify more QPs than the
other first-order solvers, OSQP and ProxQP, in less time, over all problems and
on the largest quarter.

.. figure:: ../files/bench/qp_1e-4_pair.png
   :width: 100 %
   :align: center
   :alt: Performance profile, verified solves and geometric mean solve times on the 157 QPs at a target of 1e-4

At the tighter :math:`10^{-6}` target, SCS verifies 35 of the 40 largest QPs on
both backends, as many as PIQP and Clarabel, against 39 for cuOpt's barrier,
and more than OSQP (31) and ProxQP (15). Over all 157, cuOpt's barrier verifies
156, PIQP 151, Clarabel 150 and SCS 148 on both backends.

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
     - 157
     - 0.5
     - 40
     - 1.8
     - 156
     - 0.8
     - 39
     - 3.0
   * - Clarabel
     - 152
     - 3.0
     - 37
     - 11.5
     - 150
     - 3.5
     - 35
     - 15.0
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
   * - PIQP
     - 151
     - 2.9
     - 35
     - 13.7
     - 151
     - 2.9
     - 35
     - 13.7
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
     - 122
     - 24.5
     - 16
     - 202.0
     - 116
     - 30.5
     - 15
     - 231.1
   * - HiGHS
     - 103
     - 52.0
     - 14
     - 295.0
     - 85
     - 81.1
     - 9
     - 383.7

.. _bench_lp:

Linear programs
---------------

354 problems: Netlib (93), Kennington (16) and the root LP relaxations of the
245 MIPLIB 2017 benchmark instances on either published list (v1 or v2). Of the
solvers shown, SCS with cuDSS verifies the most of the largest quarter (85 of
89) in the lowest geometric mean time, and SCS on the CPU is second in both
(82). Over all 354, SCS with cuDSS again verifies the most (344), SCS on the
CPU verifies as many as HiGHS (341), and HiGHS and SCS with cuDSS take about
the same geometric mean time (5.3 s). The other first-order solvers, OR-Tools
PDLP (310), cuOpt's PDLP (273) and OSQP (263), trail SCS. At :math:`10^{-6}`,
SCS with cuDSS still verifies the most of the 89 largest LPs (77), ahead of
HiGHS (76).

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
     - 32.9
     - 341
     - 5.3
     - 76
     - 32.9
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
     - 336
     - 8.5
     - 74
     - 59.3
     - 330
     - 9.9
     - 72
     - 64.6
   * - PIQP
     - 328
     - 7.6
     - 67
     - 43.8
     - 321
     - 9.1
     - 66
     - 45.7
   * - PDLP (OR-Tools)
     - 310
     - 19.2
     - 66
     - 55.3
     - 298
     - 27.7
     - 59
     - 85.7
   * - cuOpt PDLP (GPU)
     - 273
     - 20.8
     - 58
     - 48.0
     - 282
     - 18.6
     - 56
     - 56.4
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

`Hans Mittelmann's LP benchmark set <https://plato.asu.edu/ftp/lptestset/>`_ is
the standard collection of large, hard LPs: 37 problems of 100,000 to 126
million nonzeros, three with 10 to 40 million variables. Every solver ran with
an 1800 s limit in 64 GB containers (4 cores, or an A100 80GB for the two GPU
solvers).

SCS verifies 27 of the 37 on both backends, more than any other solver shown.
With cuDSS its geometric mean time is about a third of that of Clarabel, the
best of the interior-point solvers shown; cuOpt's PDLP verifies 26 in less
time.

.. figure:: ../files/bench/lpbig_1e-4_pair.png
   :width: 100 %
   :align: center
   :alt: Performance profile, verified solves and geometric mean solve times on the 37 Mittelmann LPs at a target of 1e-4

At the tighter :math:`10^{-5}` target, SCS verifies 25 of the 37 on both
backends, level with cuOpt's PDLP, which is faster, and ahead of the other
solvers shown.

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
     - 26
     - 83
   * - PDLP (OR-Tools)
     - 23
     - 357
   * - Clarabel
     - 23
     - 578
   * - OSQP
     - 17
     - 1146
   * - HiGHS
     - 15
     - 1697
   * - PIQP
     - 13
     - 1259

.. _bench_infeasible:

Infeasible and unbounded problems
---------------------------------

A solver should also recognise when a problem has no solution; SCS says so with
a certificate of infeasibility or unboundedness that anyone can check against
the problem data. The test sets are the 29 infeasible LPs of the Netlib
collection and the four infeasible SDPLIB instances (two primal infeasible, two
unbounded). cuOpt is not included because it returns no certificate.

The targets are :math:`10^{-4}`, :math:`10^{-6}` and :math:`10^{-8}` on the LPs
and :math:`10^{-4}` on the SDPs. A solve counts only if the solver returns a
certificate (a Farkas ray) that passes the independent check at ten times the
target. The first table gives all three targets, with the solvers ordered as in
the figure.

At :math:`10^{-8}`, SCS certifies 27 of the 29 LPs with cuDSS, behind only
HiGHS (28) of the solvers shown, and 26 on the CPU; it certifies 26 or more at
every target. Every solver run on the four infeasible SDPs certifies all four.

.. figure:: ../files/bench/infeas_pair.png
   :width: 100 %
   :align: center
   :alt: Performance profile, verified certificates and geometric mean time on the 29 infeasible Netlib LPs at a target of 1e-8

.. list-table:: Netlib infeasible LPs (29 problems): verified certificates at each target, checked at ten times the target, and shifted geometric mean time (s), failures charged three times the 300 s limit
   :header-rows: 1
   :widths: 28 12 12 12 12 12 12

   * - Solver
     - certified 1e-4
     - gm 1e-4
     - certified 1e-6
     - gm 1e-6
     - certified 1e-8
     - gm 1e-8
   * - HiGHS
     - 28
     - 1.73
     - 28
     - 1.73
     - 28
     - 1.72
   * - SCS (GPU, cuDSS)
     - 27
     - 5.26
     - 26
     - 6.26
     - 27
     - 5.45
   * - SCS (CPU, MKL Pardiso)
     - 26
     - 6.14
     - 26
     - 6.13
     - 26
     - 6.16
   * - Clarabel
     - 27
     - 3.91
     - 27
     - 3.91
     - 23
     - 15.91
   * - PIQP
     - 24
     - 11.88
     - 23
     - 15.57
     - 21
     - 24.98
   * - PDLP (OR-Tools)
     - 19
     - 62.31
     - 19
     - 62.15
     - 19
     - 60.09
   * - OSQP
     - 16
     - 72.06
     - 17
     - 64.88
     - 15
     - 88.81

.. list-table:: SDPLIB infeasible SDPs (4 problems): verified certificates at a target of 1e-4 (checked at 1e-3) and shifted geometric mean time (s)
   :header-rows: 1
   :widths: 40 20 20

   * - Solver
     - certified
     - gm time
   * - SDPA
     - 4
     - 0.01
   * - SCS (CPU, MKL Pardiso)
     - 4
     - 0.01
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
:math:`10^{-4}`, SCS on the CPU and SDPA each verify 87, more than any other
solver shown, SDPA in less time; SCS with cuDSS verifies 83, Clarabel 72 and
CVXOPT 67. Clarabel was not run on ``equalG11``, ``equalG51``, ``maxG55`` and
``G40mc``, which exceeded the 64 GB memory limit in an earlier run; they count
as failures. At the tighter :math:`10^{-6}` target, SDPA verifies 70 of the 94,
Clarabel 69, CVXOPT 67 and SCS 65 with cuDSS and 62 on the CPU.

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
   * - SDPA
     - 87
     - 10.4
     - 23
     - 9.5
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
     - 72
     - 57.8
     - 12
     - 288.1
   * - CVXOPT
     - 67
     - 101.8
     - 19
     - 116.9

.. _bench_sens:

Sensitivity to the requested tolerance
--------------------------------------

The figure repeats the three headline rows at a target of :math:`10^{-5}`, with
every solve verified at :math:`10^{-4}`. The first-order solvers run at this
target; the interior-point and simplex solvers stay at their defaults.

.. figure:: ../files/bench/landing_grid_1e-5.png
   :width: 100 %
   :align: center
   :alt: Performance profiles, verified solves and geometric mean solve times on the largest QPs, the largest LPs and the Mittelmann LP set at a target of 1e-5

Of the solvers shown, SCS with cuDSS keeps the most verified solves and the
lowest geometric mean time on the largest LPs. On the Mittelmann set both SCS
backends and cuOpt's PDLP verify 25, and on the largest QPs both SCS backends
verify 38 of the 40, against 39 for cuOpt's barrier. The table gives both
targets, each set's solvers ordered as in the figure.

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
     - 40
     - 2
     - 39
     - 3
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
     - 35
     - 14
     - 35
     - 14
   * - 
     - OSQP
     - 31
     - 32
     - 31
     - 37
   * - 
     - ProxQP
     - 16
     - 202
     - 16
     - 202
   * - 
     - HiGHS
     - 14
     - 295
     - 11
     - 335
   * - Kennington and MIPLIB-relaxation LPs, largest quartile (89)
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
     - 33
     - 76
     - 33
   * - 
     - Clarabel
     - 74
     - 59
     - 73
     - 62
   * - 
     - PIQP
     - 67
     - 44
     - 67
     - 44
   * - 
     - cuOpt PDLP (GPU)
     - 58
     - 48
     - 59
     - 46
   * - 
     - PDLP (OR-Tools)
     - 66
     - 55
     - 58
     - 82
   * - 
     - OSQP
     - 44
     - 223
     - 33
     - 346
   * - Mittelmann LP set (37)
     - cuOpt PDLP (GPU)
     - 26
     - 83
     - 25
     - 104
   * - 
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
     - 23
     - 578
     - 22
     - 650
   * - 
     - PDLP (OR-Tools)
     - 23
     - 357
     - 19
     - 546
   * - 
     - HiGHS
     - 15
     - 1697
     - 15
     - 1697
   * - 
     - OSQP
     - 17
     - 1146
     - 14
     - 1673
   * - 
     - PIQP
     - 13
     - 1259
     - 13
     - 1259
