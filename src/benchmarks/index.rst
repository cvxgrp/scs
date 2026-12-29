.. _benchmarks:

Benchmarks
==========

SCS 3.4 is fast on large quadratic and linear programs (QPs and LPs) and
reliable across problem classes. This page compares SCS 3.4.0 with leading
open-source solvers on standard QP, LP and semidefinite program (SDP) test
sets, using the open `solver_benchmarks
<https://github.com/bodono/solver_benchmarks>`_ harness, which checks every
returned solution independently against the problem data. The raw results, the
configuration and the scripts behind every figure and table are in
`bodono/solver_benchmarks_results
<https://github.com/bodono/solver_benchmarks_results/tree/main/scs340_2026-12_corrected>`_,
so every number here can be regenerated.

Highlights among the solvers shown, with the first-order ones at SCS's default
tolerance of :math:`10^{-4}` and the rest at their own, mostly tighter,
defaults:

* **Best on large LPs.** Of the 89 largest problems in the LP set, SCS verifies
  85 with the cuDSS GPU backend and 82 on the CPU, more than any other solver
  and with the lowest geometric mean times. With cuDSS it also verifies the most
  of all 354 (344).
* **Large, hard LPs.** On Hans Mittelmann's 37 LPs (up to 126 million
  nonzeros), SCS verifies 27 on both backends, more than any other solver.
* **The leading CPU solver on large QPs and LPs.** On the CPU, SCS verifies more
  of the largest QPs, the largest LPs and the Mittelmann LPs than any other CPU
  solver, in less time. On the full QP, LP and SDP sets none verifies more;
  Clarabel, HiGHS and SDPA each tie it on one, in less time.
* **Reliable across problem classes.** SCS and Clarabel are the only solvers
  run on every test set. Of the 663 distinct problems, SCS verifies 626 on
  either backend and Clarabel 605.
* **Ahead of the other first-order solvers.** At every target, both SCS
  backends verify more QPs, LPs and Mittelmann LPs than OSQP, ProxQP and
  OR-Tools PDLP, in less time. At :math:`10^{-4}` SCS also verifies more of both
  LP sets than cuOpt's GPU PDLP, which is faster only on the Mittelmann set.
* **Large QPs.** SCS verifies 39 of the 40 largest QPs on both backends, second
  only to cuOpt's GPU barrier (40).
* **Semidefinite programs.** SCS on the CPU verifies 87 of the 94 SDPs, level
  with SDPA (the faster of the two) and well ahead of Clarabel (72) and CVXOPT
  (67), in less time than either.
* **Infeasibility.** On both backends, SCS certifies at least 26 of the 29
  infeasible Netlib LPs at every target from :math:`10^{-4}` to
  :math:`10^{-8}`; only HiGHS (28) stays ahead throughout.

.. _bench_headline:

Headline results
----------------

Three rows for large problems, at a target of :math:`10^{-4}`: the largest
quarter of the LP test sets, the Mittelmann large-LP set and the largest
quarter of the QP test sets. The largest quarter is the quarter of each set
with the most nonzeros in the constraint matrix, plus the Hessian for QPs.
Left: performance profiles. Middle: verified solves. Right: shifted geometric
mean solve time. Here and in every bar chart below, solvers are ordered by
verified solves, then by geometric mean time.

.. figure:: ../files/bench/landing_grid.png
   :width: 100 %
   :align: center
   :alt: Performance profiles, verified solves and geometric mean solve times on the largest LPs, the Mittelmann LP set and the largest QPs at a target of 1e-4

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
     - target tolerance, in the L2 norm
   * - cuOpt 26.10.1, PDLP (method forced to PDLP)
     - LP, Mittelmann
     - target tolerance, in the L2 norm
   * - cuOpt 26.10.1, barrier (method forced to barrier)
     - QP
     - defaults (1e-4)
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
run once. The total of 663 problems counts the 12 LPs that are in both LP sets
once, with their Mittelmann run.

The results were last updated on 28 December 2026; their README lists what
changed.

.. _bench_lp:

Linear programs
---------------

354 problems: Netlib (93), Kennington (16) and the root LP relaxations of the
245 MIPLIB 2017 benchmark instances on either published list (v1 or v2). Of the
solvers shown, SCS with cuDSS verifies the most of the largest quarter (85 of
89) in the lowest geometric mean time, and SCS on the CPU is second in both
(82), ahead of HiGHS (76). Over all 354, SCS with cuDSS again verifies the most
(344), in the same geometric mean time as HiGHS (5.3 s), and SCS on the CPU
verifies as many as HiGHS (341). Both backends verify more than the other
first-order solvers, OR-Tools PDLP (310), cuOpt's PDLP (273) and OSQP (263), in
less time. At :math:`10^{-6}`, SCS with cuDSS still verifies the most of the 89
largest (77), ahead of HiGHS (76), which is faster; over all 354, HiGHS
verifies 341 and SCS 333 with cuDSS and 331 on the CPU.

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

SCS verifies 27 of the 37 on both backends, more than any other solver shown;
cuOpt's PDLP verifies 26, in less time. OR-Tools PDLP and Clarabel, the next of
the CPU solvers shown, verify 23 each and take 1.6 and 2.5 times as long as SCS
on the CPU.

.. figure:: ../files/bench/lpbig_1e-4_pair.png
   :width: 100 %
   :align: center
   :alt: Performance profile, verified solves and geometric mean solve times on the 37 Mittelmann LPs at a target of 1e-4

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

.. _bench_qp:

Quadratic programs
------------------

157 problems: Maros-Meszaros (138) and the convex continuous QPLIB instances
(19). At :math:`10^{-4}`, SCS verifies 39 of the 40 largest on both backends,
behind only cuOpt's GPU barrier (40) of the solvers shown, and ahead of
Clarabel (37) and PIQP (35), in less time than either. Over all 157, SCS
verifies 152 on both backends, ahead of the other first-order solvers, OSQP
(140) and ProxQP (122), in less time. Clarabel verifies 152, PIQP 151 and
cuOpt's barrier 157, each faster than SCS.

.. figure:: ../files/bench/qp_1e-4_pair.png
   :width: 100 %
   :align: center
   :alt: Performance profile, verified solves and geometric mean solve times on the 157 QPs at a target of 1e-4

At the tighter :math:`10^{-6}` target, SCS verifies 35 of the 40 largest QPs on
both backends, level with PIQP and Clarabel; cuOpt's barrier verifies 39. Over
all 157, SCS verifies 148 on both backends, ahead of OSQP (126) and ProxQP
(116) and behind cuOpt's barrier (156), PIQP (151) and Clarabel (150).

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

.. _bench_sdp:

Semidefinite programs
---------------------

94 problems: the 88 feasible SDPLIB instances and the 6 Mittelmann SDPs. At
:math:`10^{-4}`, SCS on the CPU verifies 87, level with SDPA, which is faster,
and more than any other solver shown; SCS with cuDSS verifies 83, Clarabel 72
and CVXOPT 67. At the tighter :math:`10^{-6}` target, SCS verifies 65 with
cuDSS and 62 on the CPU, against 70 for SDPA, 69 for Clarabel and 67 for
CVXOPT. Clarabel was not run on ``equalG11``, ``equalG51``, ``maxG55`` and
``G40mc``, which exceeded the 64 GB memory limit in an earlier run; they count
as failures.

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

SCS certifies at least 26 of the 29 LPs at every target, on both backends. At
:math:`10^{-8}`, the target in the figure, it certifies 27 with cuDSS and 26 on
the CPU, behind only HiGHS (28) of the solvers shown. Every solver run on the
four infeasible SDPs certifies all four.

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

.. _bench_sens:

Headline results at a tighter tolerance
---------------------------------------

Of the solvers shown, SCS still verifies the most of the 89 largest LPs at a
target of :math:`10^{-5}`: 82 with cuDSS, in the lowest geometric mean time, and
79 on the CPU. On the Mittelmann set both backends verify 25, level with
cuOpt's PDLP, which is faster, and ahead of the other solvers shown. On the
largest QPs both verify 38 of the 40, behind only cuOpt's barrier (39). On all
three sets SCS on the CPU verifies the most of the CPU solvers shown; HiGHS is
faster on the largest LPs and Clarabel on the largest QPs.

.. figure:: ../files/bench/landing_grid_1e-5.png
   :width: 100 %
   :align: center
   :alt: Performance profiles, verified solves and geometric mean solve times on the largest LPs, the Mittelmann LP set and the largest QPs at a target of 1e-5
