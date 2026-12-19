.. _scaling:

Non-identity DR Scaling
=======================

In this note we derive the update equations when using a non-identity scaling.
Standard Douglas-Rachford splitting applied to the SCS problem is described in
the :ref:`algorithm` page.  Now consider modifying DR splitting to use a
diagonal matrix :math:`R` instead of :math:`I`. This is useful because the
matrix :math:`R` can be selected to provide better convergence in practice.  The
algorithm then becomes:

.. math::
  \tilde u^{k+1} &= (R + \mathcal{Q})^{-1} R w^k \\
  u^{k+1} &= (R + N_{\mathcal{C}_+})^{-1} R (2 \tilde u^{k+1} - w^k) \\
  w^{k+1} &= w^k + u^{k+1} - \tilde u^{k+1} \\

which yields :math:`w^k \rightarrow u^\star + R^{-1} \mathcal{Q}(u^\star)` where
:math:`0 \in \mathcal{Q}(u^\star) + N_{\mathcal{C}_+}(u^\star)`.

This changes the first two steps of the procedure. The :ref:`linear projection
<linear_solver>` and the cone projection (explained next).

Cone projection
---------------

Note that :math:`R` has to be chosen so that the cone projection can still be
computed. To do this we ensure that the entries of :math:`R > 0` corresponding
to each cone are constant within that cone, with two exceptions. Both arise
only with the :code:`adaptive_diag_scale` :ref:`setting <settings>`, which is
on by default and is described in :ref:`per_row_refinement`: each row of the
box cone can have its own entry, and the entries of a real PSD block can take
a rank-one form. (The zero and nonnegative cones are products of
one-dimensional cones, so each of their rows can have its own entry too.)
When the entries are constant within a cone, :math:`R` does not affect the
projection onto that cone in any way, since for sub-cone :math:`\mathcal{K}`:

.. math::
    &x = (r I + \partial I_{\mathcal{K}})^{-1} (r y) \\
    \Rightarrow \quad  &  0 \in r(x - y) + \partial I_{\mathcal{K}}(x) \\
    \Rightarrow \quad & x = \mbox{argmin}_z || z - y ||^2 \mbox{ s.t. } z \in \mathcal{K}.

In other words, for these cones

.. math::
   (R +  \partial I_{\mathcal{K}})^{-1} R = (I +  \partial I_{\mathcal{K}})^{-1}.

For the two exceptions the projection does depend on :math:`R`, and it is
computed exactly in the norm that :math:`R` defines (see the Moreau
decomposition below). The box cone projection solves a weighted problem in
its scalar variable, and the PSD projection applies a diagonal congruence
before and after the usual eigendecomposition.

The box cone's scalar problem is the minimization of a convex piecewise
quadratic in :math:`t`, whose derivative is piecewise linear, increasing, and
changes slope at the breakpoints :math:`t = x_j / u_j` and
:math:`t = x_j / l_j`. SCS solves it with Newton's method from the previous
iteration's :math:`t`, kept inside a bracket on the root, and falls back to
sorting the breakpoints. It stops only when the derivative changes sign
across an interval that contains no breakpoint, so the result is exact up to
rounding: there is no tolerance that a short step can meet while the root is
still far away (see :code:`proj_box_cone` in :code:`src/cones.c`). This
matters because ADMM relies on the projection being exact. SCS 3.3's version
stopped on a step-size tolerance, and on a problem with bounds of
:math:`10^{20}` left finite (no normalization) it returned
:math:`t \approx 10^{-20}` where the answer was between 0.002 and 0.3. With
the box cone's :math:`t` weighted at 1000 (see :ref:`box_t_weight`), each
such :math:`t` was the starting point of the next projection and the solve ran
to its iteration limit.


Selecting :math:`R`
-------------------

For SCS we take

.. math::
  R =  \begin{bmatrix}
    \rho_x I_n   &        0    &   0 \\
    0     &     \mathrm{diag}(\rho_y) &   0 \\
    0     &               0     &   d
  \end{bmatrix}

where :math:`I_n` is :math:`n \times n` identity, :math:`\rho_x \in \mathbf{R}`,
:math:`\rho_y \in \mathbf{R}^m` and :math:`d \in \mathbf{R}`. The :math:`\rho_y`
term includes the effect of the parameter :code:`scale`, which is updated
heuristically to improve convergence. Basically

.. math::

    \rho_y \approx (1/\mathrm{scale}) I

with two differences. First, two kinds of row get a smaller entry: every
row of the zero cone (an equality) gets
:math:`\rho_y = 1 / (1000\ \mathrm{scale})`, and the first entry :math:`t`
of a box cone with bounds gets :math:`\rho_y = 1 / (300\ \mathrm{scale})`
(see :ref:`box_t_weight`).
Second, with :code:`adaptive_diag_scale` each row :math:`i` has its own
multiplier :math:`f_i`, which acts like a scale for that row alone:

.. math::

    \rho_{y,i} = \frac{1}{\mathrm{scale}\ f_i}

for most rows, :math:`\rho_{y,i} = 1 / (1000\ \mathrm{scale}\ f_i)` for a
row of the zero cone and :math:`\rho_{y,i} = 1 / (300\ \mathrm{scale}\ f_i)`
for the box cone's :math:`t` entry. The factors 1000 and 300 are
:code:`ZERO_CONE_RY_FACTOR` and :code:`BOX_T_RY_FACTOR` in
:code:`include/glbopts.h`. The multipliers start at one, so at the start of a
solve on a new workspace they change nothing, and they are kept in
:math:`[10^{-3}, 10^{3}]`. How they are updated is described in
:ref:`per_row_refinement`. So as scale increases, :math:`\rho_y` decreases
and vice-versa.

The quantity :math:`\rho_x` is determined by the :ref:`setting <settings>` value
:code:`rho_x`. The quantity :math:`\rho_y` is determined by the :ref:`setting
<settings>` value :code:`scale` but is updated adaptively using the techniques
described in :ref:`Dynamic scale updating <updating_scale>`. Finally,  :math:`d`
is determined by :code:`TAU_FACTOR` in the code defined in :code:`glbopts.h`.

.. _box_t_weight:

The box cone's :math:`t` entry
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The box cone is :math:`\{(t, s) \mid t l \leq s \leq t u\}`. Bounds
:math:`l \leq a^\top x \leq u` are usually posed with :math:`t` fixed to one:
the row of :math:`A` for :math:`t` is zero and its entry of :math:`b` is one,
so that row is the equality :math:`s_t = \tau`, although :math:`t` is a cone
entry. SCS gives the :math:`t` entry
:math:`\rho_y = 1 / (300\ \mathrm{scale})`, in single and double precision:
300 times the weight of an inequality row, and 0.3 times the weight of a
zero-cone row. A box cone of size one is :math:`t \geq 0` alone, with no
bounds, and keeps :math:`1 / \mathrm{scale}` like a nonnegative row. The
factor is a compile-time constant, :code:`BOX_T_RY_FACTOR` in
:code:`include/glbopts.h`; to try another value, change it there and
rebuild.

Why a large weight: weighted like an inequality row, :math:`t` can stop off
one by up to the primal tolerance, about :math:`\epsilon (1 + \|Ax\|_\infty)`,
because SCS's primal residual measures :math:`t - 1` against the largest
entry of :math:`Ax`. Each bound is then met only up to :math:`|t - 1|` times
the bound, so on problems with large bounds a bound could be violated by
more than the tolerance. Two things guard against this. A solve stops only
when the :math:`t` row also passes the primal test on its own entries (see
:ref:`termination`), whatever the weight, but that test can only hold a
solve back until the row passes. The weight keeps :math:`t` near
:math:`\tau` along the way, through the box projection, whose metric weighs
:math:`t` by :math:`1 / \rho_y`, and through the linear system.

Why not larger: the weight also anchors :math:`\tau` in its update
(:code:`root_plus`), the more firmly the larger the factor, so a problem
that needs :math:`\tau` to move converges slowly or stalls, and above 1000
certificates of infeasibility take more iterations (12% more at
:math:`10^4`, 69% more at :math:`10^5`, measured before the row's test).
Any positive weight is a valid metric, so the factor changes the path SCS
takes, never the solution.

Why 300: a screen of factors 1, 10, 30, 100, 300 and 1000 with the row's
test, on 492 benchmark problems (483 of them with box cones) at eps
:math:`10^{-4}` and :math:`10^{-6}`, plus one QP at :math:`10^{-4}` that a
QP benchmark harness had loaded wrongly (QPLIB 8515 with each off-diagonal
objective entry counted twice; only factor 1, with or without the row's
test, and 300 solved that run, and over 9 starts 300 solved it from 2, 1000
with the row's test from none; posed as QPLIB poses it, SCS solves it in 25
iterations), one run each from the default start, with QDLDL on one thread
on 64-bit ARM Linux, every status checked independently against the
problem's KKT conditions at 10 times eps:

- 300 and 1000 solved the most: 471 and 470 of 493 problems at
  :math:`10^{-4}`, 455 and 456 of 492 at :math:`10^{-6}`. 300 was within
  noise of 1000 in time (shifted geometric mean of the time, failures
  penalized, 0.984 times 1000's, 95% interval 0.912 to 1.061).
- 30 and 100 were within noise of 1000 in problems solved but slower beyond
  noise on this one start (over 9 starts, 1.054 and 1.049 times 1000's
  time with the test, within noise, and 1.063 and 1.058 times 300's,
  beyond it).
- Factors 1, the weight in SCS 3.3, and 10 solved fewer beyond noise (462
  and 461 at :math:`10^{-4}`, 449 and 452 at :math:`10^{-6}`) and took
  longer; without the row's test they also solved fewer than 1000 without
  it (457 and 462 against 470 at :math:`10^{-4}`, 447 and 449 against 454
  at :math:`10^{-6}`).
- Within noise the choice is holistic. 300 verified more certificates of
  infeasibility (52 against 50 of 58 runs: one problem, cplex1, at both
  eps) and anchors :math:`\tau` 0.3 times as firmly as 1000. It holds
  :math:`t` a little less tightly: where SCS stops at eps :math:`10^{-4}`,
  the 90th percentile of :math:`|t - 1|` is :math:`9.0 \times 10^{-6}`
  against :math:`5.5 \times 10^{-6}`. The certificates did not carry over
  to the suites below: there 300, 1000 and SCS 3.3.2 all certified cplex1,
  and on the CPU 1000 without the row's test certified vol1 at
  :math:`10^{-6}` and :math:`10^{-8}` where 300 did not (on the GPU each
  certified it where the other did not).
- Over 9 starting scales on the 163 runs where the candidates differed, 300 had
  the most expected solves, 923.1 of 985 against 922.1 for 1000 with the test
  and 921.1 without it (300 against 1000 with the test: 16 runs better, 12
  worse, sign test p = 0.57; perold at :math:`10^{-6}` alone accounts for the
  difference, solved from all 9 starts at 300 and from none at the other four
  candidates, and the other differences cancel). Of the factors with the test
  it had the lowest penalized time, 0.992 times 1000's (95% interval 0.957 to
  1.027); 1000 without the test was a little lower (300 took 1.008 times its
  time, 0.966 to 1.050). All of these are within noise. cplex1's certificates
  came from the default start only (1 of 9 at each eps).

On the full CPU benchmark suite (MKL Pardiso on 4 threads, AMD Milan x86-64,
one run per problem and eps, every status checked the same way), 300 with
the row's test solved as many problems as 1000 without it, within noise, at
every eps: 637 against 640 of 675 at :math:`10^{-4}`, 513 against 509 of 548
at :math:`10^{-5}`, 567 each of 634 at :math:`10^{-6}` and 26 against 27 of
29 at :math:`10^{-8}`. Problems without a box cone (the SDPs) are the same
runs in both. Both solved more than SCS 3.3.2 from :math:`10^{-4}` to
:math:`10^{-6}`. On the GPU suite (cuDSS on an NVIDIA A100) the same held: 637
against 633 at :math:`10^{-4}`, 517 against 515 at :math:`10^{-5}`, 572
against 575 at :math:`10^{-6}` and 27 against 26 at :math:`10^{-8}`, each
within noise. There the Mittelmann LPs took longer at 300, from more
iterations, in three single runs: fhnw-binschedule1 at :math:`10^{-4}` and
:math:`10^{-5}` ran to the 1,800 s limit against 152 s and 192 s, its points
there inside the requested eps, which fits the row's test holding the
stop, and supportcase10 at :math:`10^{-5}` reached the limit unsolved, against
259 s. On the CPU only fhnw-binschedule1 at :math:`10^{-5}` moved that way
(the limit against 308 s; at :math:`10^{-4}` it took 327 s against 322 s, and
supportcase10 reached the limit at both). At :math:`10^{-5}` SCS 3.3.2 also
ran fhnw-binschedule1 to the limit on both. PRIMALC8 at :math:`10^{-4}`, the
case the row's test was added for, solved at 300, where 1000 without the test
stopped at a point the check rejected. The indirect solvers were not measured
at 300 beyond the test suites. :code:`BOX_T_RY_FACTOR` in
:code:`include/glbopts.h` has the data.

Known cases at 300, against 1000 (details in :code:`include/glbopts.h`):

- In the CPU suite above, against 1000 without the row's test: on QGROW15
  SCS stops claiming dual infeasibility, a claim the independent check
  rejects, as SCS 3.3.2 does; forplan at eps :math:`10^{-6}` reaches the
  iteration limit, and vol1 (infeasible) at :math:`10^{-6}` and
  :math:`10^{-8}` gets no certificate within it; some problems take much
  longer (greenbea at eps :math:`10^{-5}`: 126 s against 1.5 s), while
  others take much less (LISWET12 at :math:`10^{-4}`: 0.6 s against
  48.5 s). In the GPU suite QGROW15 went the same way except at
  :math:`10^{-4}`, where 1000 made the same claim; neither solved forplan at
  :math:`10^{-6}`; and vol1 went both ways.
- On neos-3754224-navua at eps :math:`10^{-5}` (macOS arm64, QDLDL, 9
  starting scales, a cap of 2,000 iterations), SCS stopped solved from 1
  start at 300, none at 1000, 8 at 30 and all 9 at 100, 10 and 1 (factor 1
  without the row's test), as SCS 3.3.2 does from all 9.
- Other losses to 1000: ns1116954 at eps :math:`10^{-4}` (300 needs 125
  iterations against 100 and about twice the time, so over 9 starts 4 of its
  runs on the screen's slower cores ended past the time limit; 1000 solved all
  9), rocI-4-11 at :math:`10^{-6}` (300 reached the time limit from all 9
  starts, 1000 with the row's test solved it from 4), neos-4413714-turia at
  :math:`10^{-4}` (with the row's test, 30, 100, 300 and 1000 each ran to the
  time limit from all 9 starts, where 1000 without it solved it from 6: a cost
  of the test, not of the factor; in the CPU suite 166 s against 80 s) and, in
  the CPU suite, rocI-4-11 at :math:`10^{-5}`, map16715-04 at :math:`10^{-4}`
  and supportcase7 at :math:`10^{-5}`, where 300 reached the 300 s limit and
  1000 without the row's test took 0.8 s, 35 s and 31 s.

This weight needs an exact box projection (see above): with the weight at
1000, a projection that stopped short of the true :math:`t` made the solve
cycle to its iteration limit.

When the weight was introduced (factor 1000, before the row's test), it was
measured against no weight on 30 benchmark problems with box cones, 16 or 8
starting scales each, with every status checked independently against the
original problem at 10 times the tolerance:

- With the direct solver (QDLDL), 397 of 432 runs met the tolerance against
  272 without the weight (eps :math:`10^{-4}` and :math:`10^{-6}`), the
  shifted geometric mean of the total time over the runs both solve was 0.87
  to 0.95 times (depending on which runs are compared), and the median
  :math:`|t - 1|` where SCS stops fell from :math:`2.5 \times 10^{-4}` to
  :math:`2.6 \times 10^{-7}`.
- But some starting scales fall into a very slow regime. On pilotnov at eps
  :math:`10^{-4}`, 4 of 8 starts took 61,000 to 643,000 iterations instead of
  about 2,000 (all still solved). At eps :math:`10^{-6}`, perold reached the
  iteration or time limit on all 16 starts (without the weight SCS stopped on
  its own test on all 16, at points that fail the independent check), and
  pilot took a median of 295,000 iterations against 32,000 (8 of 16 solved
  against 1).
- With the indirect solver (CG, limited to 60 seconds a solve, 58 runs), no
  run was lost and one more solved; CG reached that limit on the same 30 runs
  with or without the weight.

The weight also makes :math:`\tau` smaller at the solution, because the
:math:`t` entry of :math:`v` is :math:`y_t + s_t / \rho_y` with
:math:`s_t = \tau b_t` (on hs21_tiny_qp, 0.019 at factor 1000 against 0.34
at factor 1). In double precision this is harmless; in single precision
fixed absolute floors on the iterate, such as the CG solver's
(:code:`CG_BEST_TOL`, :math:`10^{-6}` there), cost more accuracy. A factor
of :math:`10^4` makes :math:`\tau` ten times smaller again, and in single
precision the CG solver then stalled on the hs21_tiny_qp test from about
half of its starting scales; at 1000 it did not, and at 300 the test suites
pass in single precision.

When you warm-start a new workspace, also pass the :code:`scale` the previous
solve ended at (:code:`info.scale`): with adaptive scaling a warm start at
another scale is a warm start in another metric.

Root-plus function
------------------

The linear projection :math:`\tilde u^{k+1} = (R + \mathcal{Q})^{-1} R w^k`
reduces to solves with a fixed matrix and one scalar quadratic. Write
:math:`w^k = (\mu^k, \eta^k)` with :math:`\mu^k \in \mathbf{R}^{n+m}` and
:math:`\eta^k \in \mathbf{R}`, let :math:`R_{-1}` be the first :math:`n+m`
rows and columns of :math:`R`, and let

.. math::
  M = \begin{bmatrix} P & A^\top \\ -A & 0 \end{bmatrix}, \qquad
  p^k = (R_{-1} + M)^{-1} R_{-1} \mu^k, \qquad
  g = (R_{-1} + M)^{-1} \begin{bmatrix} c \\ b \end{bmatrix}.

Then :math:`\tilde u^{k+1} = (p^k - \tau g, \tau)`, where :math:`\tau` is the
larger root of

.. math::
  \tau^2 (d + g^\top R_{-1} g) + \tau (g^\top R_{-1} \mu^k - 2 g^\top R_{-1} p^k - d \eta^k) + (p^k)^\top R_{-1} (p^k - \mu^k) = 0,

computed by the :code:`root_plus` function. This root is never negative, since
the last term is :math:`-(p^k)^\top M p^k \leq 0`. The vector :math:`g` does
not depend on the iterate, so each iteration solves only for :math:`p^k` (see
:ref:`g_refinement`).

Other than when computing :math:`\kappa` (which does not affect the algorithm)
the quadratic is the *only* place where :math:`d` appears, so we have a lot of
flexibility in how to choose it and it can even change from iteration to
iteration. It is an open question on how best to select this parameter.

Moreau decomposition
--------------------
The projection onto a cone under a diagonal scaling also satisfies a
Moreau-style decomposition identity, as follows:

.. math::
   x + R^{-1} \Pi_\mathcal{C^*}^{R^{-1}} ( - R x ) = \Pi_\mathcal{C}^R ( x )

where :math:`\Pi_\mathcal{C}^R` denotes the projection onto convex cone
:math:`\mathcal{C}` under the :math:`R`-norm, which is defined as

.. math::
  \|x\|_R = \sqrt{x^\top R x}.

This identity is useful when deriving cone projection routines, though most
cones are either invariant to this or we enforce that :math:`R` is constant
across them. Note that the two components of the decomposition are
:math:`R`-orthogonal.

Dual vector
-----------

In order to get the dual vector :math:`v^k` that contains :math:`s^k` and
:math:`\kappa^k` we use:

.. math::
  v^{k+1} = R( u^{k+1} + w^k - 2 \tilde u^{k+1} ) \rightarrow \mathcal{Q}(u^\star),

and we have

.. math::
  v^{k+1} &= R( u^{k+1} + w^k - 2 \tilde u^{k+1} ) \\
          &= R( \Pi^R_{\mathcal{C}_+} (2 \tilde u^{k+1} - w^k) + w^k - 2 \tilde u^{k+1}) \\
          &= R( R^{-1} \Pi^{R^{-1}}_{\mathcal{C}^*_+} (R(w^k -2 \tilde u^{k+1}))) \\
          &= \Pi^{R^{-1}}_{\mathcal{C}^*_+} (R(w^k -2 \tilde u^{k+1})) \\
          &\in \mathcal{C}^*_+

by Moreau, and finally note that :math:`v^k \perp
u^k` from the fact that the Moreau decomposition is :math:`R`-orthogonal.

.. _updating_scale:

Dynamic scale updating
----------------------
The choice of the :code:`scale` parameter can have a large impact on the
performance of the algorithm and the optimal choice is highly problem
dependent. SCS can dynamically adjust the :code:`scale` parameter
on the fly via a heuristic procedure that can substantially improve convergence
in practice. This procedure is enabled by the :code:`adaptive_scale`
:ref:`setting <settings>`. The procedure attempts to balance the convergence
rate of the primal residual with the dual residual. Loosely speaking, the
:code:`scale` parameter will be increased if the primal residual is much larger
than the dual and decreased if the opposite is true.

The procedure does not run at every iteration. It runs at the iterations where
SCS computes the residuals to test for convergence, which is every 25
iterations starting at iteration 0 (:code:`CONVERGED_INTERVAL` in
:code:`include/glbopts.h`). At each of these iterations it takes one sample
of the imbalance between the two residuals and then decides whether to update.
It reads only iterates the :ref:`acceleration <acceleration>` safeguard has
accepted: when the accelerated step of such an iteration is rejected, the
convergence test, the sample and the decision move to the next iteration,
which carries no accelerated step. Iteration counts below (:math:`l`, and the
100 iterations between updates) are counted from the iterations the checks
were due at, so a check that moves does not change them.

Specifically, at such an iteration :math:`k` consider the case where :math:`l`
iterations have elapsed since the last update of the :code:`scale` parameter
or of the per-row multipliers described below, and denote by
:math:`(x, y, \tau) = u^k` and :math:`(0, s, \kappa) = v^k`.
Two measures of the imbalance between the primal and the dual residual are
blended. The first is how far each residual is from its own :ref:`stopping
threshold <termination>`, with :math:`\tau` multiplied through:

.. math::
   d^k_p = \frac{\|Ax + s - b \tau\|}{\epsilon_\mathrm{abs} \tau + \epsilon_\mathrm{rel} \max(\|Ax\|, \|s\|, \|b \tau \|)}

.. math::
   d^k_d = \frac{\|Px + A^\top y + c \tau\|}{\epsilon_\mathrm{abs} \tau + \epsilon_\mathrm{rel} \max(\|Px\|, \|A^\top y\|, \|c \tau \|)}

so a value of one or less means that residual would pass the test (with a
box cone, the :math:`t` row's own test of the :ref:`termination criteria
<termination>` is not part of :math:`d^k_p`, so a solve can continue with both
distances at or below one). By default
we use the :math:`\ell_\infty` norm for these quantities, which can be changed
using the :code:`SCALE_NORM` constant in :code:`include/glbopts.h`. The second
measure is the residuals themselves, :math:`\tilde r^k_p` and
:math:`\tilde r^k_d`, in the space the iteration runs in (that is, after
:ref:`equilibration <equilibration>` when :code:`normalize` is on), with
nothing divided out.

Balancing the distances :math:`d^k_p` and :math:`d^k_d` evens out how far each
side still has to go, which is the right target whenever both can be trusted.
A distance cannot be trusted when the residual is as large as the terms it is
measured against: such a residual has no correct digits, and its distance then
sits at a ceiling of about :math:`1 / \epsilon_\mathrm{rel}` whatever the
iterate does. The clearest case is a feasibility problem, :math:`c = 0` and
:math:`P = 0`, where the dual residual is :math:`A^\top y` and is therefore
the only term it is measured against. Its distance is at the ceiling on every
iteration, so balancing the distances alone would read the dual as permanently
behind and drive the :code:`scale` down to its lower limit. To handle this,
define the saturation of each side and the resulting weight

.. math::
   \sigma^k_p = \min(1, \epsilon_\mathrm{rel} d^k_p), \quad
   \sigma^k_d = \min(1, \epsilon_\mathrm{rel} d^k_d), \quad
   \theta^k = (1 - \sigma^k_p)(1 - \sigma^k_d),

so that the scalar :math:`\theta^k` is close to one when both residuals are
small against their terms and zero when either is at its ceiling. The sample
taken at iteration :math:`k` is

.. math::
   \rho^k = \left(\frac{d^k_p}{d^k_d}\right)^{\theta^k}
            \left(\frac{\|\tilde r^k_p\|}{\|\tilde r^k_d\|}\right)^{1 - \theta^k}.

Since the stopping thresholds enter the sample, the :code:`eps_abs` and
:code:`eps_rel` settings affect the updates of the :code:`scale`, and
therefore the iterates, not only the point at which the solve stops. They
enter only through the ratio
:math:`\epsilon_\mathrm{abs} / \epsilon_\mathrm{rel}`: a common factor cancels
in :math:`d^k_p / d^k_d` and in the saturations. So tightening both
tolerances by the same factor, for example from :math:`10^{-4}` to
:math:`10^{-6}` each, leaves the samples unchanged up to rounding, while
changing one of them alone changes the samples, and the solve can then follow
a different path from the first update on.

Now let :math:`S` be the set of iterations at which a sample has been taken
since the last update (or since the start of the solve), up to and including
:math:`k`, and consider

.. math::
  \beta = \left(\prod_{j \in S} \rho^{j}\right)^{1/|S|}

ie, :math:`\beta` is the geometric mean of the samples taken since the last
update. If this number is larger than 10 or smaller than 1/10 *and* if
sufficient iterations have passed since the last update (:math:`l` at least
100, as determined by :code:`RESCALING_MIN_ITERS`) then an update of the
:code:`scale` parameter is triggered:

.. math::
   \mbox{scale}^+ = \min(\max(\sqrt{\beta}\ \mbox{scale},\ 10^{-6}),\ 10^{6}).

The presence of the square root is to prevent over-shooting the 'optimal'
scale parameter, which could lead to oscillation. The limits are
:code:`MIN_SCALE_VALUE` and :code:`MAX_SCALE_VALUE` in
:code:`include/glbopts.h`. If the :code:`scale` is already at one of them and
:math:`\beta` would push it further out, then no update of the :code:`scale`
takes place (the per-row multipliers described below can still be updated on
their own). The limits apply to the updates only: the :code:`scale`
:ref:`setting <settings>` can be any positive number.

With these values :math:`\beta` is the geometric mean of four samples the
first time an update is allowed after an earlier one (five for the first
update of a solve, which also has the sample from iteration 0), and it gains
one sample every 25 iterations for as long as no update is triggered.

Note that if the :ref:`linear system <linear_solver>` is being solved using a
direct method, then every update requires a new factorization of the
perturbed matrix, so is somewhat expensive for larger problems and should be
done sparingly. Also, since changing the :code:`scale` or the per-row
multipliers changes the operator we are using in DR splitting, every update
also resets the :ref:`Anderson acceleration <acceleration>`, whichever linear
solver is in use. The reset comes after the safeguard has judged the
iteration's accelerated step, so an update never keeps a step without that
test. After a reset the acceleration has to fill its memory again
before it produces a step: the first call after the reset only records the
iterate, and the first step comes :code:`acceleration_lookback` calls later,
with one call every :code:`acceleration_interval` iterations. With the default
settings that is 55 iterations without an accelerated step after each update,
and updates can be as close as 100 iterations apart.

Every update also factorizes :math:`K` again (with a direct linear solver)
and solves for :math:`g` again with the new :math:`R` (see
:ref:`g_refinement`). If either fails, which a working linear solver can do
only at the limit of what it can do with the new :math:`R` (conjugate
gradients on a badly scaled problem, for instance), the update is rolled back:
SCS goes back to the previous :code:`scale` and per-row multipliers, keeps the
acceleration's memory and continues, prints a :code:`WARNING` line saying what
failed (whether or not :code:`verbose` is on), and the next update can come
100 iterations later at the earliest, as after an update that was kept.

The number of updates made in a solve is returned in :code:`scale_updates` in
the :ref:`info <info>` struct (an update that was rolled back is not counted),
and the final :code:`scale` in :code:`scale`.


.. _per_row_refinement:

Per-row refinement
------------------

This refines the scaling :math:`R`. The iterative refinement of the
linear-system solves is a different thing, see :ref:`iterative_refinement`.

The :code:`scale` parameter above moves the whole :math:`R_y` block together.
With :code:`adaptive_diag_scale` each row :math:`i` carries its own multiplier
:math:`f_i` as well. It starts at one and divides that row's entry of
:math:`\rho_y`, so row :math:`i` behaves as if its scale were
:math:`f_i\ \mathrm{scale}`.

Both :code:`adaptive_scale` and :code:`adaptive_diag_scale` are on by default.
The multipliers are computed inside the procedure of the previous section,
which only runs when :code:`adaptive_scale` is on, so
:code:`adaptive_diag_scale` requires :code:`adaptive_scale`. If
:code:`adaptive_scale` is off then :code:`adaptive_diag_scale` is switched off
as well, without a warning, and :math:`R` stays fixed for the whole solve. If
:code:`adaptive_scale` is on and :code:`adaptive_diag_scale` is off then only
the scalar :code:`scale` is updated.

The multipliers are updated from each row's relative primal residual

.. math::
   \hat r^k_{p,i} = \frac{|(Ax + s - b\tau)_i|}
                         {\max(|(Ax)_i|, |s_i|, |b_i \tau|, \epsilon_{\rm den})},

by the damped multiplicative step

.. math::
   f_i^+ = f_i \left(\hat r^k_{p,i} / g\right)^{1/4},

where :math:`g` is the geometric mean of :math:`\hat r^k_{p,i}` over all
:math:`m` rows. A row whose relative residual is above the geometric mean
therefore gets a larger multiplier (a larger scale for that row), and a row
below it a smaller one. The result is clipped to :math:`[10^{-3}, 10^{3}]`
(the exponent and the range are :code:`DIAG_SCALE_DAMP`,
:code:`DIAG_SCALE_MULT_MIN` and :code:`DIAG_SCALE_MULT_MAX` in
:code:`include/glbopts.h`) and then constrained within each non-polyhedral
cone block to a form the cone projection can absorb. For most cone types that
is a single value, the arithmetic mean of the block's clipped multipliers. For real PSD
blocks it is the richer rank-one family :math:`w_{ij} = \delta_i \delta_j`
(a diagonal congruence :math:`X \to D X D`, which maps the cone to itself),
fitted per block by least squares in log space, with each :math:`\delta_i`
clipped so that every :math:`w_{ij}` stays in the same range. The PSD
projection under such a metric is computed exactly via a congruence sandwich
around the eigendecomposition. This is the dynamic analog of the row half of
Ruiz equilibration, using the residuals the algorithm actually produces rather
than the matrix norms.

The multipliers are updated whenever the scalar :code:`scale` is. They are
also updated on their own, with a new factorization and a reset of the
acceleration exactly as for the scalar, when some multiplier would move by
more than the threshold used for the scalar (a factor of :math:`\sqrt{10}`)
and at least 100 iterations have passed since the last update of either
kind, so that a scalar :code:`scale` sitting at its limit cannot freeze the
diagonal. The move is measured on the multipliers as they would be
installed, after each cone block has been given its form. A single row of a
second-order or PSD block that asks for a large step therefore does not cost a
factorization and a reset when the value its block ends up with has barely
changed. Rows of the zero, nonnegative and box cones each keep their own
multiplier, so for them nothing is averaged away. An update of the multipliers
on their own is counted in :code:`scale_updates` (see :ref:`info`), but the
:code:`scale` printed in the log and returned in the info struct does not
change.

The floor :math:`\epsilon_{\rm den}` in the denominator is :math:`10^{-3}`
(:code:`DEN_FLOOR_FRAC` in :code:`include/glbopts.h`) times the
root-mean-square over all rows of the denominator without the floor,
:math:`\max(|(Ax)_i|, |s_i|, |b_i \tau|)`. It is recomputed from the current
iterate each time, and the rows are taken in the space the iteration runs in
(that is, after :ref:`equilibration <equilibration>` when :code:`normalize` is
on), like :math:`\tilde r^k_p` above. It matters because a row
whose :math:`b_i` is zero divides only by :math:`\max(|(Ax)_i|, |s_i|)`, and
both of those shrink as the iterates converge, so that row's ratio inflates
even when it is converging perfectly well. Without the floor the profile
partly reports which terms a row happens to contain rather than how the row is
converging, and the metric chases that artifact. Rows whose denominators are
of ordinary size are unaffected.
