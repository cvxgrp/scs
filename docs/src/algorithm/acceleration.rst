.. _acceleration:

Acceleration
============

SCS includes Anderson acceleration (AA), which can be used to speed up
convergence. AA is a quasi-Newton method for the acceleration of fixed point
iterations and can dramatically speed up convergence in practice, especially if
higher accuracy solutions are desired. However, it can also cause severe
instability of the solver and so should be used with caution. It is an open
research question how to best implement AA in practice to ensure good
performance across all problems and we welcome any :ref:`contributions
<contributing>` in that direction!


Mathematical details
--------------------

The discussion here is taken from section 2 of our `paper
<https://web.stanford.edu/~boyd/papers/nonexp_global_aa1.html>`__.
Consider the problem of finding a fixed point of the function :math:`f:
\mathbf{R}^n \rightarrow \mathbf{R}^n`, i.e.,

.. math::
  \text{Find } x \in \mathbf{R}^n \text{ such that } x = f(x).

In our case :math:`f` corresponds to one step of :ref:`Douglas-Rachford
splitting <algorithm>` and the iterate is the :math:`w^k` vector, which
converges to a fixed point of the DR operator. At a high level AA, from initial
point :math:`x_0` and max memory :math:`m` (corresponding to the
:code:`acceleration_lookback` setting), works as follows:

.. math::
  \begin{array}{l}
  \text{For } k=0, 1, \dots \\
  \quad \text{Set } m_k=\min\{m, k\} \\
  \quad \text{Select weights } \alpha_j^k \text{ based on the last } m_k \text{
    iterations satisfying } \sum_{j=0}^{m_k}\alpha_j^k=1 \\
  \quad \text{Set } x^{k+1}=\sum_{j=0}^{m_k}\alpha_j^kf(x^{k-m_k+j})
  \end{array}

In other words, AA produces an iterate that is the linear combination of the
last :math:`m_k + 1` outputs of the map.  Thus, the main challenge is in
choosing the weights :math:`\alpha \in \mathbf{R}^{m_k+1}`. There are two ways
to choose them, corresponding to type-I and type-II AA (named for the type-I and
type-II Broyden updates). We shall present type-II first.

Type-II AA
""""""""""

Define the residual :math:`g: \mathbf{R}^n \rightarrow \mathbf{R}^n` of
:math:`f` to be :math:`g(x) = x - f(x)`. Note that any fixed point
:math:`x^\star` satisfies :math:`g(x^\star) = 0`.
In type-II AA the weights are selected by solving a small least squares problem.

.. math::
  \begin{array}{ll}
  \mbox{minimize} & \|\sum_{j=0}^{m_k}\alpha_j g(x^{k-m_k+j})\|_2^2\\
  \mbox{subject to} & \sum_{j=0}^{m_k}\alpha_j=1,
  \end{array}

More explicitly, we can reformulate the above as follows:

.. math::
  \begin{array}{ll}
  \mbox{minimize} & \|g_k-Y_k\gamma\|_2,
  \end{array}

with variable :math:`\gamma=(\gamma_0,\dots,\gamma_{m_k-1}) \in
\mathbf{R}^{m_k}`. Here :math:`g_i=g(x^i)`,
:math:`Y_k=[y_{k-m_k}~\dots~y_{k-1}]` with :math:`y_i=g_{i+1}-g_i` for each
:math:`i`, and :math:`\alpha` and :math:`\gamma` are related by
:math:`\alpha_0=\gamma_0`, :math:`\alpha_i=\gamma_i-\gamma_{i-1}` for
:math:`1\leq i\leq m_k-1` and :math:`\alpha_{m_k}=1-\gamma_{m_k-1}`.

Assuming that :math:`Y_k` is full column rank, the solution
:math:`\gamma^k` to the above is given by :math:`\gamma^k=(Y_k^\top
Y_k)^{-1}Y_k^\top g_k`, and hence by the relation between :math:`\alpha^k` and
:math:`\gamma^k`, the next iterate of type-II AA can be written as

.. math::
  x^{k+1}&=f(x^k)-\sum_{i=0}^{m_k-1}\gamma_i^k\left(f(x^{k-m_k+i+1})- f(x^{k-m_k+i})\right)\\
  &=x^k-g_k-(S_k-Y_k)\gamma^k\\
  &=x^k-(I+(S_k-Y_k)(Y_k^\top Y_k)^{-1}Y_k^\top )g_k\\
  &=x^k-B_kg_k,

where :math:`S_k=[s_{k-m_k}~\dots~s_{k-1}]`, :math:`s_i=x^{i+1}-x^i` for each
:math:`i`, and

.. math::
   B_k=I+(S_k-Y_k)(Y_k^\top Y_k)^{-1}Y_k^\top

Observe that :math:`B_k` minimizes :math:`\|B_k-I\|_F` subject to
the inverse multi-secant condition :math:`B_kY_k=S_k`, and hence can be regarded
as an approximate inverse Jacobian of :math:`g`. The update of :math:`x^k` can
then be considered as a quasi-Newton-type update, with :math:`B_k` being
a generalized second (or type-II) Broyden's update of :math:`I` satisfying
the inverse multi-secant condition.

Type-I AA
"""""""""

In the same spirit, we define type-I AA, in which we find an approximate
Jacobian of :math:`g` minimizing :math:`\|H_k-I\|_F` subject to the multi-secant
condition :math:`H_kS_k=Y_k`. Assuming that :math:`S_k` is full column rank, we
obtain (by symmetry) that

.. math::
  H_k=I+(Y_k-S_k)(S_k^\top S_k)^{-1}S_k^\top

and the update scheme is defined as

.. math::
  x^{k+1}=x^k-H_k^{-1}g_k

assuming :math:`H_k` to be invertible. A direct application of the Woodbury
matrix identity shows that

.. math::
  H_k^{-1}=I+(S_k-Y_k)(S_k^\top Y_k)^{-1}S_k^\top

where again we have assumed that :math:`S_k^\top Y_k` is invertible.  Notice
that this explicit formula of :math:`H_k^{-1}` is preferred in that the most
costly step, inversion, is implemented only on a small :math:`m_k\times m_k`
matrix.

In SCS
------

In SCS both types of acceleration are available, and type-I is the default;
the defaults of the other AA settings were chosen for it (see
:ref:`aa_defaults`).  If you wish to use AA then set
the :code:`acceleration_lookback` setting to a positive value (10 works well for
many problems and is the default). This setting corresponds to :math:`m`, the
maximum number of SCS iterates that AA will use to extrapolate to the new point.
Set :code:`acceleration_lookback` to :code:`0` to disable AA entirely.

To select type-II acceleration set :code:`acceleration_type_1` to :code:`0`
(the default :code:`1` selects type-I). The defaults of
:code:`acceleration_regularization` and :code:`acceleration_relaxation` were
chosen for type-I (see :ref:`aa_defaults`) and were not measured with
type-II. With type-II, also set :code:`acceleration_regularization` to a small
value such as :code:`1e-12`: with SCS's safeguard, type-II at :code:`1e-12`
and :code:`1e-10` (relaxation :code:`1.0`) passed the HUESTIS check described
under `Safeguarding`_, and at :code:`1e-8` and :code:`1e-6` it did not.

The setting :code:`acceleration_interval` controls how frequently AA is applied.
If :code:`acceleration_interval` :math:`=k` for some integer :math:`k \geq 1`
then AA is applied every :math:`k` iterations (AA simply ignores the
intermediate iterations). This has the benefit of making AA :math:`k` times
faster and approximating a :math:`k` times larger memory, as well as improving
numerical stability by 'decorrelating' the data. On the other hand, older
iterates might be stale.  Benchmark sweeps over the netlib LP and
Maros-Meszaros QP collections found 5 to be a robust choice in practice
(intervals near 1 destabilize the least-squares fit, very large intervals
leave acceleration idle), and 5 is the default.

In SCS, unlike the scheme above where :math:`m_k = \min\{m, k\}`, AA does not
produce a step until its memory is full. After a reset of the AA state the
memory has to be filled again, which takes about :code:`acceleration_lookback`
calls, that is :code:`acceleration_lookback` times
:code:`acceleration_interval` iterations (50 to 55 with the default settings),
during which no accelerated step is taken. The AA state is reset
after a rejected step (see below) and whenever the :code:`scale` or the
per-row multipliers are updated, see :ref:`updating_scale`.

The details about how the linear systems are solved and updated are abstracted
away into the AA package. The current implementation uses a rank-revealing
pivoted QR factorization (LAPACK :code:`geqp3`) of the augmented matrix (with
Tikhonov regularization folded in as extra rows), followed by rank truncation
and a few steps of iterative refinement on the :math:`\gamma` solve. This
keeps the update stable as the :math:`S` and :math:`Y` columns become nearly
linearly dependent near convergence. An SVD-based solve would be similarly
rank-revealing but is substantially more expensive per iteration and has not
been benchmarked here.

SCS reports detailed AA solve diagnostics in the :code:`aa_stats` field of the
returned :ref:`info` object. These include solve acceptances, rejection causes,
the rank of the most recent AA solve, the most recent AA weight norm, and the
regularization used in that solve.

Regularization
""""""""""""""

By default we also add regularization to the matrices that are being
inverted in the above expressions, ie, in the type-II update

.. math::
   (Y_k^\top Y_k)^{-1} \text{ becomes } (Y_k^\top Y_k + \epsilon I)^{-1}

for some small :math:`\epsilon > 0`, and similarly for the type-I update

.. math::
   (S_k^\top Y_k)^{-1} \text{ becomes } (S_k^\top Y_k + \epsilon I)^{-1}

which is equivalent to adding regularization to the :math:`S_k^\top S_k` matrix
before using the Woodbury matrix identity.  The regularization ensures the
matrices are invertible and helps stability. In practice type-I tends to require
more regularization than type-II for good performance. The regularization
shrinks the AA update towards the update without AA, since if
:math:`\epsilon\rightarrow\infty` then :math:`\gamma^\star = 0` and the AA step
reduces to :math:`x^{k+1} = f(x^k)`. Note that the regularization can be folded
into the matrices by appending :math:`\sqrt{\epsilon} I` to the bottom of
:math:`S_k` or :math:`Y_k`, which is useful when using a QR or SVD decomposition
to solve the equations.

The setting :code:`acceleration_regularization` controls :math:`\epsilon`: a
positive value is scaled by the norms of the matrices, a negative value is
used as it is (its magnitude), and zero turns the regularization off (see
:ref:`settings`). For type-I a positive value :math:`\lambda` gives
:math:`\epsilon = \lambda \|S_k\|_F \|Y_k\|_F`, and for type-II
:math:`\epsilon = \lambda \|Y_k\|_F^2`. The default is :code:`1`, chosen
for type-I (see :ref:`aa_defaults`). Since :math:`\|S_k^\top Y_k\|_2 \leq
\|S_k\|_F \|Y_k\|_F`, at :code:`1` the shift is at least as large as the
matrix it regularizes, so it shrinks the weights :math:`\gamma` of every step,
most where :math:`S_k^\top Y_k` is nearly singular and the weights would
otherwise be very large. With type-II set a small value such as
:code:`1e-12` (see `In SCS`_ above).

Max :math:`\gamma` norm
"""""""""""""""""""""""
As the algorithm converges to the fixed point the matrices to be inverted
can become ill-conditioned and AA can become unstable. In this case the
:math:`\gamma` vector can become very large. As a simple heuristic we reject
the AA update and reset the AA state whenever :math:`\|\gamma\|_2` is greater
than :code:`max_weight_norm` (eg, something very large like :math:`10^{10}`).


Safeguarding
""""""""""""

We also apply a safeguarding step to the output of the AA step. Explicitly, let
:math:`x^k` be the current iteration and let :math:`x_\mathrm{AA} = x^{k+1}` be
the output of AA. We reject the AA step if

.. math::
  \|x_\mathrm{AA} - f(x_\mathrm{AA}) \|_2 > \zeta \|x^k - f(x^k) \|_2

where :math:`\zeta` is the safeguarding tolerance factor
(:code:`safeguard_factor`) and defaults to 1. In other words we reject the step
if the norm of the residual after the AA step is larger than some amount (eg, if
it increases the residual from the previous iterate).  After rejecting a step we
revert the iterate to :math:`x^k` and reset the AA state.

The safeguard judges each step as soon as the iteration that used it is done,
before anything reads that iteration's iterate. Every 25 iterations SCS
computes its residuals and runs a check: the :ref:`termination <termination>`
tests, the time limit, the :ref:`update of the scale <updating_scale>` and
the tolerances the linear solves read until the next check (the refinement's
and, for the indirect solvers, CG's; see :ref:`linear_solver`).
When the step of a check's iteration is rejected, none of these reads that
iteration: the check runs at the next iteration instead, which never carries
an accelerated step, because the rejection has reset the AA state and the
first AA call after a reset only records the iterate. So a check waits at most
one iteration, whatever :code:`acceleration_interval`,
:code:`acceleration_lookback` and the AA type, and an iterate built from a
rejected step is never tested for convergence, used to update the scale or to
set a solve's tolerance, or returned. For the same reason AA makes no step at
the last iteration (:code:`max_iters`), whose iterate is returned (see
:ref:`exit flags <exit_flags_limit>`). The one decision still made on
an iterate the safeguard has not judged is whether to refine the linear
solves (see :ref:`refinement`), which is decided at the solve itself.

Before SCS 3.4.0 the check ran before the safeguard, and every check is an AA
iteration at the default :code:`acceleration_interval` of 5. A scale update
there could read the iterate of a step the safeguard would then reject; the
update resets AA, so the step was not tested at all and was kept. On HUESTIS
(Maros-Meszaros), which spends thousands of iterations with the scale at its
limit while AA proposes very large steps, that made 71 of 82 runs fail with
QDLDL (eps 1e-4 and 1e-6, 41 initial scales each, 22,600 iterations).

Relaxation
""""""""""

In some works relaxation has been shown to improve performance. Relaxation
replaces the final step of AA by mixing the map inputs and outputs as follows:

.. math::
  x^{k+1} = \beta \sum_{j=0}^{m_k}\alpha_j^k f(x^{k-m_k+j}) + (1-\beta) \sum_{j=0}^{m_k}\alpha_j^k x^{k-m_k+j}

where :math:`\beta` is the :code:`acceleration_relaxation` parameter, and
:math:`\beta=1` recovers vanilla AA. This can be computed using the matrices
defined above using

.. math::
  x^{k+1} = \beta (f(x^k) - (S_k - Y_k) \gamma^k) + (1-\beta) (x^k - S_k \gamma^k)

The default is :math:`\beta = 0.5`, chosen together with the regularization
(see :ref:`aa_defaults`): the new point is half way between the combination
of the map's outputs and the combination of its inputs. A value other than
:code:`1` costs one more vector of the AA dimension and one more product with
:math:`S_k` per step.

.. _aa_defaults:

Choosing the defaults, and changing them
""""""""""""""""""""""""""""""""""""""""

Since SCS 3.4.0 the defaults of :code:`acceleration_regularization` and
:code:`acceleration_relaxation` are :code:`1` and :code:`0.5` (before:
:code:`1e-8` and :code:`1.0`). The other AA settings are unchanged: type-I,
:code:`acceleration_lookback` 10 and :code:`acceleration_interval` 5.

Together the two make AA take shorter steps that the safeguard accepts more
often. They were chosen on 1,296 benchmark units (a problem at :code:`eps`
:code:`1e-4` or :code:`1e-6`): LPs and QPs from Maros-Meszaros, Netlib, MIPLIB
relaxations and others with QDLDL and with CPU CG, SDPLIB and Mittelmann SDPs,
smaller sets, and GPU CG, every status checked independently at 10 times
:code:`eps`. Each setting ran back to back with the previous defaults. "Net"
is the verified solves gained (a unit whose outcome differs at the default
start counts the share of 9 starts it solves), with a 95% interval, and "W"
is the penalized shifted geometric mean of the wall time against the previous
defaults (below 1 is faster):

.. list-table::
   :header-rows: 1

   * - regularization
     - relaxation
     - net [95%]
     - W [95%]
   * - 1e-8
     - 1.0
     - (previous defaults)
     - 1
   * - 1
     - 1.0
     - +3.20 [+0.59, +5.40]
     - 1.026 [0.973, 1.088]
   * - 1
     - 0.5
     - +7.69 [+5.03, +9.47]
     - 0.976 [0.939, 1.016]

A second run of the new defaults gave +8.27 [+5.28, +10.35] and W 0.975
[0.935, 1.017]. Regularization 1 was the best of 1e-2, 1e-1, 1, 10 and 100
(relaxation 1.0), and relaxation 0.5 the best of 0.25, 0.5, 1.0 and 1.5
(regularization 1). On the HUESTIS check (see `Safeguarding`_) the new
defaults fail 0 of 82 runs with QDLDL and 0 of 82 with CPU CG, and the median
run with QDLDL takes 4,800 iterations against 9,400. In single precision they
solve as many of the small problems tested as the previous defaults.

They were then checked on 1,291 further units of the same sets, problems
not used to choose them: +1.56 [-0.38, +3.44] verified solves and W 0.9815
[0.9331, 1.0256]. The solves are within run-to-run noise and the wall-time
interval includes 1: on new problems the new defaults solve about as many
problems as the previous ones in about the same time.

The tradeoff: most of the gain is where the iteration budget is tight (CPU CG
on the QPs and LPs, the GPU problems). On the other sets the solves are level
and some are slower, the smallest problems by about 6% in wall time. AA's own
time per iteration is higher, since the safeguard tests more steps and the
relaxation adds a product per step (W above includes it).

To change them:

* To go back to the behaviour before SCS 3.4.0, set
  :code:`acceleration_regularization` to :code:`1e-8` and
  :code:`acceleration_relaxation` to :code:`1.0`.
* With type-II AA (:code:`acceleration_type_1` set to :code:`0`), set
  :code:`acceleration_regularization` to a small value such as :code:`1e-12`
  (see `In SCS`_).
* To see what AA did in a solve, read :code:`aa_stats` in the returned
  :ref:`info` (accepted steps, rejections by cause, and the regularization and
  weight norm of the last AA solve). The regularization is applied as
  :math:`\epsilon` above: :code:`last_regularization` is :math:`\epsilon`,
  not the setting.


Anderson acceleration API
-------------------------

For completeness, we document the full Anderson acceleration API below.

.. doxygenfile:: aa.h
