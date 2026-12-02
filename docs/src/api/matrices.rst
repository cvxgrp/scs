.. _matrices:

Data matrices
=============

* Both matrices :math:`A` and :math:`P` must be in `Compressed Sparse Column (CSC) format <https://people.sc.fsu.edu/~jburkardt/data/cc/cc.html>`_ using zero-based indexing.  

* The row indices within a column need not be sorted, and a row may appear
  more than once in a column: repeated entries are summed, which is what they
  mean in CSC format (SciPy treats them the same way). SCS sorts each column of
  its own copy of :math:`A` and :math:`P` and sums the repeats there; your
  matrices are not modified.

* The order of the rows of :math:`A` must be in the order that the cones appear in the :ref:`cones table <cones>`.  

* The rows of :math:`A` corresponding to semidefinite cones (as well as the rows of :math:`b`) must be handled carefully, as described in :ref:`sdcone`.

* The matrix :math:`P` must be symmetric positive semidefinite and only the **upper triangular** part of :math:`P` should be passed in.

* If :math:`P = 0` for your problem then you can set the :code:`P` entry to NULL in the :ref:`ScsData` struct. :math:`A` must always be non-NULL.

See the :ref:`ScsMatrix struct <ScsMatrix>` for the concrete implementation in
the C api.

