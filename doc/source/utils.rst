.. _utils:

ChIMES Calculator Utilities
========================================


The PES Generator
*****************



Input
^^^^^^^^^

A utility for generating ChIMES potential energy surface scans for *n*-body clusters is available in ``utils/pes_generator``. To use this utility, create a file name ``config.py`` in the desired working directory, structured as follows:

.. code-block:: python

    CHMS_REPO  = "/path/to/your/chimes_calculator/repository/"
    
    PARAM_FILE = "/path/to/your/chimes_calculator/repository/serial_interface/tests/force_fields/test_params.CHON.txt"
    
    PAIRTYPES  = [0,    3,    5   ] # Pair type index for scans, i.e. number after "PAIRTYPE PARAMS:" in parameter file
    PAIRSTART  = [1.0,  1.0,  1.0 ] # Smallest distance for scan
    PAIRSTOP   = [4.0,  4.0,  4.0 ] # Largest distance for scan
    PAIRSTEP   = [0.01, 0.01, 0.01] # Step size for scan
    
    TRIPTYPES  = [1,    4   ] # Triplet type index for scans, i.e. number after "TRIPLETTYPE PARAMS:" in parameter file
    TRIPSTART  = [1.0,  1.0 ] # Smallest distance for scan
    TRIPSTOP   = [4.0,  4.0 ] # Largest distance for scan
    TRIPSTEP   = [0.10, 0.10] # Step size for scan
    
    
Variables ``CHMS_REPO`` and ``PARAM_FILE`` specify the ``chimes_calculator`` repository location, and path to the ChIMES parameter of file. Note that paths should be provided in their absolute form. Following these variables, three sets of options are provided. Focusing on options beginning with ``PAIR``, one must provide the following: 

* A list of pair type indices for which scans should be generated

    * Indices should correspond to values following ``PAIRTYPE PARAMS:`` in the target parameter file
    
* A list of the minimum pair distance for each pair type to consider during the scan
* A list of the maximum pair distance for each pair type to consider during the scan
* A scan step size

Note that the bounds of pair-distances must be within the defined range of potential i.e the inner and outer cutoffs specified in the params.txt file. The stepsize for 3-body scans should not be too small as that would lead to long computation times. A reasonable step size should be chosen to ensure the PES scan is completed in practical time.

All input and output distances are in Angstroms, and all energies are provided in kcal/mol. Additionally, note that the penalty function will be included in scan results unless ``PAIRSTART`` is greater than the sum of the pair interaction inner cutoff and the penalty kick-in distance, or if the user has set ``PAIR CHEBYSHEV PENALTY SCALING:`` to zero in the parameter file. Similar variables must be set to specify desired 3-body scans. Note that empty lists can be provided if no scan is desired.




Output
^^^^^^^^^

All *n*-body scans will produce output scan files named like ``chimes_scan_<n>b.type_<index>.dat``, where <n> is the bodiedness, and <index> is the ``PAIRTYPES``or ``TRIPTYPES`` index. Many-body scans will produce additional files named like ``chimes_scan_2+3b.type_<index>.dat`` , which include contributions from lower-bodied interactions as well. 

The first line in each output file provides a comment (prepended by a ``#``) starting and stopping distances followed by the scan step size. Following, each line provides the *ij* (and if appropriate, *ik*, *il*, *jk*, *jl*, and *kl* distances, respectively) and the corresponding cluster energy. For example, consider the ``test_params.CHON.txt`` parameter file provided in ``serial_interface/tests/force_fields/``, which contains the following 3-body interaction:

.. code-block:: text

    TRIPLETTYPE PARAMS:
       INDEX: 5 ATOMS: C H O
       PAIRS: CH CO HO UNIQUE: 54 TOTAL: 54
         index  |  powers  |  equiv index  |  param index  |       parameter       
       ----------------------------------------------------------------------------
          0       0  1  1         0               0        6.500656496400314
          1       0  1  2         1               1        3.7493801790331345
          2       0  1  3         2               2        0.0
          3       0  2  1         3               3        -4.7147262741975711
          4       0  2  2         4               4        -2.0557295465375991
          5       0  2  3         5               5        -1.1723283559758126

In the above example, ``TRIPTYPES`` is 5, corresponding to i, j, and k atoms of type C, H, and O, respectively. Thus, lines in the corresponding resulting 3-body scan file would give the *ij* (C-H), *ik* (C-O), and *jk* (H-O) distances, followed by the corresponding cluster energy.

Visualizing
^^^^^^^^^^^

Two-body scans can be immediately be plotted by most software (e.g. matplotlib, xmgrace, etc.), however additional considerations are needed to plot the > 3 dimensional 3- and/or 4-body scans. Three body scans can visualized in slices. An additional utility is provided in  utils/pes_generator (i.e. ``gnuplotify``), which can be used to extract these slices in a gnuplot splot-friendly format. To use this script, the user must specify a 3-body scan file and a *ij* distance at which to make the slice. Note that the *ij* distance must be one listed in the 3-body scan file. For the ``test_params.CHON.txt`` and ``config.py`` example above, this can be achieved with:

.. code-block:: bash

    python3.X gnuplotlify.py chimes_scan_2+3b.type_0.dat 2.5
    
This command will produce a file named like ``chimes_scan_2+3b.type_0.dat.gnuplot.2.5`` that can be plotted in gnuplot via:

.. code-block:: bash

     splot 'chimes_scan_2+3b.type_0.dat.gnuplot.2.5' u 1:2:3 w pm3d

.. _tabulation:

Tabulation
*****************

ChIMES-LAMMPS can replace the on-the-fly Chebyshev evaluation of ChIMES interactions with precomputed look-up tables and tensor decompositions, which can substantially speed up simulations. The 2- and 3-body interactions are tabulated on distance grids. The 4-body interaction, whose coefficient tensor makes grid tables of the full energy too large, is accelerated with tensor decompositions (CPD or SVD) that split it into products of low-dimensional factors, and with subgraph reuse, which shares work between quadruplets that have three atoms in common.

Tabulation is enabled when LAMMPS is compiled (see :ref:`tab_build`) and is then requested per interaction in the parameter file, so interactions without tables are still evaluated from their Chebyshev polynomials. The available methods are:

.. list-table::
   :header-rows: 1
   :widths: 12 50 38

   * - Interaction
     - Method
     - Requested by
   * - 2-body
     - Energy and force tables on a 1D distance grid
     - ``TABULATED`` tag on the ``PAIRTYPE PARAMS:`` line
   * - 3-body
     - Energy and force tables on a 3D distance grid, tricubic interpolation
     - ``TABULATED`` tag on the triplet ``INDEX:`` line
   * - 4-body
     - CPD-Poly: canonical polyadic decomposition, factors evaluated from their polynomials
     - ``4B CP DIRECT:`` block
   * - 4-body
     - CPD-Tab: CPD with the factors tabulated on 1D grids, cubic Hermite interpolation
     - ``4B CP TABLES:`` block
   * - 4-body
     - SVD-3|3: singular value decomposition into two 3-distance tables, multilinear interpolation
     - ``4B SVD3X3 TABLES:`` block
   * - 4-body
     - SVD-4|2: singular value decomposition into a 4-distance and a 2-distance table, multilinear interpolation
     - ``4B SVD4X2 TABLES:`` block
   * - 4-body
     - Subgraph reuse (SGR): the triplet-side contraction is computed once per triplet and reused for every fourth atom
     - Compile flag ``-DCHIMES_SUBGRAPH_REUSE``

A speed comparison between a 20-12-0 ChIMES model and the same model with tabulated 2- and 3-body interactions is shown in Figure 1.

.. figure:: tabulation_speed.png
   :align: center
   :width: 60%

   Speed comparison between a 20-12-0 model and the same model running tabulated. Both models have a cutoff of 6 Angstroms for the 2- and 3-body interactions. This test was performed on 216 atoms of cubic diamond crystalline silicon at 800 K and 2.33 g/cc, using one Intel Xeon CPU Max 9480.

.. _tab_build:

Building LAMMPS with tabulation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Tables are only read by a ChIMES-LAMMPS executable compiled with the ``TABULATION`` flag. From ``etc/lmp``, run one of:

.. code-block:: bash

    ./install.sh TABULATION         # 2-/3-body tables and 4-body decompositions
    ./install.sh TABULATION_PROF    # as TABULATION, plus 4-body subgraph reuse
    ./install.sh BOTH               # two executables: TABULATION, and TABULATION with profiling

``TABULATION`` and ``TABULATION_PROF`` produce ``exe/lmp_mpi_chimes``. ``BOTH`` produces ``exe/lmp_mpi_chimes_tabulation`` and ``exe/lmp_mpi_chimes_tabulation_prof`` (profiling report every 10 steps).

These options set the compile flags below. To combine the flags differently, add them to ``CCFLAGS`` in ``etc/lmp/etc/Makefile.mpi_chimes`` (or the makefile for your host, e.g. ``Makefile.mpi_chimes.UT-TACC``) and run ``./install.sh`` without options.

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Flag
     - Effect
   * - ``-DTABULATION``
     - Reads the 2- and 3-body tables and the 4-body decompositions requested in the parameter file.
   * - ``-DCHIMES_SUBGRAPH_REUSE``
     - Enables 4-body subgraph reuse (see :ref:`tab_sgr`).
   * - ``-DCHIMES_PROFILE``
     - Prints a timing breakdown of ``pair_style chimesFF`` by body order (see :ref:`tab_profile`).
   * - ``-DCHIMES_PROFILE_FINE``
     - As ``-DCHIMES_PROFILE``, and also splits each body order into its stages.
   * - ``-DCHIMES_PROFILE_EVERY=N``
     - Profiling report interval in timesteps (default 100).

2- and 3-body tables
^^^^^^^^^^^^^^^^^^^^

**Generating the tables.** The tabulator in ``util/tabulator`` generates 2- and 3-body tables from a ChIMES parameter file. It uses the same ``config.py`` as the PES generator (see above): ``PAIRTYPES``, ``PAIRSTART``, ``PAIRSTOP`` and ``PAIRSTEP`` set the 2-body grids, and ``TRIPTYPES``, ``TRIPSTART``, ``TRIPSTOP`` and ``TRIPSTEP`` the 3-body grids. Each 3-body grid uses the same start, stop and step for all three distances. In the directory that contains ``config.py``, run:

.. code-block:: bash

    python3 /path/to/your/chimes_calculator/repository/util/tabulator/tabulator.py

The table size grows as :math:`(\text{max} - \text{min})/\text{step}` for the 2-body and as its cube for the 3-body interactions, so the 3-body step should not be too small. Steps of about 0.001 Angstrom for the 2-body and 0.05 Angstrom for the 3-body tables work well. At 0.05 Angstrom a 3-body table takes tens of megabytes.

The tables are computed with the ChIMES calculator, so they include the penalty function as the calculator applies it, which is what ChIMES-LAMMPS expects: (1) if penalty parameters are *not* explicitly defined in the parameter file, the calculator's default penalty is included; (2) if penalty parameters are explicitly defined and both the prefactor :math:`A_{p}` and the kick-in distance :math:`d_{p}` are non-zero, the user-defined penalty is included; (3) if penalty parameters are explicitly defined and either :math:`A_{p}` or :math:`d_{p}` is zero, no penalty is included.

**Output.** For each interaction type the tabulator writes ``chimes_scan_<n>b.type_<index>.dat.energy`` and ``chimes_scan_<n>b.type_<index>.dat.force``, where ``<n>`` is the bodiedness and ``<index>`` the ``PAIRTYPES`` or ``TRIPTYPES`` index. The first line of each file gives the number of tabulated points. Each following line gives the *ij* distance (and, for 3-body tables, the *ik* and *jk* distances) followed by the cluster energy or forces. Units match those of the PES generator.

**Using the tables.** Add a ``TABULATED`` tag and the table name (without the ``.energy``/``.force`` extension) to each pair type and triplet type that should use a table. Change, e.g.:

.. code-block:: text

    PAIRTYPE PARAMS: 0 H H

    TRIPLETTYPE PARAMS:
        INDEX: 0 ATOMS: H H H

to:

.. code-block:: text

    PAIRTYPE PARAMS: 0 H H TABULATED chimes_scan_2b.type_0.dat

    TRIPLETTYPE PARAMS:
        INDEX: 0 ATOMS: H H H TABULATED chimes_scan_3b.type_0.dat

.. Note ::

    The name after ``TABULATED`` is appended directly to the directory part of the parameter file path given in ``pair_coeff``, without a separator. With ``pair_coeff * * params.txt``, write ``TABULATED chimes_scan_2b.type_0.dat``. With ``pair_coeff * * ./params.txt`` or a full path, start the name with ``/``, e.g. ``TABULATED /chimes_scan_2b.type_0.dat``.

An example is provided in ``etc/lmp/tests/example-tabulate``.

4-body tensor decompositions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Background.** The 4-body energy of a cluster *ijkl* is a sum over the coefficient tensor of products of six pair functions,

.. math::

    E_{ijkl} = \sum_{abcdef} c_{abcdef}\, G_a(r_{ij})\, G_b(r_{ik})\, G_c(r_{il})\, G_d(r_{jk})\, G_e(r_{jl})\, G_f(r_{kl}),

where :math:`G_n(r) = f_c(r)\, T_n(s(r))` combines the cutoff function and the Chebyshev polynomials. Evaluating this sum directly for every quadruplet dominates the cost of ChIMES models with a 4-body term. The decompositions below factor :math:`c` so that the sum separates into terms that each depend on only a few distances:

* **CPD** writes :math:`c` as a sum of :math:`R` rank-1 terms, :math:`c_{abcdef} \approx \sum_q A^{(1)}_{aq} \cdots A^{(6)}_{fq}`, so that :math:`E_{ijkl} = \sum_q \prod_{m=1}^{6} X_{m,q}(r_m)` with one-dimensional factor functions :math:`X_{m,q}(r) = \sum_n A^{(m)}_{nq} G_n(r)`. CPD-Poly evaluates the factor functions from their polynomials; CPD-Tab interpolates them from 1D tables (cubic Hermite). The tables need little memory and their speed is insensitive to the grid spacing.
* **SVD-3|3** reshapes :math:`c` into a matrix with the triplet distances (*ij*, *ik*, *jk*) as rows and the fourth-atom distances (*il*, *jl*, *kl*) as columns, so that :math:`E_{ijkl} = \sum_p X_p(r_{ij}, r_{ik}, r_{jk})\, Y_p(r_{il}, r_{jl}, r_{kl})`. Both factors are tabulated on 3D grids (multilinear interpolation). The split matches the triplet structure used by subgraph reuse.
* **SVD-4|2** splits the distances as (*ij*, *ik*, *il*, *jk*) | (*jl*, *kl*), with a 4D and a 2D table. Its rank is much smaller than for the 3|3 split, but its tables need considerably more memory, and it cannot use subgraph reuse.

For multi-element models the six pair slots are ordered canonically by pair type; the ``.meta`` files record this mapping. Only one 4-body method is used in a run. If the parameter file has several 4-body blocks, the precedence is ``4B CP DIRECT`` > ``4B CP TABLES`` > ``4B SVD4X2 TABLES`` > ``4B SVD3X3 TABLES``. Quadruplet types without a decomposition in the block used are evaluated from their polynomials.

**Generating CPD files.** ``util/4B_files/CPD_New/chimes_cpd.py`` decomposes every 4-body interaction in a parameter file, chooses the CP rank automatically, writes the factor files and tables, and writes ready-to-run parameter files:

.. code-block:: bash

    python3 /path/to/your/chimes_calculator/repository/util/4B_files/CPD_New/chimes_cpd.py params.txt --4b tables,direct

This writes ``params.4b-cp.txt`` (CPD-Tab) and ``params.4b-cpdirect.txt`` (CPD-Poly) to ``params_cpd/``, with the tables, the factors (``.npz``) and a JSON report in ``params_cpd/params.cptab/``. Useful options:

* ``--4b tables``, ``--4b direct``, or ``--4b tables,direct``: which parameter files to write (the decomposition is done once).
* ``--h4 H`` or ``--density N``: table spacing in Angstrom (default 0.005) or table points per Angstrom; ``--auto-h`` halves the spacing until the tabulated force error is below ``--ftol``.
* ``--tol``, ``--ftol``, ``--ftol-cp``: target relative errors of the coefficient tensor, the tabulated forces and the exact CP forces.
* ``--workers``, ``--threads``, ``--mem``: parallel workers, CPU cores and memory for large tensors.
* ``--dry-run``: print the cutoffs and CP rank estimates without decomposing.
* ``--2b keep`` (default) or ``--2b direct``: keep or drop the 2-body ``TABULATED`` tags. 3-body interactions are left as in the input file.

Run ``chimes_cpd.py --help`` for the full list. Large 4-body tensors (order 5 and above) can take a long time to decompose; the script logs its progress. The scripts need only NumPy.

**Generating SVD tables.** ``util/4B_files/SVD-SGR-3x3.py`` (SVD-3|3) and ``util/4B_files/SVD-4x2.py`` (SVD-4|2) read a ``config.py`` in the working directory, e.g.:

.. code-block:: python

    PARAM_FILE = "params.txt"   # ChIMES parameter file
    QUADTYPES  = [0]            # 4-body type indices to decompose (number after "INDEX:" under QUADRUPLETYPE PARAMS)
    QUADSTART  = [1.55]         # smallest tabulated distance per type (the inner cutoff)
    QUADSTOP   = [5.0]          # largest tabulated distance per type (the 4-body outer cutoff)
    QUADSTEP   = [0.15]         # grid spacing per type
    SVD_TRUNC_TOL = 1.0e-8      # optional: target relative error of the coefficient tensor; or fix the rank with SVD_RANK / SVD_RANKS
    NPROCS = 8                  # optional: worker processes

``util/4B_files/make_config.py``, run in a directory containing ``params.txt``, prints ``QUADTYPES``, ``QUADSTART`` and ``QUADSTOP`` lines read from the parameter file's 4-body cutoffs; check them before use. Then run, in the same directory:

.. code-block:: bash

    python3 /path/to/your/chimes_calculator/repository/util/4B_files/SVD-SGR-3x3.py   # or SVD-4x2.py

Each script writes ``chimes_scan_4b_svd3x3.type_<index>.left.dat``, ``.right.dat`` and ``.meta`` (``svd4x2`` for SVD-4|2) for every 4-body type in ``QUADTYPES``. SVD table memory grows with the cube (3|3) or fourth power (4|2) of the number of grid points per distance and with the rank, so these tables use coarse grids. A spacing of about 0.15 Angstrom (25 points over the 4-body range) works well.

``util/4B_files`` also contains ``Tab_CPD.py``, an earlier ``config.py``-based CPD tabulator, and ``TabNPZ_to_Direct.py``, which converts a CP ``.factors.npz`` file and its ``.meta`` file into a ``4B CP DIRECT`` factor file. ``chimes_cpd.py`` covers both.

**Using the decompositions.** Add one block, before ``ENDFILE``, to a parameter file that keeps its 4-body section unchanged. Each line of a block names a 4-body type index (the number after ``INDEX:`` under ``QUADRUPLETYPE PARAMS``) and its files; file names are relative to the parameter file's directory:

.. code-block:: text

    4B CP DIRECT: 1
    0 chimes_4b_cp_direct.type_0.rank_10.dat

    4B CP TABLES: 1
    0 chimes_4b_cp.type_0.rank_10.slot0.dat chimes_4b_cp.type_0.rank_10.slot1.dat chimes_4b_cp.type_0.rank_10.slot2.dat chimes_4b_cp.type_0.rank_10.slot3.dat chimes_4b_cp.type_0.rank_10.slot4.dat chimes_4b_cp.type_0.rank_10.slot5.dat chimes_4b_cp.type_0.rank_10.meta

    4B SVD3X3 TABLES: 1
    0 chimes_scan_4b_svd3x3.type_0.left.dat chimes_scan_4b_svd3x3.type_0.right.dat chimes_scan_4b_svd3x3.type_0.meta

    4B SVD4X2 TABLES: 1
    0 chimes_scan_4b_svd4x2.type_0.left.dat chimes_scan_4b_svd4x2.type_0.right.dat chimes_scan_4b_svd4x2.type_0.meta

The number after the colon is the number of lines that follow. A ``4B CP TABLES`` line lists the six slot tables in slot order followed by the ``.meta`` file. ``chimes_cpd.py`` writes the CPD blocks itself. Use one 4-body block per run; the 2- and 3-body interactions are usually tabulated as well.

.. _tab_sgr:

Subgraph reuse
^^^^^^^^^^^^^^

For a fixed triplet *ijk*, every quadruplet *ijkl* shares the distances :math:`r_{ij}`, :math:`r_{ik}` and :math:`r_{jk}`. With subgraph reuse, the contraction of the 4-body interaction over these three distances (:math:`B_{ijk}`; for CPD and SVD-3|3, the triplet-side factors) is computed once per triplet and type of the fourth atom, and reused for every fourth atom *l*, which then only adds its :math:`r_{il}`, :math:`r_{jl}` and :math:`r_{kl}` terms.

Subgraph reuse is enabled by compiling with ``-DCHIMES_SUBGRAPH_REUSE`` (``./install.sh TABULATION_PROF``) and applies to the polynomial 4-body interaction, CPD-Poly, CPD-Tab and SVD-3|3; SVD-4|2 quadruplets are evaluated without it. It rearranges the sums without approximation, so results agree with a build without it to round-off. On timesteps on which fingerprints are written (``pair_style chimesFF fingerprint N``), every quadruplet is evaluated directly so that its distances are recorded.

Choosing a 4-body method
^^^^^^^^^^^^^^^^^^^^^^^^

Which method is fastest depends on the 4-body polynomial order and on the hardware:

* At low 4-body order (e.g. 2), most of the gain comes from tabulating the 2- and 3-body interactions and adding subgraph reuse; the 4-body decompositions add little beyond that.
* As the 4-body order increases, the 4-body term dominates the cost and the decompositions pay off. The SVD methods are the fastest at high order; SVD-4|2 is slightly faster than SVD-3|3 at the highest orders, but needs several times more memory.
* The CPD methods are slower than the SVD methods on CPU but need much less memory (1D tables), which makes them attractive where memory or memory bandwidth is limited.

The speedups of all 4-body methods grow with the number of neighbors per atom. Check the accuracy of a decomposition (e.g. energies and forces on a few configurations against the untabulated model) before production use.

.. _tab_profile:

Profiling
^^^^^^^^^

Executables compiled with ``-DCHIMES_PROFILE`` (e.g. ``exe/lmp_mpi_chimes_tabulation_prof`` from ``./install.sh BOTH``) print a timing report of ``pair_style chimesFF`` every ``CHIMES_PROFILE_EVERY`` timesteps. The report splits the time by body order (1-, 2-, 3- and 4-body, many-body neighbor list build, overhead) and lists the number of clusters evaluated, the time per cluster, the share of clusters with non-zero energy and the load imbalance between MPI ranks. With subgraph reuse it also reports the number of triplet groups and the share of quadruplets evaluated through reuse. ``-DCHIMES_PROFILE_FINE`` further splits each body order into its stages (distances, evaluation, force and tally); because it reads the timer once per cluster, it inflates the cost of cheap clusters, and the ``tmr%`` column estimates by how much.

ChIMES Fingerprint Generator
****************************

Input
^^^^^^^^^

The **ChIMES Fingerprint Generator** is a utility for generating on-the-fly *n*-body cluster distribution fingerprints during LAMMPS simulations. These fingerprints provide a compact, quantitative representation of material configurations that can be used for ML-IAM development.

This tool is particularly useful for:

- **Monitoring equilibration and dynamics** – Track changes in structure over time to assess whether a system has reached equilibrium or is sampling new configurations.
- **Automated active learning workflows** – Integrate fingerprints into your ML-IAM loop to flag underrepresented environments or inform uncertainty quantification.
- **Dataset curation and refinement** – Use fingerprints to automatically cluster, select, or discard configurations based on structural similarity.

Ultimately, ChIMES fingerprints support automated decision-making in model training and simulation analysis, improving the robustness and reliability of ML-IAMs.

An example ChIMES fingerprint is shown below:

.. figure:: fingerprint_example.pdf
   :align: center
   :width: 80%

   Sample configuration of liquid carbon at a density of 0.5 g/cm³ and temperature of 1000 K shown in panel (a), alongside the corresponding cluster-graph fingerprints for (b) 2-body, (c) 3-body, and (d) 4-body interactions obtained using a Morse transformation approach.

To enable fingerprint generation, install LAMMPS with the ``FINGERPRINT`` build option:

.. code-block:: bash

    sh install.sh FINGERPRINT

After installation, modify your LAMMPS pair_style chimesFF specification to contain the  ``fingerprint`` keyword and an integer specifying the frequency with which fingerprints are recorded n.

.. code-block:: text

    ##############################################
    ###   Model definition  ###
    ##############################################

    pair_style	chimesFF fingerprint 1

Once your simulation is complete, use the provided post-processing script to organize and clean the generated cluster lists:

.. code-block:: bash

    sh "/path/to/your/chimes_calculator/repository/chimesFF/src/FP/post_process.sh"

With the cleaned cluster lists, you can now generate the cluster-graph fingerprints using the following command:

.. code-block:: bash

    sh "/path/to/your/chimes_calculator/repository/chimesFF/src/FP/histogram [CHIMES PARAMETER FILE]"

This step requires the ``[CHIMES PARAMETER FILE]`` file used to run the ChIMES-LAMMPS simulation to provide the necessary element indexing for fingerprint computation.

Output
^^^^^^^^^

All *n*-body fingerprints will produce output files named like ``<frame_n>-<frame_n>.<n>b_clu-s.hist``, where <n> is the bodiedness.

The first column is the cluster-graph dissimilarity whereas the second column is the dissimilarity frequency.

For citing
^^^^^^^^^^

If you use this software in your work, please cite:

Laubach, Benjamin, and Rebecca Lindsey. Cluster-Graph Fingerprinting: A Framework for Quantitative Analysis of Machine-Learned Interatomic Model Training and Simulation Data (2025). `ChemRxiv <https://chemrxiv.org/engage/chemrxiv/article-details/67f0635bfa469535b9cbed7b>`_

