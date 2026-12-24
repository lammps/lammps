.. index:: pair_style bpm/peri
.. index:: pair_style bpm/peri/omp

pair_style bpm/peri command
===========================

Accelerator Variants: *bpm/peri/omp*

Syntax
""""""

.. code-block:: LAMMPS

   pair_style bpm/peri

Examples
""""""""

.. code-block:: LAMMPS

   pair_style bpm/peri
   pair_coeff * * 1.6863e22 0.0015001
   pair_coeff 1 2 1.6863e22 0.0015001 0.0004

Description
"""""""""""

.. versionadded:: 2Sep2026

Style *bpm/peri* supplies the short-range repulsive contact force
between non-bonded peridynamic nodes for the :doc:`bond_style bpm/peri
<bond_bpm_peri>` model.  It is the BPM-framework equivalent of the
contact term built into the legacy :doc:`peridynamic pair styles
<pair_peri>`.  Bonded pairs are handled entirely by the bond style and
are excluded here through the 1-2 :doc:`special_bonds <special_bonds>`
weight; this pair style therefore acts only between nodes that are *not*
bonded (for example new contacts that form after fracture or large
deformation).

For a pair of non-bonded nodes closer than the contact onset distance
:math:`d` the force has magnitude

.. math::

   F = 15\, k\, V_i V_j\, \frac{r - d}{\delta}

where *k* is the contact stiffness, :math:`\delta` the horizon,
:math:`r` the current distance, and :math:`V_i` and :math:`V_j` the
nodal volumes of the two nodes (read from the per-atom *vfrac* property
declared for the bond style).  The factor 15 follows the EMU Theory
Manual convention used by the legacy peridynamic styles.
The force is a true force, consistent with the mass being the true
nodal mass, and gives the same acceleration as the contact term of the
legacy styles, which is a force per unit volume.

By default the contact onset distance is :math:`d = 0.9\, l_c`, where
:math:`l_c` is the spacing of the :doc:`lattice <lattice>` defined at
the first run.  Since this is less than one lattice spacing,
nodes at their reference distance do not repel each other, for example
the nodes of a broken bond or the two faces of a crack that was made by
leaving out bonds.  A different onset distance can be given for each
pair of atom types as an optional last :doc:`pair_coeff <pair_coeff>`
argument, for example a larger value between two separate bodies.  The
onset distance must not exceed the horizon.

.. note::

   The legacy :doc:`peridynamic pair styles <pair_peri>` use a
   different onset distance for each pair of nodes,
   :math:`\min(0.9\, |\mathbf{x}_{0,i} - \mathbf{x}_{0,j}|,\; 1.35\,
   l_c)`, computed from the reference positions
   :math:`\mathbf{x}_0` of the two nodes, and they also apply the
   contact force between bonded nodes.  Pair style *bpm/peri* acts only
   between non-bonded nodes and uses one onset distance per pair of atom
   types, so results of the two implementations can differ in
   simulations where strongly compressed material carries the load.

The following coefficients must be defined for each pair of atom types
via the :doc:`pair_coeff <pair_coeff>` command as in the examples above,
or in the restart or data files read by the :doc:`read_restart
<read_restart>` or :doc:`read_data <read_data>` commands:

* *k* (energy/distance/volume\^2 units), contact stiffness
* horizon :math:`\delta` (distance units)
* contact onset distance :math:`d` (distance units) (optional)

Typically *k* and the horizon are set equal to the corresponding
:doc:`bond_coeff <bond_bpm_peri>` values.

----------

.. include:: accel_styles.rst

----------

Mixing, shift, table, tail correction, restart, rRESPA info
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

This pair style does not support mixing.  Coefficients for all I,J pairs
must be specified explicitly.

This pair style does not support the :doc:`pair_modify <pair_modify>`
shift, table, or tail options.

This pair style writes its information to :doc:`binary restart files
<restart>`, so pair_style and pair_coeff commands do not need to be
specified in an input script that reads a restart file.  It also writes
its coefficients to data files written by the :doc:`write_data
<write_data>` command.  The default onset distance is computed from
the lattice defined at the first run and is kept from then on, so a
later :doc:`lattice <lattice>` command does not change it; restart and
data files store this value.

This pair style can only be used via the *pair* keyword of the
:doc:`run_style respa <run_style>` command.  It does not support the
*inner*, *middle*, *outer* keywords.

----------

Restrictions
""""""""""""

This pair style is part of the BPM package.  It is only enabled if
LAMMPS was built with that package.  See the :doc:`Build package
<Build_package>` page for more info.

This pair style requires a per-atom *vfrac* property (a :doc:`fix
property/atom <fix_property_atom>` *d_vfrac* with ghost communication)
and, unless the contact onset distance is given explicitly for all pairs
of atom types, a cubic lattice with equal spacing in *x*, *y*, and *z*.
It is intended to be used together with :doc:`bond_style bpm/peri
<bond_bpm_peri>`. See the :doc:`peridynamics Howto <Howto_peri>`.

Related commands
""""""""""""""""

:doc:`bond_style bpm/peri <bond_bpm_peri>`, :doc:`pair_coeff
<pair_coeff>`, :doc:`Howto peridynamics <Howto_peri>`

Default
"""""""

The default contact onset distance is :math:`0.9\, l_c`.
