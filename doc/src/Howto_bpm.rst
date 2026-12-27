Bonded particle models
======================

The BPM package implements bonded particle models which can be used to
simulate mesoscale solids.  Solids are constructed as a collection of
particles, which each represent a coarse-grained region of space much
larger than the atomistic scale.  Particles within a solid region are
then connected by a network of bonds to model solid elasticity.
There are many names for methods that are based on similar (or
equivalent) capabilities to those in this package, including, but not
limited to, cohesive beam models, bonded DEMs, lattice spring models,
mass spring models, and lattice particle methods.

Unlike traditional bonds in molecular dynamics, the equilibrium bond
length can vary between bonds. Bonds store the reference state.  This
includes setting the equilibrium length equal to the initial distance
between the two particles, but can also include history data such as the
bond orientation for rotational models. This produces a stress-free initial
state. Furthermore, bonds are allowed to break under large strains,
producing fracture. The examples/bpm directory has sample input scripts
for simulations of, e.g., the fragmentation of an impacted plate, the
pouring of extended, elastic bodies, mechanical metamaterials, plastic
deformation, peridynamic models, and wires. See :ref:`(Clemmer2) <howto-Clemmer>`
for more general information on the approach and the LAMMPS implementation.
Example movies illustrating some of these capabilities are found at
https://www.lammps.org/gallery/bpmpackage/.

----------

Bonds can be created using a :doc:`read data <read_data>` or
:doc:`create bonds <create_bonds>` command. Alternatively, a
:doc:`molecule <molecule>` template with bonds can be used with
:doc:`fix deposit <fix_deposit>` or :doc:`fix pour <fix_pour>` to create
solid grains.

In this implementation, bonds store their reference state and set any
other history data when they are first computed in the setup of the first
simulation run. Data is then preserved across run commands and is written
to :doc:`binary restart files <restart>` such that restarting the system
will not reset the reference state of a bond. Bonds that are created midway
into a run, such as those created by pouring grains using :doc:`fix pour
<fix_pour>`, are initialized on that timestep.

----------

There are five bond styles included in the BPM package. The
first bond style, :doc:`bond bpm/spring <bond_bpm_spring>`, only applies
pairwise, central body forces. Point particles must have :doc:`bond atom
style <atom_style>` and may be thought of as nodes in a spring
network. An optional multibody term can be used to adjust the network's
Poisson's ratio. The :doc:`bpm/spring/plastic <bond_bpm_spring_plastic>`
bond style is similar except it adds a plastic yield strain.
Alternatively, the third bond style, :doc:`bond bpm/rotational
<bond_bpm_rotational>`, resolves tangential forces and torques arising
with the shearing, bending, and twisting of the bond due to rotation or
displacement of particles.  Particles are similar to those used in the
:doc:`granular package <Howto_granular>`, :doc:`atom style sphere
<atom_style>`. However, they must also track the current orientation of
particles and store bonds, and therefore use a :doc:`bpm/sphere atom
style <atom_style>`.  This also requires a unique integrator :doc:`fix
nve/bpm/sphere <fix_nve_bpm_sphere>` which numerically integrates
orientation similar to :doc:`fix nve/asphere <fix_nve_asphere>`.
The :doc:`bond bpm/peri <bond_bpm_peri>` style implements the
peridynamic models of the :doc:`PERI package <pair_peri>` as a bond
style (see the :doc:`Howto peri <Howto_peri>` page), and the
:doc:`bond bpm/zero <bond_bpm_zero>` style stores the reference state
and can break bonds, but computes no bond forces.

In addition to bond styles, the pair style :doc:`pair bpm/spring
<pair_bpm_spring>` accompanies the bpm/spring bond style.  By default,
this pair style is simply a hookean repulsion with similar velocity
damping as its sister bond style, but optional arguments can be used to
modify the force.  The pair style :doc:`pair bpm/peri <pair_bpm_peri>`
provides the short-range contact forces between non-bonded nodes for
the bpm/peri bond style.

----------

Bond data can be output using a combination of standard LAMMPS commands.
A list of IDs for bonded atoms can be generated using the
:doc:`compute property/local <compute_property_local>` command.
Various properties of bonds can be computed using the
:doc:`compute bond/local <compute_bond_local>` command. This
command allows one to access data saved to the bond's history,
such as the reference length of the bond. More information on
bond history data can be found on the documentation pages for the specific
BPM bond styles. Finally, this data can be output using a :doc:`dump local <dump>`
command. As one may output many columns from the same compute, the
:doc:`dump modify <dump_modify>` *colname* option may be used to provide
more helpful column names. An example of this procedure is found in
``examples/bpm/pour/``. External software, such as OVITO, can read these dump
files to render bond data.

.. versionadded:: 4Jul2026

The :doc:`compute bond/local <compute_bond_local>` property can also be
visualized using :doc:`dump image <dump_image>` to color bonds by
property using a color map.  The ``examples/GRAPHICS/in.bpm-fracture``
example file shows how such a visualization can be constructed.

 .. image:: img/bpm-fracture.png

----------

.. versionadded:: TBD

The history data of each BPM bond, such as its reference state (see
above), is usually set from the initial configuration.  It is saved in
:doc:`binary restart files <restart>`, but not in :doc:`data files
<write_data>`.  The *write/history* and *read/history* keywords,
available for all BPM bond styles, provide another way to save this data
to a text file and restore it later.  This is useful to restore the bond
history after reading a :doc:`data file <read_data>`, to start a
simulation from a reference state generated by a previous run, such as a
pre-strained or relaxed state, or to analyze the history data with other
software.

The *write/history* keyword takes the ID of an internal fix and an
interval *N*, e.g. ``write/history myfix 1000``.  Every *N* timesteps,
the IDs of the two atoms in each bond followed by the history values of
the bond are transferred to the internal fix *myfix*.  This is done
after the forces and the bond history of that timestep are computed.
The internal fix is created by the bond_style command, so it can be used
right away, e.g. to write the data to a file with the :doc:`dump local
<dump>` command:

.. code-block:: LAMMPS

   bond_style bpm/spring write/history myfix 1000
   dump 1 all local 1000 bond.*.ref f_myfix[*]
   dump_modify 1 format float %.17g

Here ``f_myfix[*]`` outputs all columns of the internal fix and the ``*``
in the file name writes a separate file for each dump step.  The data of
the internal fix can also be used for other output or analysis, the same
as any other local data, see the :doc:`Howto output <Howto_output>`
page.

The data is only transferred on timesteps that are a multiple of *N*.
To save the bond history together with a :doc:`data file <write_data>`,
the timestep of the :doc:`write_data <write_data>` command must
therefore be a multiple of *N*.  The history can then be written with a
:doc:`run 0 <run>` command, e.g.:

.. code-block:: LAMMPS

   bond_style bpm/spring write/history myfix 1
   # ... define the system and run ...
   write_data system.data
   dump 1 all local 1 bond.*.ref f_myfix[*]
   dump_modify 1 format float %.17g
   run 0
   undump 1

.. warning::

   A history file that is to be read with *read/history* should be written
   with full precision, i.e. with the :doc:`dump_modify <dump_modify>`
   setting *format float %.17g* as in the example above.  By default,
   :doc:`dump local <dump>` writes all values of a fix, including the
   atom IDs, with only 6 significant digits.  Atom IDs of 1000000 and
   larger are then written as e.g. ``1e+06`` and cannot be read back,
   and the rounded reference states create forces between the atoms
   when the history is restored, so that the restored system is
   different from the one that was saved.

The *read/history* keyword takes the name of a file, e.g.
``read/history bond.1000.ref``.  The file is read, and its history
values are assigned to the bonds, during the setup of the first run, so
the file must exist when the bond style is defined, but the bonds may be
created later.  The history values replace those that would otherwise be
computed from the initial configuration, and also those read from a
restart file.  The history file has these requirements:

* It should be written with full precision, see the warning above.
* It must contain the standard :doc:`dump local <dump>` header: the
  ``ITEM: NUMBER OF ENTRIES`` and ``ITEM: ENTRIES`` lines are used to
  locate the bond data, so the :doc:`dump_modify <dump_modify>` setting
  *header no* must not be used.
* Only the first snapshot in the file is read.  A dump file with a
  ``*`` in its name, as in the example above, contains exactly one
  snapshot.
* It must contain one line for each bond of the bond style: the IDs of
  the two atoms in the bond followed by the history values in the order
  listed in the table below.

----------

For example, the history file of :doc:`bond bpm/spring
<bond_bpm_spring>`, which stores a single history value (the reference
length :math:`r_0`), looks like this:

.. code-block:: none

   ITEM: TIMESTEP
   1000
   ITEM: NUMBER OF ENTRIES
   6
   ITEM: BOX BOUNDS pp pp pp
   0.0000000000000000e+00 1.0000000000000000e+01
   0.0000000000000000e+00 1.0000000000000000e+01
   0.0000000000000000e+00 1.0000000000000000e+01
   ITEM: ENTRIES f_myfix[1] f_myfix[2] f_myfix[3]
   1 2 1.0024999999999999
   2 3 0.99809999999999999
   3 4 1.0004
   4 5 0.99719999999999998
   5 6 1.0013000000000001
   6 1 1.0008999999999999

The first two columns are the IDs of the two atoms in the bond and the
third column is the reference length :math:`r_0`.  Only the two
``ENTRIES`` lines and the data lines after ``ITEM: ENTRIES`` are used;
all other lines are ignored.

----------

The columns following the two atom IDs correspond to the internal bond
history in the exact order it is stored by each bond style.  The table
below lists this order so that a history file can be constructed
correctly.  Column 1 and column 2 are always the IDs of the two
atoms in the bond; columns 3 and beyond are the bond history:

+--------------------------------------------------------------------+-------+-------+-------------+----------------------------+----------------------------------------+-----------------------+----------------+----------------+--------------+
| Bond style                                                         | Col 1 | Col 2 | Col 3       | Col 4                      | Col 5                                  | Col 6                 | Col 7          | Col 8          | Col 9        |
+====================================================================+=======+=======+=============+============================+========================================+=======================+================+================+==============+
| :doc:`bpm/spring <bond_bpm_spring>`                                | id1   | id2   | :math:`r_0` |                            |                                        |                       |                |                |              |
+--------------------------------------------------------------------+-------+-------+-------------+----------------------------+----------------------------------------+-----------------------+----------------+----------------+--------------+
| :doc:`bpm/spring/plastic <bond_bpm_spring_plastic>`                | id1   | id2   | :math:`r_0` | :math:`e_p`                |                                        |                       |                |                |              |
+--------------------------------------------------------------------+-------+-------+-------------+----------------------------+----------------------------------------+-----------------------+----------------+----------------+--------------+
| :doc:`bpm/zero <bond_bpm_zero>`                                    | id1   | id2   | :math:`r_0` |                            |                                        |                       |                |                |              |
+--------------------------------------------------------------------+-------+-------+-------------+----------------------------+----------------------------------------+-----------------------+----------------+----------------+--------------+
| :doc:`bpm/rotational <bond_bpm_rotational>` (*damping derivative*) | id1   | id2   | :math:`r_0` | :math:`\hat{n}_{0,x}`      | :math:`\hat{n}_{0,y}`                  | :math:`\hat{n}_{0,z}` | :math:`\gamma` | :math:`\theta` | :math:`\psi` |
+--------------------------------------------------------------------+-------+-------+-------------+----------------------------+----------------------------------------+-----------------------+----------------+----------------+--------------+
| :doc:`bpm/rotational <bond_bpm_rotational>` (*damping dem*)        | id1   | id2   | :math:`r_0` | :math:`\hat{n}_{0,x}`      | :math:`\hat{n}_{0,y}`                  | :math:`\hat{n}_{0,z}` |                |                |              |
+--------------------------------------------------------------------+-------+-------+-------------+----------------------------+----------------------------------------+-----------------------+----------------+----------------+--------------+
| :doc:`bpm/peri <bond_bpm_peri>` (*pmb*, *lps*)                     | id1   | id2   | :math:`r_0` |                            |                                        |                       |                |                |              |
+--------------------------------------------------------------------+-------+-------+-------------+----------------------------+----------------------------------------+-----------------------+----------------+----------------+--------------+
| :doc:`bpm/peri <bond_bpm_peri>` (*eps*)                            | id1   | id2   | :math:`r_0` | :math:`e^{\mathrm{dev}}_p` |                                        |                       |                |                |              |
+--------------------------------------------------------------------+-------+-------+-------------+----------------------------+----------------------------------------+-----------------------+----------------+----------------+--------------+
| :doc:`bpm/peri <bond_bpm_peri>` (*ves*)                            | id1   | id2   | :math:`r_0` | :math:`e^{\mathrm{dev}}`   | :math:`e^{\mathrm{dev}}_\mathrm{back}` |                       |                |                |              |
+--------------------------------------------------------------------+-------+-------+-------------+----------------------------+----------------------------------------+-----------------------+----------------+----------------+--------------+

where the history variables are

* :math:`r_0` --- the reference (initial) bond length
* :math:`\hat{n}_{0,x}, \hat{n}_{0,y}, \hat{n}_{0,z}` --- components of the
  initial unit bond vector (stored pointing from the lower to the higher
  atom ID)
* :math:`\gamma, \theta, \psi` --- the previous-step shear, bending, and
  twisting angles, stored only for *damping derivative* and used to form
  the rate-dependent damping
* :math:`e_p` --- the accumulated plastic strain, so that the bond's
  current equilibrium length is :math:`(1 + e_p) r_0`
* :math:`e^{\mathrm{dev}}_p` --- the accumulated plastic deviatoric
  extension (*eps* model)
* :math:`e^{\mathrm{dev}}` and :math:`e^{\mathrm{dev}}_\mathrm{back}` ---
  the deviatoric extension and its back-extension used by the *ves*
  viscoelastic recurrence

For :doc:`bond bpm/rotational <bond_bpm_rotational>`, the number of
history values, and therefore the number of columns in the history file,
depends on the *damping* setting.  For :doc:`bond bpm/peri
<bond_bpm_peri>`, the history file always has three history values per
bond (five columns), independent of the models used in the
:doc:`bond_coeff <bond_coeff>` commands.  Values that are not used by
the model of a bond are written as 0.0 and ignored when the file is
read.

----------

As bonds can potentially be broken between neighbor list builds, BPM bond
styles may place restrictions on the :doc:`special_bonds <special_bonds>` command. There are three possible scenarios which determine how pair
interactions between bonded particles and special bond weights work.

The first option is the simplest. If bonds cannot break, then one can use any
special bond settings to control pair forces. Namely, this is accomplished by
setting the *break* keyword to *no*. Note that a zero coul weight for 1-2 bonds
can be used to exclude bonded atoms from the neighbor list builds

   .. code-block:: LAMMPS

      special_bonds lj 0 1 1 coul 0 1 1

This can be useful for post-processing, or to determine pair interaction
properties between distinct bonded particles.

If bonds can break, the second scenario is if pair forces are overlaid
on top of bond forces such that atoms can simultaneously exchange both types
of forces. This is accomplished by setting the *overlay/pair* keyword present
in all bpm bond styles to *yes*. This case requires the following special
bond settings

   .. code-block:: LAMMPS

      special_bonds lj/coul 1 1 1

Note that this scenario does not update special bond lists when bonds break,
hence why fractional weights are not allowed. Whether or not two particles
are bonded has no bearing on pair forces.

In the third scenario, bonds can break but pair forces are disabled between
bonded particles. This is the default behavior of BPM bond styles. Unlike
:doc:`bond quartic <bond_quartic>`, pair forces are not removed by subtracting
pair forces during the bond computation, but rather by dynamically updating the
1-2 special bond list. To do this, LAMMPS requires :doc:`newton <newton>` bond
off such that all processors containing an atom know when a bond breaks.
Additionally, one must use the following special bond settings

   .. code-block:: LAMMPS

      special_bonds lj 0 1 1 coul 1 1 1

These settings accomplish two goals. First, they turn off 1-3 and 1-4
special bond lists, which are not currently supported for breakable BPMs.
As BPMs often have dense bond networks, generating/updating 1-3 and 1-4
special bond lists can be expensive. By setting the lj weight for 1-2
bonds to zero, this turns off pairwise interactions.  Even though there
are no charges in BPM models, setting a nonzero coul weight for 1-2 bonds
ensures all bonded neighbors are still included in the neighbor list
in case bonds break between neighbor list builds.

To monitor the fracture of bonds in the system, all BPM bond styles
have the ability to record instances of bond breakage to output using
the :doc:`dump local <dump>` command. Since one may frequently output
a list of broken bonds and the time they broke, the
:doc:`dump modify <dump_modify>` option *header no* may be useful to
avoid repeatedly printing the header of the dump file. An example of
this procedure is found in /examples/bpm/impact/. Additionally,
one can use :doc:`compute nbond/atom <compute_nbond_atom>` to tally the
current number of bonds per atom.

See the :doc:`Howto <Howto_broken_bonds>` page on broken bonds for
more information.

----------

While LAMMPS has many utilities to create and delete bonds, *only*
the following are currently compatible with BPM bond styles:

* :doc:`create_bonds <create_bonds>`
* :doc:`delete_bonds <delete_bonds>`
* :doc:`fix bond/create <fix_bond_create>`
* :doc:`fix bond/break <fix_bond_break>`
* :doc:`fix bond/swap <fix_bond_swap>`

.. note::

   The :doc:`create_bonds <create_bonds>` command requires certain
   :doc:`special_bonds <special_bonds>` settings.  To subtract pair
   interactions, one will need to switch between different *special_bonds*
   settings in the input script. An example is found in
   ``examples/bpm/impact``.

----------

.. _howto-Clemmer:

**(Clemmer2)** Clemmer, Monti, Lechman, Soft Matter, 20, 1702 (2024).
