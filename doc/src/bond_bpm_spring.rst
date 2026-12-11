.. index:: bond_style bpm/spring

bond_style bpm/spring command
=============================

Syntax
""""""

.. code-block:: LAMMPS

   bond_style bpm/spring keyword value attribute1 attribute2 ...

* optional keyword = *overlay/pair* or *store/local* or *write/history* or *read/history* or *smooth* or *normalize* or *break* or *volume/factor*

  .. parsed-literal::

       *store/local* values = fix_ID N attributes ...
          * fix_ID = ID of associated internal fix to store data
          * N = prepare data for output every this many timesteps
          * attributes = zero or more of the below attributes may be appended

            *id1, id2* = IDs of two atoms in the bond
            *time* = the timestep the bond broke
            *x, y, z* = the center of mass position of the two atoms when the bond broke (distance units)
            *x/ref, y/ref, z/ref* = the initial center of mass position of the two atoms (distance units)

       *write/history* values = fix_ID N
          * fix_ID = ID of associated internal fix to write data
          * N = prepare data for output every this many timesteps

       *read/history* values = filename
          * filename = name of history file to read data from

       *overlay/pair* value = *yes* or *no*
          bonded particles will still interact with pair forces

       *smooth* value = *yes* or *no*
          smooths bond forces near the breaking point

       *normalize* value = *yes* or *no*
          normalizes bond forces by the reference length

       *break* value = *yes* or *no*
          indicates whether bonds break during a run

       *volume/factor* value = *yes* or *no*
          indicates whether forces include the volumetric contribution

Examples
""""""""

.. code-block:: LAMMPS

   bond_style bpm/spring
   bond_coeff 1 1.0 0.05 0.1

   bond_style bpm/spring volume/factor yes
   bond_coeff 1 1.0 0.05 0.1 0.5

   bond_style bpm/spring store/local myfix 1000 time id1 id2
   dump 1 all local 1000 dump.broken f_myfix[1] f_myfix[2] f_myfix[3]
   dump_modify 1 header no

   bond_style bpm/spring write/history myfix 1000 read/history bond.0.ref
   dump 2 all local 1000 bond.*.ref f_myfix[*]
   dump_modify 2 format float %.17g

Description
"""""""""""

.. versionadded:: 4May2022

The *bpm/spring* bond style computes forces based on
deviations from the initial reference state of the two atoms.  The
reference state is stored by each bond when it is first computed in
the setup of a run. Data is then preserved across run commands and is
written to :doc:`binary restart files <restart>` such that restarting
the system will not reset the reference state of a bond.

This bond style only applies central-body forces which conserve the
translational and rotational degrees of freedom of a bonded set of
particles based on a model described by Clemmer and Robbins
:ref:`(Clemmer3) <fragment-Clemmer>`. The force has a magnitude of

.. math::

   F = k (r - r_0) w

where :math:`k` is a stiffness, :math:`r` is the current distance
and :math:`r_0` is the initial distance between the two particles, and
:math:`w` is an optional smoothing factor discussed below. Bonds will
break at a strain of :math:`\epsilon_c`.  This is done by setting
the bond type to 0 such that forces are no longer computed.

An additional damping force is applied to the bonded
particles.  This forces is proportional to the difference in the
normal velocity of particles using a similar construction as
dissipative particle dynamics :ref:`(Groot) <Groot4>`:

.. math::

   F_D = - \gamma w (\hat{r} \bullet \vec{v})

where :math:`\gamma` is the damping strength, :math:`\hat{r}` is the
radial normal vector, and :math:`\vec{v}` is the velocity difference
between the two particles.

The smoothing factor :math:`w` can be added or removed by setting the
*smooth* keyword to *yes* or *no*, respectively. It is constructed such
that forces smoothly go to zero, avoiding discontinuities, as bonds
approach the critical strain

.. math::

   w = 1.0 - \left( \frac{r - r_0}{r_0 \epsilon_c} \right)^8 .

If the *normalize* keyword is set to *yes*, the elastic bond force will be
normalized by :math:`r_0` such that :math:`k` must be given in force units.

By default, pair forces are not calculated between bonded particles.
Pair forces can alternatively be overlaid on top of bond forces by setting
the *overlay/pair* keyword to *yes*. This keyword is only necessary if
bonds can break and requires specific :doc:`special_bonds <special_bonds>`
settings described in the restrictions.  Further details can be found in
the :doc:`how to <Howto_bpm>` page on BPMs.

.. versionadded:: 28Mar2023

If the *break* keyword is set to *no*, LAMMPS assumes bonds should not break
during a simulation run. This will prevent some unnecessary calculation.
The recommended bond communication distance no longer depends on the value of
:math:`\epsilon_c` (which is ignored) but instead corresponds to the typical
heuristic maximum strain used by typical non-bpm bond styles. Similar behavior
to *break no* can also be attained by setting an arbitrarily high value of
:math:`\epsilon_c`. One cannot use *break no* with *smooth yes*.

.. versionadded:: 4Feb2025

The *volume/factor* keyword toggles whether an additional multibody
contribution is added to he force using the formulation in
:ref:`(Clemmer2) <multibody-Clemmer>`,

.. math::

   \alpha_v \left(\left[\frac{V_i + V_j}{V_{0,i} + V_{0,j}}\right]^{1/3} - \frac{r_{ij}}{r_{0,ij}}\right)

where :math:`\alpha_v` is a user specified coefficient and :math:`V_i`
and :math:`V_{0,i}` are estimates of the current and local volume
of atom :math:`i`. These volumes are calculated as the sum of current
or initial bond lengths cubed. In 2D, the volume is replaced with an area
calculated using bond lengths squared and the cube root in the above equation
is accordingly replaced with a square root. This approximation assumes bonds
are evenly distributed on a spherical surface and neglects constant prefactors
which are irrelevant since only the ratio of volumes matters. This term may be
used to adjust the Poisson's ratio. See the simulation in the
``examples/bpm/poissons_ratio`` directory for a demonstration of this effect.

If a bond is broken (or created), :math:`V_{0,i}` is updated by subtracting
(or adding) that bond's contribution.

The following coefficients must be defined for each bond type via the
:doc:`bond_coeff <bond_coeff>` command as in the example above, or in
the data file or restart files read by the :doc:`read_data
<read_data>` or :doc:`read_restart <read_restart>` commands:

* :math:`k`             (force/distance units)
* :math:`\epsilon_c`    (unitless)
* :math:`\gamma`        (force/velocity units)

Additionally, if *volume/factor* is set to *yes*, a fourth coefficient
must be provided:

* :math:`a_v`           (force units)

If the *store/local* keyword is used, an internal fix will track bonds that
break during the simulation. Whenever a bond breaks, data is processed
and transferred to an internal fix labeled *fix_ID*. This allows the
local data to be accessed by other LAMMPS commands. Following this optional
keyword, a list of one or more attributes is specified.  These include the
IDs of the two atoms in the bond. The other attributes for the two atoms
include the timestep during which the bond broke and the current/initial
center of mass position of the two atoms.

Data is continuously accumulated over intervals of *N*
timesteps. At the end of each interval, all of the saved accumulated
data is deleted to make room for new data. Individual datum may
therefore persist anywhere between *1* to *N* timesteps depending on
when they are saved. This data can be accessed using the *fix_ID* and a
:doc:`dump local <dump>` command. To ensure all data is output,
the dump frequency should correspond to the same interval of *N*
timesteps. A dump frequency of an integer multiple of *N* can be used
to regularly output a sample of the accumulated data.

Note that when unbroken bonds are dumped to a file via the
:doc:`dump local <dump>` command, bonds with type 0 (broken bonds)
are not included.
The :doc:`delete_bonds <delete_bonds>` command can also be used to
query the status of broken bonds or permanently delete them, e.g.:

.. code-block:: LAMMPS

   delete_bonds all stats
   delete_bonds all bond 0 remove

----------

.. versionadded:: TBD

If the *write/history* keyword is used, an internal fix will process
and transfer the internal bond history (e.g. :math:`r_0`) to an
internal fix labeled *fix_ID*. This allows the internal bond reference
and history data to be accessed by other LAMMPS commands. In addition
to the bond history the IDs of the two atoms in the bond are also
included. See :doc:`Howto bpm <Howto_bpm>` for the complete list of
included outputs.

If the *read/history* keyword is used, data is read from the file
labeled *filename*. This allows internal bond reference and history data
to be restored to a previous state. The first two columns of the history
file must contain the IDs of the two atoms in the bond, with the
remaining columns corresponding to the internal bond data. The history
file should be written by :doc:`dump local <dump>` with full precision,
i.e. with the :doc:`dump_modify <dump_modify>` setting *format float
%.17g*, and with the standard dump header (no *header no* setting). Only
the first snapshot in the file is read. For more details on writing and
formatting the history file see :doc:`Howto bpm <Howto_bpm>`.

Restart and other info
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

This bond style writes the history data (e.g. reference state) of each
bond and its per-type coefficients to :doc:`binary restart files <restart>`.
Loading a restart file restores bonds and their history data.  The history
data is NOT written to data files.  Reading a data file will therefore not
restore bond history such that bond reference states will be redefined.
Alternatively, bond history data can be saved and restored using the
*write/history* and *read/history* options.

If the *store/local* option is used, an internal fix will calculate
a local vector or local array depending on the number of input values.
The length of the vector or number of rows in the array is the number
of recorded, broken bonds.  If a single input is specified, a local
vector is produced. If two or more inputs are specified, a local array
is produced where the number of columns = the number of inputs.  The
vector or array can be accessed by any command that uses local values
from a compute as input. See the :doc:`Howto output <Howto_output>` page
for an overview of LAMMPS output options.

The vector or array will be floating point values that correspond to
the specified attribute.

Any settings with the *store/local* option are not saved to a restart
file and must be redefined.

If the *write/history* keyword is used, an internal fix will process
and transfer the internal bond history (e.g. :math:`r_0`) to an
internal fix labeled *fix_ID*.  This allows the internal bond history data,
as well as the IDs of the two atoms in the bond,  to be accessed by other
LAMMPS commands, in particular, :doc:`dump local <dump>`.

If the *read/history* keyword is used, history data is read from the file
labeled *filename*.  This is expected to be in the format of a LAMMPS
local dump file. The first two columns of the history file must contain
the IDs of the two atoms in the bond, with the remaining columns corresponding
to the internal bond data.  For more details on formatting the remaining file
see :doc:`Howto bpm <Howto_bpm>`.

The potential energy and the single() function of this bond style return
:math:`k (r - r_0)^2 / 2` as a proxy of the energy of a bonded interaction,
ignoring any volumetric/smoothing factors or dissipative forces.  The single()
function also calculates an extra bond quantity, the initial distance
:math:`r_0`. This extra quantity can be accessed by the
:doc:`compute bond/local <compute_bond_local>` command as *b1*\ .

Restrictions
""""""""""""

This bond style is part of the BPM package.  It is only enabled if
LAMMPS was built with that package.  See the :doc:`Build package
<Build_package>` page for more info.

To handle breaking bonds, BPM bond styles have extra requirements for
special bonds. If bonds cannot break (*break no*), then one can use any
special bond weights. Otherwise, restrictions depend on whether pair
forces are overlaid (*pair/overlay yes*). If so, then all weights must
be one:

.. code-block:: LAMMPS

   special_bonds lj/coul 1 1 1

If pair forces are disabled (*pair/overlay no*), the default, then the
weights must be

.. code-block:: LAMMPS

   special_bonds lj 0 1 1 coul 1 1 1

and :doc:`newton <newton>` must be set to bond off.

Related commands
""""""""""""""""

:doc:`bond_coeff <bond_coeff>`, :doc:`pair bpm/spring <pair_bpm_spring>`

Default
"""""""

The option defaults are *overlay/pair* = *no*, *smooth* = *yes*, *normalize* = *no*, *break* = *yes*, and *volume/factor* = *no*

----------

.. _fragment-Clemmer:

**(Clemmer3)** Clemmer and Robbins, Phys. Rev. Lett. (2022).

.. _Groot4:

**(Groot)** Groot and Warren, J Chem Phys, 107, 4423-35 (1997).

.. _multibody-Clemmer:

**(Clemmer2)** Clemmer, Monti, Lechman, Soft Matter, 20, 1702 (2024).
