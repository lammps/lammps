.. index:: bond_style bpm/rotational

bond_style bpm/rotational command
=================================

Syntax
""""""

.. code-block:: LAMMPS

   bond_style bpm/rotational keyword value attribute1 attribute2 ...

* optional keyword = *store/local* or *write/history* or *read/history* or *overlay/pair* or *smooth* or *normalize* or *break* or *frame* or *damping*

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
          normalizes normal and shear forces by the reference length

       *break* value = *yes* or *no*
          indicates whether bonds break during a run

       *frame* value = *average* or *particle*
          what frame is used for calculating the relative displacement and rotation

       *damping* value = *derivative* or *dem*
          damping construction

Examples
""""""""

.. code-block:: LAMMPS

   bond_style bpm/rotational
   bond_coeff 1 1.0 0.2 0.02 0.02 0.20 0.04 0.04 0.04 0.1 0.02 0.002 0.002

   bond_style bpm/rotational frame particle damping derivative
   bond_coeff 1 1.0 0.2 0.02 0.02 0.20 0.04 0.04 0.04 0.1 0.02 0.002 0.002

   bond_style bpm/rotational store/local myfix 1000 time id1 id2
   dump 1 all local 1000 dump.broken f_myfix[1] f_myfix[2] f_myfix[3]
   dump_modify 1 header no

   bond_style bpm/rotational write/history myfix 1000 read/history bond.0.ref
   dump 2 all local 1000 bond.*.ref f_myfix[*]
   dump_modify 2 format float %.17g

Description
"""""""""""

.. versionadded:: 4May2022

The *bpm/rotational* bond style computes forces and torques based on
deviations from the initial reference state of the two atoms.  The
reference state is stored by each bond when it is first computed in the
setup of a run.  Data is then preserved across run commands and is
written to :doc:`binary restart files <restart>` such that restarting
the system will not reset the reference state of a bond.

Forces include a normal and tangential component.  The base normal force
has a magnitude of

.. math::

   f_\mathrm{radial} = k_\mathrm{radial} (r - r_0)

where :math:`k_\mathrm{radial}` is a stiffness and :math:`r` is the
current distance and :math:`r_0` is the initial distance between the two
particles.

A tangential force, proportional to the tangential shear displacement
with a stiffness of :math:`k_\mathrm{shear}`, is applied perpendicular
to the normal direction.  This tangential force also induces a torque.
In addition, bending and twisting torques, proportional to angular
bending and twisting displacements with stiffnesses of
:math:`k_\mathrm{bend}` and :math:`k_\mathrm{twist}`, respectively, are
also applied to particles.  Details on the calculations of shear and
angular displacements can be found in :ref:`(Wang2) <Wang2009>`,
:ref:`(Wang and Mora) <Wang2009b>`, and/or :ref:`(Alkuino et al)
<Alkuino2026>` depending on the *frame* (discussed below).

Bonds will break under sufficient stress.  A breaking criterion is
calculated

.. math::

   B = \mathrm{max}\left\{0, \frac{f_r}{f_{r,c}} + \frac{|f_s|}{f_{s,c}} +
       \frac{|\tau_t|}{\tau_{t,c}} + \frac{|\tau_b|}{\tau_{b,c}} \right\}

where :math:`|f_s|` is the magnitude of the shear force and
:math:`|\tau_t|` and :math:`|\tau_b|` are the magnitudes of the twisting
and bending torques, respectively, and *r*, *s*, *t* and *b* are
shorthand for radial, shear, twist, and bend.  The corresponding
variables :math:`f_{r,c}`, :math:`f_{s,c}`, :math:`\tau_{t,c}`, and
:math:`\tau_{b,c}` are critical limits to each force or torque.  If
:math:`B` ever equals or exceeds one, the bond will break.  This is done
by setting the bond type to 0 such that forces and torques are no longer
computed.

.. note::

   The breaking criterion uses non-damped forces and torques for *frame*
   *average* and damped forces and torques for *frame* *particle* to
   maintain backwards compatibility with previous versions of this bond
   style.

After computing the base magnitudes of the forces and torques, they can
be optionally multiplied by an extra factor :math:`w` to smoothly
interpolate forces and torques to zero as the bond breaks.  This term is
calculated as :math:`w = (1.0 - B^4)`.  This smoothing factor can be
added or removed by setting the *smooth* keyword to *yes* or *no*,
respectively.

Finally, additional damping forces and torques are applied to the two
particles.  A force is applied proportional to the difference in the
normal velocity of particles using a similar construction to that of
dissipative particle dynamics :ref:`(Groot) <Groot3>`:

.. math::

   F_D = - \gamma_\mathrm{radial} w (\hat{r} \bullet \vec{v})

where :math:`\gamma_\mathrm{radial}` is the damping strength,
:math:`\hat{r}` is the radial normal vector, and :math:`\vec{v}` is the
velocity difference between the two particles.  Similarly, additional
damping forces/torques are applied to other modes.  These details depend
on the *damping* setting.

.. versionadded:: 28Mar2023

If the *break* keyword is set to *no*, LAMMPS assumes bonds should not
break during a simulation run.  This will prevent some unnecessary
calculation.  The recommended bond communication distance no longer
depends on bond failure coefficients (which are ignored) but instead
corresponds to the typical heuristic maximum strain used by typical
non-bpm bond styles.  Similar behavior to *break no* can also be
attained by setting arbitrarily high values for all four failure
coefficients.  One cannot use *break no* with *smooth yes*.

.. versionadded:: 4Jul2026

For *damping* style *derivative* (the default), additional
forces/torques are applied on shear, twisting, and bending modes.  These
are simply proportional to the rate of change of the shear, bend, and
twist angles, respectively, with prefactors of
:math:`\gamma_\mathrm{shear}`, :math:`\gamma_\mathrm{twist}`, and
:math:`\gamma_\mathrm{bend}`.  Details are described in :ref:`(Alkuino
et al) <Alkuino2026>`.

For the *dem* style, forces are applied to each atom proportional to the
relative differences in sliding velocities with a constant prefactor
:math:`\gamma_\mathrm{slide}` :ref:`(Wang et al, 2015) <Wang20152>`
along with the associated torques.  The twisting and rolling components
of the relative angular velocities of the two atoms are also damped by
applying torques with prefactors of :math:`\gamma_\mathrm{twist}` and
:math:`\gamma_\mathrm{roll}`, respectively.  These modes are commonly
used in the discrete element method (DEM) as in :doc:`pair granular
<pair_granular>`.

The following coefficients must be defined for each bond type via the
:doc:`bond_coeff <bond_coeff>` command as in the example above, or in
the data file or restart files read by the :doc:`read_data <read_data>`
or :doc:`read_restart <read_restart>` commands:

* :math:`k_\mathrm{radial}`        (force/distance units)
* :math:`k_\mathrm{shear}`         (force/distance units)
* :math:`k_\mathrm{twist}`         (force*distance/radians units)
* :math:`k_\mathrm{bend}`          (force*distance/radians units)
* :math:`f_{\mathrm{radial},c}`    (force units)
* :math:`f_{\mathrm{shear},c}`     (force units)
* :math:`\tau_{\mathrm{twist},c}`  (force*distance units)
* :math:`\tau_{\mathrm{bend},c}`   (force*distance units)
* :math:`\gamma_\mathrm{radial}`   (force/velocity units)
* :math:`\gamma_\mathrm{shear/slide}`    (force/velocity units)
* :math:`\gamma_\mathrm{twist}`    (force*distance/velocity units)
* :math:`\gamma_\mathrm{bend/roll}`     (force*distance/velocity units)

If the *normalize* keyword is set to *yes*, the radial and shear forces
will be normalized by :math:`r_0` such that :math:`k_r` and :math:`k_s`
must be given in force units.

By default, pair forces are not calculated between bonded particles.
Pair forces can alternatively be overlaid on top of bond forces by
setting the *overlay/pair* keyword to *yes*.  This keyword is only
necessary if bonds can break and requires specific :doc:`special_bonds
<special_bonds>` settings described in the restrictions.  Further
details can be found in the :doc:`how to <Howto_bpm>` page on BPMs.

.. versionadded:: 4Jul2026

The *frame* setting determines the reference used to calculate the
relative displacement and rotation.  The *particle* option uses the
frame of one particle as described in :ref:`(Wang2) <Wang2009>` and
:ref:`(Wang and Mora) <Wang2009b>`.  This determination is based on
particle ID in LAMMPS.  The *average* option (the default) defines a
central frame across the two particles as described in :ref:`(Alkuino et
al) <Alkuino2026>`.  The latter option implies forces do not depend on
particle IDs and can be more stable, particularly in simulations of thin
or highly distorted structures such as the wire example in
/examples/bpm.

.. note::

   The previous implementation (up to LAMMPS version 30Mar2026) can be
   recovered by setting *frame* to *particle* and *damping* to *dem*,
   and swapping the third and fourth damping factors.

If the *store/local* keyword is used, an internal fix will track bonds
that break during the simulation.  Whenever a bond breaks, data is
processed and transferred to an internal fix labeled *fix_ID*.  This
allows the local data to be accessed by other LAMMPS commands.
Following this optional keyword, a list of one or more attributes is
specified.  These include the IDs of the two atoms in the bond.  The
other attributes for the two atoms include the timestep during which the
bond broke and the current/initial center of mass position of the two
atoms.

Data is continuously accumulated over intervals of *N* timesteps.  At
the end of each interval, all of the saved accumulated data is deleted
to make room for new data.  Individual datum may therefore persist
anywhere between *1* and *N* timesteps depending on when they are saved.
This data can be accessed using the *fix_ID* and a :doc:`dump local
<dump>` command.  To ensure all data is output, the dump frequency
should correspond to the same interval of *N* timesteps.  A dump
frequency of an integer multiple of *N* can be used to regularly output
a sample of the accumulated data.

Note that when unbroken bonds are dumped to a file via the :doc:`dump
local <dump>` command, bonds with type 0 (broken bonds) are not
included.  The :doc:`delete_bonds <delete_bonds>` command can also be
used to query the status of broken bonds or permanently delete them,
e.g.:

.. code-block:: LAMMPS

   delete_bonds all stats
   delete_bonds all bond 0 remove


----------

.. versionadded:: TBD

If the *write/history* keyword is used, an internal fix will process
and transfer the internal bond history (e.g. :math:`r_0`) to an
internal fix labeled *fix_ID*.  This allows the internal bond reference
and history data to be accessed by other LAMMPS commands.  In addition
to the bond history the IDs of the two atoms in the bond are also
included.  See :doc:`Howto bpm <Howto_bpm>` for the complete list of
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

The ``single()`` function of this bond style returns 0.0 for the energy
of a bonded interaction, since energy is not conserved in these
dissipative potentials.  It also returns only the normal component of
the bonded interaction force.  However, the single() function also
calculates 7 extra bond quantities.  The first 4 are data from the
reference state of the bond including the initial distance between
particles :math:`r_0` followed by the :math:`x`, :math:`y`, and
:math:`z` components of the initial unit vector pointing to particle I
from particle J.  The next 3 quantities (5-7) are the :math:`x`,
:math:`y`, and :math:`z` components of the total force, including normal
and tangential contributions, acting on particle I.

These extra quantities can be accessed by the :doc:`compute bond/local
<compute_bond_local>` command, as *b1*, *b2*, ..., *b7*\ .

Restrictions
""""""""""""

This bond style is part of the BPM package.  It is only enabled if
LAMMPS was built with that package.  See the :doc:`Build package
<Build_package>` page for more info.

To handle breaking bonds, BPM bond styles have extra requirements for
special bonds.  If bonds cannot break (*break no*), then one can use any
special bond weights.  Otherwise, restrictions depend on whether pair
forces are overlaid (*pair/overlay yes*).  If so, then all weights must
be one:

.. code-block:: LAMMPS

   special_bonds lj/coul 1 1 1

If pair forces are disabled (*pair/overlay no*), the default, then the
weights must be

.. code-block:: LAMMPS

   special_bonds lj 0 1 1 coul 1 1 1

and :doc:`newton <newton>` must be set to bond off.

The *bpm/rotational* style requires :doc:`atom style bpm/sphere <atom_style>`.

Related commands
""""""""""""""""

:doc:`bond_coeff <bond_coeff>`, :doc:`fix nve/bpm/sphere <fix_nve_bpm_sphere>`

Default
"""""""

The option defaults are *overlay/pair* = *no*, *smooth* = *yes*, *normalize* = *no*, *break* = *yes*, *frame* = *average*, and *damping* = *derivative*

----------

.. _Wang2009:

**(Wang2)** Wang, Acta Geotechnica, 4,
p 117-127 (2009).

.. _Wang2009b:

**(Wang and Mora)** Wang and Mora, Advances in Geocomputing,
119, p 183-228 (2009).

.. _Alkuino2026:

**(Alkuino et al)** Alkuino, Clemmer, Santangelo, and Zhang, arXiv:2603.27279
(2026).

.. _Groot3:

**(Groot)** Groot and Warren, J Chem Phys, 107, 4423-35 (1997).

.. _Wang20152:

**(Wang et al, 2015)** Wang, Y., Alonso-Marroquin, F., & Guo,
W. W. (2015). Particuology, 23, 49-55.
