.. index:: fix restrain

fix restrain command
====================

Syntax
""""""

.. code-block:: LAMMPS

   fix ID group-ID restrain keyword args ...

* ID, group-ID are documented in :doc:`fix <fix>` command
* restrain = style name of this fix command
* one or more keyword/arg pairs may be appended
* keyword = *bond* or *lbound* or *angle* or *dihedral*

  .. parsed-literal::

       *bond* args = atom1 atom2 Kstart Kstop r0start (r0stop)
         atom1,atom2 = IDs of two atoms in bond
         Kstart,Kstop = restraint coefficients at start/end of run (energy units)
         r0start = equilibrium bond distance at start of run (distance units)
         r0stop = equilibrium bond distance at end of run (optional) (distance units). If not
           specified it is assumed to be equal to r0start
       *lbound* args = atom1 atom2 Kstart Kstop r0start (r0stop)
         atom1,atom2 = IDs of two atoms in bond
         Kstart,Kstop = restraint coefficients at start/end of run (energy units)
         r0start = equilibrium bond distance at start of run (distance units)
         r0stop = equilibrium bond distance at end of run (optional) (distance units). If not
           specified it is assumed to be equal to r0start
       *angle* args = atom1 atom2 atom3 Kstart Kstop theta0
         atom1,atom2,atom3 = IDs of three atoms in angle, atom2 = middle atom
         Kstart,Kstop = restraint coefficients at start/end of run (energy units)
         theta0 = equilibrium angle theta (degrees)
       *dihedral* args = atom1 atom2 atom3 atom4 Kstart Kstop phi0 keyword/value
         atom1,atom2,atom3,atom4 = IDs of 4 atoms in dihedral in linear order
         Kstart,Kstop = restraint coefficients at start/end of run (energy units)
         phi0 = phase of the restraint (degrees), the energy minimum is at phi0 + 180 for mult 1
         keyword/value = optional keyword value pairs. supported keyword/value pairs:
           *mult* n = dihedral multiplicity n (integer >= 0, default = 1)

Examples
""""""""

.. code-block:: LAMMPS

   fix holdem all restrain bond 45 48 2000.0 2000.0 2.75
   fix holdem all restrain lbound 45 48 2000.0 2000.0 2.75
   fix holdem all restrain dihedral 1 2 3 4 2000.0 2000.0 -60.0
   fix holdem all restrain bond 45 48 2000.0 2000.0 2.75 dihedral 1 2 3 4 2000.0 2000.0 -60.0
   fix texas_holdem all restrain dihedral 1 2 3 4 0.0 2000.0 120.0 dihedral 1 2 3 5 0.0 2000.0 -120.0 dihedral 1 2 3 6 0.0 2000.0 0.0

Description
"""""""""""

Restrain the motion of the specified sets of atoms by making them part
of a bond or angle or dihedral interaction whose strength can vary
over time during a simulation.  This is functionally similar to
creating a bond or angle or dihedral for the same atoms in a data
file, as specified by the :doc:`read_data <read_data>` command, albeit
with a time-varying prefactor coefficient, and except for exclusion
rules, as explained below.

For the purpose of force field parameter-fitting or mapping a molecular
potential energy surface, this fix reduces the hassle and risk
associated with modifying data files.  In other words, use this fix to
temporarily force a molecule to adopt a particular conformation.  To
create a permanent bond or angle or dihedral, you should modify the
data file.

.. note::

   Adding a bond/angle/dihedral with this command does not apply
   the exclusion rules and weighting factors specified by the
   :doc:`special_bonds <special_bonds>` command to atoms in the restraint
   that are now bonded (1-2,1-3,1-4 neighbors) as a result.  If they are
   close enough to interact in a :doc:`pair_style <pair_style>` sense
   (non-bonded interaction), then the bond/angle/dihedral restraint
   interaction will simply be superposed on top of that interaction.

The group-ID specified by this fix is ignored.

The second example above applies a restraint to hold the dihedral
angle formed by atoms 1, 2, 3, and 4 near 120 degrees using a constant
restraint coefficient.  The fourth example applies similar restraints
to multiple dihedral angles using a restraint coefficient that
increases from 0.0 to 2000.0 over the course of the run.

.. note::

   Adding a force to atoms implies a change in their potential
   energy as they move due to the applied force field.  For dynamics via
   the :doc:`run <run>` command, this energy can be added to the system's
   potential energy for thermodynamic output (see below).  For energy
   minimization via the :doc:`minimize <minimize>` command, this energy
   must be added to the system's potential energy to formulate a
   self-consistent minimization problem (see below).

In order for a restraint to be effective, the restraint force must
typically be significantly larger than the forces associated with
conventional force field terms.  If the restraint is applied during a
dynamics run (as opposed to during an energy minimization), a large
restraint coefficient can significantly reduce the stable timestep
size, especially if the atoms are initially far from the preferred
conformation.  You may need to experiment to determine what value of :math:`K`
works best for a given application.

For the case of finding a minimum energy structure for a single
molecule with particular restraints (e.g. for fitting force field
parameters or constructing a potential energy surface), commands such
as the following may be useful:

.. code-block:: LAMMPS

   # minimize molecule energy with restraints
   velocity all create 600.0 8675309 mom yes rot yes dist gaussian
   fix NVE all nve
   fix TFIX all langevin 600.0 0.0 100 24601
   fix REST all restrain dihedral 2 1 3 8 0.0 5000.0 ${angle1} dihedral 3 1 2 9 0.0 5000.0 ${angle2}
   fix_modify REST energy yes
   run 10000
   fix TFIX all langevin 0.0 0.0 100 24601
   fix REST all restrain dihedral 2 1 3 8 5000.0 5000.0 ${angle1} dihedral 3 1 2 9 5000.0 5000.0 ${angle2}
   fix_modify REST energy yes
   run 10000
   # sanity check for convergence
   minimize 1e-6 1e-9 1000 100000
   # report unrestrained energies
   unfix REST
   run 0

----------

The *bond* keyword applies a bond restraint to the specified atoms
using the same functional form used by the :doc:`bond_style harmonic <bond_harmonic>` command.  The potential associated with
the restraint is

.. math::

   E = K (r - r_0)^2

with the following coefficients:

* :math:`K` (energy/distance\^2)
* :math:`r_0` (distance)

:math:`K` and :math:`r_0` are specified with the fix.  Note that the usual 1/2 factor
is included in :math:`K`.

----------

The *lbound* keyword applies a lower bound bond restraint to the specified atoms
using the same functional form used by the :doc:`bond_style harmonic <bond_harmonic>` command if the distance between
the atoms is smaller than the equilibrium bond distance and 0 otherwise. The potential associated with
the restraint is

.. math::

   E = K (r - r_0)^2 ,if\;r < r_0

.. math::

   E = 0 \qquad\quad\quad ,if\;r \ge r_0

with the following coefficients:

* :math:`K` (energy/distance\^2)
* :math:`r_0` (distance)

:math:`K` and :math:`r_0` are specified with the fix.  Note that the usual 1/2 factor
is included in :math:`K`.

----------

The *angle* keyword applies an angle restraint to the specified atoms
using the same functional form used by the :doc:`angle_style harmonic <angle_harmonic>` command.  The potential associated with
the restraint is

.. math::

   E = K (\theta - \theta_0)^2

with the following coefficients:

* :math:`K` (energy)
* :math:`\theta_0` (degrees)

:math:`K` and :math:`\theta_0` are specified with the fix.
:math:`\theta_0` is specified in degrees, but LAMMPS converts it to
radians internally; hence :math:`K` is effectively energy per
radian\^2.  Note that the usual 1/2 factor is included in :math:`K`.

----------

The *dihedral* keyword applies a dihedral restraint to the specified
atoms using a simplified form of the function used by the
:doc:`dihedral_style charmm <dihedral_charmm>` command.  The potential
associated with the restraint is

.. math::

   E = K [ 1 + \cos (n \phi - d) ]

with the following coefficients:

* :math:`K` (energy)
* :math:`n` (multiplicity, >= 0)
* :math:`d` (degrees) = :math:`\phi_0`

:math:`K` and :math:`\phi_0` are specified with the fix.  Note that the value of the
dihedral multiplicity :math:`n` is set by default to 1. You can use the
optional *mult* keyword to set it to a different positive integer.
Also note that the energy is a maximum when :math:`n \phi = \phi_0` and a
minimum when :math:`n \phi = \phi_0 + 180` (modulo 360 degrees).  For
:math:`n = 1`, to restrain a dihedral angle at :math:`\phi_t`, specify
:math:`\phi_0 = \phi_t - 180`.  For example, :math:`\phi_0 = -60` holds
the dihedral angle near 120 degrees.

For :math:`n > 1`, there are :math:`n` equivalent energy minima at

.. math::

   \phi = \frac{\phi_0 + 180 + 360 k}{n}, \quad k = 0, 1, \ldots, n-1

(modulo 360 degrees), spaced :math:`360/n` degrees apart.  For example,
:math:`n = 2` and :math:`\phi_0 = -20` give minima at :math:`\phi = 80`
and :math:`-100` degrees.  The restraint cannot single out one of them, so
use :math:`n = 1` to hold the dihedral angle at one specific value.

.. note::

   Earlier versions of this page gave :math:`d = \phi_0 + 180` and placed
   the energy minimum at :math:`\phi_0`.  The implementation has used
   :math:`d = \phi_0` since 2012, and this page now describes it.

----------

.. note::

   Every processor that owns at least one atom of a restraint computes it
   and applies forces to its own atoms, so all atoms of the restraint must
   be present on that processor as owned or ghost atoms, independent of the
   :doc:`newton bond <newton>` setting.  Since no pairwise cutoff is
   required by this fix, the default communication cutoff may be too short
   for restrained atoms that are far apart, and LAMMPS stops with a "Restrain
   atoms ... missing" error.  In this case, increase the cutoff with the
   :doc:`comm_modify cutoff <comm_modify>` command to at least the largest
   distance between any two atoms of a restraint, e.g. the distance between
   atoms 1 and 4 of a dihedral, also when *newton bond* is *on*.  This is
   different from the requirement described for that setting in the
   :doc:`comm_modify <comm_modify>` documentation.

----------

Restart, fix_modify, output, run start/stop, minimize info
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

No information about this fix is written to :doc:`binary restart files
<restart>`.

The :doc:`fix_modify <fix_modify>` *energy* option is supported by
this fix to add the potential energy associated with this fix to the
global potential energy of the system as part of :doc:`thermodynamic
output <thermo_style>` The default setting for this fix is
:doc:`fix_modify energy no <fix_modify>`.

The :doc:`fix_modify <fix_modify>` *respa* option is supported by this
fix. This allows to set at which level of the :doc:`r-RESPA
<run_style>` integrator the fix is adding its forces. Default is the
outermost level.

.. note::

   If you want the fictitious potential energy associated with the
   added forces to be included in the total potential energy of the
   system (the quantity being minimized), you MUST enable the
   :doc:`fix_modify <fix_modify>` *energy* option for this fix.

This fix computes a global scalar and a global vector of length 4,
which can be accessed by various :doc:`output commands <Howto_output>`.
The scalar is the total potential energy for *all* the restraints as
discussed above. The vector values are the sum of contributions to the
following individual categories:

  #. bond energy
  #. angle energy
  #. dihedral energy
  #. lower-bound (*lbound*) energy

.. versionchanged:: 30Sep2026-backport

   The vector has four elements.  Before this version it had three, and
   they held the bond energy, the *lbound* energy, and zero, so the angle
   and dihedral energies were not accessible.

The scalar and vector values calculated by this fix are "extensive".

No parameter of this fix can be used with the *start/stop* keywords of
the :doc:`run <run>` command.

Restrictions
""""""""""""
none

Related commands
""""""""""""""""

none


Default
"""""""

none
