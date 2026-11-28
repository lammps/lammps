.. index:: compute reduce/sphere/atom

compute reduce/sphere/atom command
==================================

Syntax
""""""

.. code-block:: LAMMPS

   compute ID group-ID reduce/sphere/atom cutoff mode input1 input2 ... keyword value ...

* ID, group-ID are documented in :doc:`compute <compute>` command
* reduce/sphere/atom = style name of this compute command
* cutoff = radius of the sphere around each atom (distance units)
* mode = *sum* or *ave*
* one or more inputs can be listed
* input = c_ID or c_ID[N] or f_ID or f_ID[N] or v_name or d_name or d2_name[N] or i_name or i2_name[N]

  .. parsed-literal::

       c_ID = per-atom vector calculated by a compute with ID
       c_ID[I] = Ith column of per-atom array calculated by a compute with ID, I can include wildcard (see below)
       f_ID = per-atom vector calculated by a fix with ID
       f_ID[I] = Ith column of per-atom array calculated by a fix with ID, I can include wildcard (see below)
       v_name = per-atom vector calculated by an atom-style variable with name
       d_name = custom per-atom floating point vector with name
       d2_name[I] = Ith column of custom per-atom floating point array with name, I can include wildcard (see below)
       i_name = custom per-atom integer vector with name
       i2_name[I] = Ith column of custom per-atom integer array with name, I can include wildcard (see below)

* zero or more keyword/value pairs may be appended
* keyword = *self* or *group*

  .. parsed-literal::

       *self* value = *yes* or *no*
         *yes* = include the central atom itself in the sum or average
         *no* = include only the neighbors of the central atom
       *group* value = group-ID
         group-ID = only atoms in this group contribute as neighbors

Examples
""""""""

.. code-block:: LAMMPS

   compute pe all pe/atom
   compute 1 all reduce/sphere/atom 3.0 ave c_pe

   compute st all stress/atom NULL
   compute 2 all reduce/sphere/atom 4.0 ave c_st[*]
   comm_modify cutoff 4.5     # at least 4.0 + neighbor skin

   variable ke atom 0.5*mass*(vx*vx+vy*vy+vz*vz)
   compute 3 all reduce/sphere/atom 3.0 sum v_ke self no

   variable vx atom vx
   compute 4 metal reduce/sphere/atom 3.5 ave c_pe v_vx d_charge group Cu

Description
"""""""""""

Define a computation that sums or averages one or more per-atom
quantities over a spherical neighborhood of each atom and stores the
result as a per-atom value on that atom.  This works like a spatially
local version of :doc:`compute reduce <compute_reduce>`.  The value
for each atom is computed from the atoms near it, not from the whole
group.

For each atom :math:`i` in the compute group, let :math:`S_i` be the set
of atoms :math:`j` that

* are in the group specified by the *group* keyword, and
* satisfy :math:`r_{ij} < r_c`, where :math:`r_c` is the *cutoff*.

The central atom :math:`i` is also in :math:`S_i` if the *self* keyword
is *yes* and atom :math:`i` belongs to the *group* group.  For an
input quantity :math:`q`, the result for atom :math:`i` is

.. math::

   Q_i^{\mathrm{sum}} = \sum_{j \in S_i} q_j
   \qquad \mathrm{or} \qquad
   Q_i^{\mathrm{ave}} = \frac{1}{N_i} \sum_{j \in S_i} q_j

where :math:`N_i` is the number of atoms in :math:`S_i`.  If
:math:`S_i` is empty, the result is 0.0 for both modes.  Every periodic
image of an atom that lies inside the sphere is counted separately, so
an atom can contribute more than once when the *cutoff* exceeds half
the box length.  The average is
a plain arithmetic mean with no mass or distance weighting.

The cutoff is a sharp spherical boundary (a circle in 2d).  Unlike
:doc:`compute ave/sphere/atom <compute_ave_sphere_atom>`, a cutoff
must always be given and has no default.

Each listed input is reduced independently.  Each input can be one of
the following:

* A per-atom vector or a column of a per-atom array from a compute
  (c_ID) or fix (f_ID).
* An :doc:`atom-style variable <variable>` (v_name).
* A custom per-atom property defined by :doc:`fix property/atom
  <fix_property_atom>` (d_name, d2_name[I], i_name, i2_name[I]).
  Integer properties are converted to floating point before the
  reduction.

Note that for computes and fixes, the input must be a per-atom
quantity.  Global and local quantities are not allowed.

Atom attributes such as velocity or force are not accepted directly.
Pass them through an atom-style variable (e.g. ``variable vx atom vx``,
then use *v_vx*) or through :doc:`compute property/atom
<compute_property_atom>`.

----------

For values from a compute, fix, or custom per-atom array, the bracketed
index :math:`I` can be specified using a wildcard asterisk to specify
multiple values at once.  This takes the form "\*" or "\*n" or "m\*" or
"m\*n".  If :math:`N` is the number of columns in the array, then an
asterisk with no numeric values means all indices from 1 to :math:`N`.
A leading asterisk means all indices from 1 to n (inclusive).  A
trailing asterisk means all indices from m to :math:`N` (inclusive).  A
middle asterisk means all indices from m to n (inclusive).

Using a wildcard is the same as if the individual columns of the array
had been listed one by one.  For example, the following two commands are
equivalent, since the :doc:`compute stress/atom <compute_stress_atom>`
command creates a per-atom array with six columns:

.. code-block:: LAMMPS

   compute st all stress/atom NULL
   compute 1 all reduce/sphere/atom 4.0 ave c_st[*]
   compute 1 all reduce/sphere/atom 4.0 ave c_st[1] c_st[2] c_st[3] &
                                            c_st[4] c_st[5] c_st[6]

----------

How the calculation is done
^^^^^^^^^^^^^^^^^^^^^^^^^^^

Each time this compute is invoked, it goes through four steps:

#. Evaluate all input quantities for the owned atoms.
#. Communicate the input values to ghost atoms.
#. Loop over a full neighbor list to accumulate the sums.
#. If the mode is *ave*, divide each sum by the number of contributing
   atoms.

The value of a ghost atom is always the value of the owned atom it is
an image of.

The compute requests an occasional full neighbor list with a cutoff of
*cutoff* plus the neighbor skin distance (see the :doc:`neighbor
<neighbor>` command).  Like every neighbor list in LAMMPS, it is only
rebuilt on reneighboring steps and reused in between, so the skin is
needed to catch atoms that move into the sphere between rebuilds.
LAMMPS copies or trims this list from the pair-style list when that list
reaches far enough for every pair of atom types, and builds it
separately otherwise.

Ghost atoms are also only updated on reneighboring steps, so the ghost
cutoff must be at least *cutoff* plus the neighbor skin.  If that is
larger than the pair-style cutoff plus the skin, use the
:doc:`comm_modify cutoff <comm_modify>` command to increase the ghost
cutoff.  If you don't, an error is generated that states the required
value.

.. note::

   Computes and fixes used as inputs must provide values for all atoms
   that can be neighbors.  If an input compute or fix is defined for a
   group smaller than the neighbor group, atoms outside that group
   typically report zeros, and these zeros enter the sum or average.
   In most cases input computes should be defined for group *all*, or
   the *group* keyword should be set to the same group.  Atom-style
   variables are always evaluated for group *all*.

.. note::

   Fixes used as inputs must produce per-atom values on the timesteps
   when this compute is invoked.  See the discussion in :doc:`fix
   ave/atom <fix_ave_atom>` and the :doc:`Howto output <Howto_output>`
   page.

.. note::

   The values communicated to ghost atoms are those of the owned atom,
   not of its periodic image.  Position inputs (for example atom
   coordinates from an atom-style variable or from :doc:`compute
   property/atom <compute_property_atom>`) are therefore not shifted across periodic
   boundaries, and averaging them gives meaningless results for atoms
   near a boundary.  This compute is intended for quantities that do
   not depend on the choice of periodic image.

.. note::

   For a mass-weighted average of a quantity :math:`q`, sum both
   :math:`m q` and :math:`m` with this compute.  Then divide the two
   columns in an atom-style variable:

   .. code-block:: LAMMPS

      variable mq atom mass*c_pe
      variable m  atom mass
      compute  s all reduce/sphere/atom 3.0 sum v_mq v_m
      variable wpe atom c_s[1]/c_s[2]

.. note::

   In a bonded system, the :doc:`special_bonds <special_bonds>` command
   removes 1-2, 1-3, or 1-4 pairs from neighbor lists when both their LJ
   and Coulomb weights are 0.0.  This compute adds those pairs back, so
   that every atom inside the sphere is counted regardless of the
   *special_bonds* settings.  The result depends only on geometry.  This
   is not done for molecular systems that use a molecule template
   (:doc:`atom_style template <atom_style>`); a warning is printed in
   that case.  Pairs excluded with :doc:`neigh_modify exclude
   <neigh_modify>` are never counted.

----------

Output info
"""""""""""

If a single input is specified, this compute produces a per-atom
vector.  If multiple inputs are specified, it produces a per-atom array
with one column per input, in the order listed (after wildcard
expansion).  Atoms not in the compute group have values of 0.0.

These values can be accessed by any command that uses per-atom values
from a compute as input.  Examples are :doc:`dump custom <dump>`,
:doc:`atom-style variables <variable>`, :doc:`fix ave/atom
<fix_ave_atom>`, and :doc:`compute reduce <compute_reduce>`.  See the
:doc:`Howto output <Howto_output>` page for an overview of LAMMPS
output options.

The per-atom values have the same units as the corresponding input
quantities.  In *sum* mode they are summed over atoms, and in *ave*
mode they are averaged over atoms.

Restrictions
""""""""""""

This compute requires :doc:`neighbor styles 'bin' or 'nsq' <neighbor>`.

Related commands
""""""""""""""""

:doc:`compute ave/sphere/atom <compute_ave_sphere_atom>`,
:doc:`compute reduce <compute_reduce>`,
:doc:`compute coord/atom <compute_coord_atom>`,
:doc:`fix ave/atom <fix_ave_atom>`,
:doc:`comm_modify <comm_modify>`

Default
"""""""

The option defaults are self = yes and group = all.
