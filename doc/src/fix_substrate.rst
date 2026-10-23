.. index:: fix substrate

fix substrate command
=====================

Syntax
""""""

.. code-block:: LAMMPS

   fix ID group-ID substrate style args keyword value ...

* ID, group-ID are documented in :doc:`fix <fix>` command
* substrate = style name of this fix command
* style = *square* or *triangular* or *planewave* or *gauss*

  .. parsed-literal::

       *square* args = V0 b
         V0 = corrugation of the square substrate (energy units)
         b = substrate period (distance units)
       *triangular* args = V0 b
         V0 = corrugation of the triangular substrate (energy units)
         b = lattice constant of the triangular substrate (distance units)
       *planewave* args = N A_1 kx_1 ky_1 phi_1 ... A_N kx_N ky_N phi_N
         N = number of plane waves
         A_j = amplitude of wave j (energy units)
         kx_j, ky_j = wave vector of wave j (1/distance units)
         phi_j = phase of wave j (radians)
       *gauss* args = V0 sigma a1x a1y a2x a2y NB bx_1 by_1 ... bx_NB by_NB
         V0 = depth of each Gaussian well (energy units)
         sigma = width of each well (distance units)
         a1x, a1y, a2x, a2y = primitive vectors of the substrate lattice (distance units)
         NB = number of wells per lattice cell (basis sites)
         bx_k, by_k = position of basis site k in the cell (distance units)

* zero or more keyword/value pairs may be appended
* keyword = *origin* or *angle* or *cutoff* or *taper*

  .. parsed-literal::

       *origin* values = x0 y0
         x0, y0 = origin of the substrate frame (distance units)
       *angle* value = theta
         theta = rotation of the substrate, counter-clockwise (degrees)
       *cutoff* value = r_c (style *gauss* only)
         r_c = distance beyond which a well is not evaluated (distance units)
       *taper* value = r_in (style *gauss* only)
         r_in = distance at which the smooth truncation of a well starts (distance units)

Examples
""""""""

.. code-block:: LAMMPS

   fix sub all substrate square 0.1 1.0
   fix_modify sub energy yes

   fix sub layer substrate triangular 0.2 1.0 angle 30

   fix sub chain substrate planewave 1 -0.0304 6.283185307179586 0.0 0.0

   fix sub layer substrate gauss 1.0 0.1 1.0 0.0 0.5 0.8660254 2 0.0 0.0 0.5 0.2886751
   fix sub layer substrate gauss 0.03 0.1 1 0 0 1 1 0 0 cutoff 0.45 taper 0.35 origin 0.13 0.27 angle 17

Description
"""""""""""

.. versionadded:: TBD

Add a rigid, periodic substrate potential :math:`V(x,y)` acting on each atom of
the group.  It is a one-body (external) potential: every atom of the group
feels the force :math:`\vec F_i = -\nabla V(\vec r_i)`, and the fix also
computes the energy :math:`\sum_i V(\vec r_i)`, so that it can be used in
energy minimizations.  The potential does not depend on *z*: the fix works in
2d and 3d simulations alike and never changes the *z* component of the force.
Typical uses are monolayers, flakes or chains sliding on a crystalline surface
(Frenkel--Kontorova and Prandtl--Tomlinson models, colloids on optical
lattices, superlubricity and the Aubry transition).

The substrate is defined in its own frame and then shifted by the *origin*
and rotated by *angle* :math:`\theta` (counter-clockwise):

.. math::

   V(\vec r) = V_{\rm frame}\big(R(-\theta)\,(\vec r - \vec r_0)\big)

Style *planewave* is a sum of plane waves,

.. math::

   V_{\rm frame}(\vec u) = \sum_{j=1}^{N} A_j \cos(\vec k_j\cdot\vec u + \phi_j),

and style *square* is the shorthand

.. math::

   V_{\rm frame}(\vec u) = -\frac{V_0}{4}\left[\cos\frac{2\pi u_x}{b} + \cos\frac{2\pi u_y}{b}\right],

with minima of depth :math:`-V_0/2` on the square lattice of period *b* and
maxima :math:`+V_0/2` (corrugation :math:`V_0`).  Style *triangular* is the
three-wave shorthand

.. math::

   V_{\rm frame}(\vec u) = -\frac{2V_0}{9}\sum_{j=1}^{3}\cos(\vec G_j\cdot\vec u),
   \qquad \vec G_1 = G\,(0, 1),\ \vec G_{2,3} = G\,(\mp\tfrac{\sqrt3}{2}, -\tfrac12),
   \quad G = \frac{4\pi}{\sqrt3\, b},

with minima :math:`-2V_0/3` on the triangular lattice with primitive vectors
:math:`(b, 0)` and :math:`(b/2, \sqrt3 b/2)`, maxima :math:`+V_0/3` on the
centers of the triangles (corrugation :math:`V_0`), and saddle points
:math:`+2V_0/9` midway between neighboring minima.  Use *angle* to rotate
it.

Style *gauss* places a Gaussian well on every site of a Bravais lattice with
a basis:

.. math::

   V_{\rm frame}(\vec u) = -V_0 \sum_{n_1,n_2} \sum_{k=1}^{N_B}
      g\big(|\vec u - n_1\vec a_1 - n_2\vec a_2 - \vec b_k|\big),
   \qquad
   g(d) = e^{-d^2/2\sigma^2}\, S\!\left(\frac{d - r_{\rm in}}{r_c - r_{\rm in}}\right) \quad (d < r_c),

and :math:`g = 0` for :math:`d \ge r_c`.  The smooth step is the
:math:`C^\infty` function

.. math::

   S(p) = \frac{1}{1 + e^{h(p)}}, \qquad h(p) = -\frac1p + \frac1{1-p},

with :math:`S = 1` for :math:`p \le 0` and :math:`S = 0` for
:math:`p \ge 1`.  All derivatives of *S* vanish at both ends, so the
truncated well is infinitely differentiable.  The default cutoff is
:math:`r_c = 8.6\,\sigma`, where :math:`e^{-r_c^2/2\sigma^2} < 10^{-16}`.
The default taper is :math:`r_{\rm in} = r_c`, which means no taper.  With
the defaults the wells are therefore exact to double precision (untruncated).
A polynomial taper is deliberately not offered: a :math:`C^2` truncation of
the wells is known to produce spurious behavior at the Aubry transition of
Frenkel--Kontorova models.

For every atom the fix sums all wells within :math:`r_c`, of every basis site
and every lattice cell.  The cells to visit are found from the fractional
coordinates of the atom in the substrate lattice, so any lattice, basis,
:math:`\sigma` and cutoff is handled (wide wells simply involve more
images), and atoms may sit anywhere, inside or outside the simulation box.

Commensurability with the box: a periodic simulation box can only hold a
periodic substrate that repeats with the box.  At setup, the fix checks that
every periodic box vector :math:`\vec L` (including the tilt factors of a
triclinic box) is a period of the substrate, i.e.
:math:`\vec k_j\cdot R(-\theta)\vec L \in 2\pi\mathbb Z` for every plane
wave, or :math:`R(-\theta)\vec L` is a substrate lattice vector for style
*gauss*.  If not, a warning is printed: the potential is then discontinuous
across the periodic boundaries and atoms crossing them see an energy jump.
For a substrate rotated by an angle :math:`\theta`, choose box vectors along
the rotated substrate lattice (e.g. a triclinic box).

The fix uses the coordinates as stored by LAMMPS (wrapped into the box at
re-neighboring); for a commensurate box this is immaterial, since
:math:`V` is periodic with the box.

.. note::

   Unlike :doc:`fix addforce <fix_addforce>` with atom-style variables, which
   can express a plane-wave substrate too, this fix evaluates the
   potential, the force and the energy in one compiled loop.  For plane
   waves it is about 10 times faster than the equivalent atom-style
   variables, and it gives per-atom energies.

Example inputs are in the ``examples/PACKAGES/substrate`` folder.

----------

Restart, fix_modify, output, run start/stop, minimize info
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

No information about this fix is written to :doc:`binary restart files
<restart>`: the substrate has no internal state.  After a
:doc:`read_restart <read_restart>`, define the fix again.

The :doc:`fix_modify <fix_modify>` *energy* option is supported by this
fix to add the substrate energy to the global potential energy of the
system as part of :doc:`thermodynamic output <thermo_style>`, and to the
per-atom energy of :doc:`compute pe/atom <compute_pe_atom>`.  The default
setting for this fix is :doc:`fix_modify energy no <fix_modify>`.

The :doc:`fix_modify <fix_modify>` *respa* option is supported by this
fix.  This allows to set at which level of the :doc:`r-RESPA
<run_style>` integrator the fix is adding its forces.  Default is the
outermost level.  With all forces at the level of the fix, *run_style
respa* reproduces *run_style verlet* (with the time step of that level) to
round-off; with the fix and other forces at different levels the results
differ from *verlet* only by the usual r-RESPA splitting error.

This fix computes a global scalar and a global vector of length 3,
which can be accessed by various :doc:`output commands <Howto_output>`.  The scalar is the total
substrate energy of the atoms in the group.  The first three vector
elements are the total substrate force on the group, :math:`\sum_i \vec F_i`,
i.e. the friction (pinning) force exerted by the substrate; its *z*
component is always zero.  The scalar and vector values are "extensive".

The fix also computes a per-atom array with 3 columns, which can be
accessed by :doc:`dump custom <dump>` and other output commands as
f_ID[1], f_ID[2], f_ID[3]: the substrate energy and the *x* and *y*
components of the substrate force of each atom (zero for atoms outside
the group).  It is refreshed every time the fix applies its forces.
Column 1 equals the substrate contribution to
:doc:`compute pe/atom <compute_pe_atom>`, but is available without
*fix_modify energy yes*.

No parameter of this fix can be used with the *start/stop* keywords of
the :doc:`run <run>` command.

The forces due to this fix are imposed during an energy minimization,
invoked by the :doc:`minimize <minimize>` command.

.. note::

   For the substrate energy to be part of the quantity being minimized
   you MUST enable :doc:`fix_modify <fix_modify>` *energy yes*.
   Otherwise line-search minimizers such as *cg* stop after the first
   iteration ("linesearch alpha is zero"), while damped-dynamics
   minimizers such as *fire* still converge, because they use the forces
   only, but report a wrong energy.

The fix does not contribute to the global or per-atom virial, and the
:doc:`fix_modify <fix_modify>` *virial* option is not supported: a one-body
periodic external field has no well-defined :math:`\sum_i \vec r_i\cdot\vec F_i`
contribution in periodic boundary conditions.  The pressure reported by
LAMMPS is that of the interactions between the simulated atoms only.

Restrictions
""""""""""""

This fix is part of the EXTRA-FIX package.  It is only enabled if LAMMPS
was built with that package.  See the :doc:`Build package <Build_package>`
page for more info.

The potential depends on *x* and *y* only.

Related commands
""""""""""""""""

:doc:`fix addforce <fix_addforce>`, :doc:`fix spring <fix_spring>`,
:doc:`fix enforce2d <fix_enforce2d>`, :doc:`fix_modify <fix_modify>`

Default
"""""""

The keyword defaults are origin = 0 0, angle = 0, cutoff = 8.6 sigma, and
taper = cutoff (no taper).
