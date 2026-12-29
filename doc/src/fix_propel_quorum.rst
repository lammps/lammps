.. index:: fix propel/quorum

fix propel/quorum command
=========================

Syntax
""""""

.. code-block:: LAMMPS

   fix ID group-ID propel/quorum mode magnitude cutoff law args keyword values ...

* ID, group-ID are documented in :doc:`fix <fix>` command
* propel/quorum = style name of this fix command
* mode = *dipole* or *quat*

  .. parsed-literal::

       *dipole* = propel along the dipole moment of each particle
       *quat* = propel along a body-frame axis of each ellipsoidal particle

* magnitude = magnitude of the self-propulsion force at zero local density (force units)
* cutoff = radius of the kernel used for the local density (distance units)
* law = *linear* or *exp* or *tanh*

  .. parsed-literal::

       *linear* args = rhostar
         rhostar = density at which the propulsion stops (1/distance\^dim units)
       *exp* args = rho0
         rho0 = density scale of the exponential decay (1/distance\^dim units)
       *tanh* args = ratio rhoc width
         ratio = ratio of the propulsion at high and low density (unitless, >= 0)
         rhoc = density at the midpoint of the switch (1/distance\^dim units)
         width = width of the switch (1/distance\^dim units)

* zero or more keyword/value pairs may be appended
* keyword = *kernel* or *sense* or *offset* or *self* or *qvector*

  .. parsed-literal::

       *kernel* value = *bump* or *step*
         *bump* = smooth kernel with compact support
         *step* = constant kernel (count of neighbors within the cutoff)
       *sense* value = group-ID
         group-ID = only atoms in this group contribute to the local density
       *offset* value = eps
         eps = distance of the sensing point from the particle center along the propulsion direction (distance units)
       *self* value = *yes* or *no*
         *yes* = the particle itself contributes to its local density
         *no* = only the other particles contribute
       *qvector* values = sx sy sz
         sx,sy,sz = propulsion direction in the body frame for mode *quat*, normalized internally

Examples
""""""""

.. code-block:: LAMMPS

   fix 1 all propel/quorum dipole 40.0 3.0 linear 1.5
   fix 1 all propel/quorum dipole 20.0 1.0 tanh 0.25 50.0 25.0 offset 0.5 self yes
   fix 1 all propel/quorum dipole 10.0 2.0 exp 0.4 kernel step
   fix 1 typeA propel/quorum quat 5.0 2.5 tanh 0.0 0.3 0.05 sense typeB qvector 0 0 1

Description
"""""""""""

.. versionadded:: TBD

Add a self-propulsion force to each particle in the group whose
magnitude depends on the local density of the surrounding particles,
i.e. the particles adapt their speed to the number of neighbors they
sense.  Such "quorum-sensing" active particles are a model for bacteria
that regulate their motility through chemical signals, for synthetic
colloids with feedback-controlled propulsion, and for robots
:ref:`(Tailleur2008) <Tailleur2008>`, :ref:`(Cates2015) <Cates2015>`,
:ref:`(Bauerle2018) <Bauerle2018>`.  When the speed decreases fast
enough with density, particles accumulate where they are slow, and the
homogeneous state becomes unstable to motility-induced phase separation
(MIPS) even without any repulsion between the particles
:ref:`(Solon2018) <Solon2018>`.  See the :doc:`Howto active matter
<Howto_active>` page for an overview of active matter models in LAMMPS.

The force on particle *i* is

.. math::

   \mathbf{F}_i = f_P\, g(\tilde\rho_i)\, \mathbf{e}_i ,

where :math:`f_P` is the *magnitude*, :math:`\mathbf{e}_i` the
orientation of the particle, and :math:`g` the speed law.  With mode
*dipole* the orientation is the dipole moment of the particle, which
should have unit length as in :doc:`fix propel/self <fix_propel_self>`.
With mode *quat* it is the body-frame vector set by the *qvector*
keyword (the x axis by default) rotated by the quaternion of the
ellipsoidal particle.  With the overdamped dynamics of :doc:`fix
brownian/sphere <fix_brownian>` or :doc:`fix brownian/asphere
<fix_brownian>`, the self-propulsion speed is :math:`v(\tilde\rho) = v_0
g(\tilde\rho)` with :math:`v_0 = f_P/\gamma_t`.  The local density is

.. math::

   \tilde\rho_i = \sum_{j \neq i} K(|\mathbf{x}_i + \varepsilon\,
   \hat{\mathbf{e}}_i - \mathbf{x}_j|) ,

where the sum runs over all atoms *j* of the group given by the *sense*
keyword (the group of the fix by default), :math:`\varepsilon` is the
*offset* of the sensing point along the unit orientation
:math:`\hat{\mathbf{e}}_i`, and :math:`K(r)` is a kernel that is zero
for :math:`r \geq r_c` (the *cutoff*) and integrates to one.  The
default *bump* kernel is the smooth kernel of :ref:`(Solon2018)
<Solon2018>`,

.. math::

   K(r) = \frac{1}{Z} \exp\left(-\frac{r_c^2}{r_c^2 - r^2}\right) ,
   \qquad Z = 0.466512\, r_c^2 \;(2d), \quad Z = 0.441089\, r_c^3 \;(3d),

and the *step* kernel :math:`K = 1/(\pi r_c^2)` in 2d or :math:`K =
3/(4\pi r_c^3)` in 3d counts the neighbors within the cutoff, as in
quorum-sensing rules based on the number of neighbors.  With this
normalization the local density of a homogeneous system is equal to its
number density :math:`\rho` on average.  With *self* = *yes*, the
particle also counts itself, i.e. :math:`K(\varepsilon)` is added, which
together with the *offset* keyword reproduces the model of
:ref:`(Solon2018) <Solon2018>`.

The speed laws are

.. math::

   \textit{linear}: \quad g(\rho) & = \max\left(0,\ 1 - \rho/\rho^*\right) \\
   \textit{exp}: \quad g(\rho) & = \exp(-\rho/\rho_0) \\
   \textit{tanh}: \quad g(\rho) & = 1 + \frac{r - 1}{2}\left[1 +
   \tanh\left(\frac{\rho - \rho_c}{w}\right)\right]

where *ratio* :math:`r` is the propulsion at high density relative to
low density.  For :math:`r < 1` the particles slow down in crowded
regions, a small *width* :math:`w` gives an (almost) sharp switch at the
threshold density :math:`\rho_c` as in :ref:`(Bauerle2018)
<Bauerle2018>`, and :math:`\rho_c = \rho_m`, :math:`w = \rho_m/2`
gives the speed law :math:`v_0 + (v_1 - v_0)[1 + \tanh(2\rho/\rho_m -
2)]/2` of :ref:`(Solon2018) <Solon2018>` with :math:`r = v_1/v_0`.  For
:math:`r > 1` the particles speed up in crowded regions.  Using
different groups with the *sense* keyword allows for mixtures where the
speed of one species is regulated by the density of another one, for
example non-reciprocal quorum sensing :ref:`(Duan2023) <Duan2023>`.

For active Brownian particles with rotational diffusion :math:`D_r` and
translational diffusion :math:`D_t` in :math:`d` dimensions, the
homogeneous state at density :math:`\rho` is linearly unstable (inside
the spinodal) at large wavelengths when

.. math::

   D_t + D_a(\rho) \left[1 + \hat K(k)\, \frac{\rho\, v'(\rho)}{v(\rho)}
   \right] < 0 , \qquad D_a(\rho) = \frac{v(\rho)^2}{d (d-1) D_r} ,

with the Fourier transform :math:`\hat K(k)` of the kernel
(:math:`\hat K \to 1` for wavelengths much longer than the cutoff),
which reduces to the condition :math:`\rho v'(\rho)/v(\rho) < -1` of
:ref:`(Tailleur2008) <Tailleur2008>` for :math:`D_t = 0`.  For the
*linear* law and :math:`D_t = 0` the spinodal density is
:math:`\rho^*/2`.  In the stable homogeneous state the structure factor
at long wavelengths is :math:`S(k) = (D_t + D_a)/(D_t + D_a [1 + \hat
K(k) \rho v'/v])`, which diverges at the spinodal.

The local density is computed from a full neighbor list with the cutoff
:math:`r_c + |\varepsilon|`, which may be larger than the cutoff of the
pair style.  In that case, or if no pair style is used, the
communication cutoff has to be increased with the :doc:`comm_modify
cutoff <comm_modify>` command to at least this cutoff plus the neighbor
skin distance.  Since the full neighbor list includes ghost atoms, no
additional communication is needed and the results do not depend on the
number of MPI ranks.  The forces are not pairwise and do not conserve
momentum, and they are not derived from a potential.

Like for :doc:`fix propel/self <fix_propel_self>`, the virial of the
propulsion forces, :math:`\sum_i \mathbf{F}_i \cdot \mathbf{x}_i` with
unwrapped coordinates, is included in the pressure by default.

----------

Restart, fix_modify, output, run start/stop, minimize info
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

No information about this fix is written to :doc:`binary restart files
<restart>`.

The :doc:`fix_modify <fix_modify>` *virial* option is supported by this
fix to add the contribution due to the added forces on atoms to both the
global pressure and per-atom stress of the system via the :doc:`compute
pressure <compute_pressure>` and :doc:`compute stress/atom
<compute_stress_atom>` commands.  The former can be accessed by
:doc:`thermodynamic output <thermo_style>`.  The default setting for
this fix is :doc:`fix_modify virial yes <fix_modify>`.

The :doc:`fix_modify <fix_modify>` *respa* option is supported by this
fix.  This allows to set at which level of the :doc:`r-RESPA
<run_style>` integrator the fix is adding its forces.  Default is the
outermost level.

This fix stores a per-atom array with two columns that can be accessed
by various :doc:`output commands <Howto_output>`.  The first column is
the local density :math:`\tilde\rho_i`, the second column is the speed
factor :math:`g(\tilde\rho_i)`.  The values are zero for atoms that are
not in the fix group.  They are updated on every time step.

No parameter of this fix can be used with the *start/stop* keywords of
the :doc:`run <run>` command.  This fix is not invoked during
:doc:`energy minimization <minimize>`.

Restrictions
""""""""""""

This fix is part of the BROWNIAN package.  It is only enabled if LAMMPS
was built with that package.  See the :doc:`Build package
<Build_package>` page for more info.

Mode *dipole* requires that atoms store a dipole moment, e.g. as defined
by :doc:`atom_style dipole <atom_style>`.  Mode *quat* requires
:doc:`atom_style ellipsoid <atom_style>` and that all atoms in the
group are finite-size particles.

Related commands
""""""""""""""""

:doc:`fix propel/self <fix_propel_self>`, :doc:`fix brownian <fix_brownian>`,
:doc:`fix align/neighbor <fix_align_neighbor>`, :doc:`compute coord/atom <compute_coord_atom>`,
:doc:`comm_modify <comm_modify>`

Default
"""""""

The option defaults are kernel = *bump*, sense = the fix group, offset =
0.0, self = *no*, and qvector = (1,0,0).

----------

.. _Tailleur2008:

**(Tailleur2008)** J. Tailleur and M. E. Cates, Statistical mechanics of interacting run-and-tumble bacteria, Phys. Rev. Lett. 100, 218103 (2008).

.. _Cates2015:

**(Cates2015)** M. E. Cates and J. Tailleur, Motility-induced phase separation, Annu. Rev. Condens. Matter Phys. 6, 219 (2015).

.. _Solon2018:

**(Solon2018)** A. P. Solon, J. Stenhammar, M. E. Cates, Y. Kafri, and J. Tailleur, Generalized thermodynamics of motility-induced phase separation: phase equilibria, Laplace pressure, and change of ensembles, New J. Phys. 20, 075001 (2018).

.. _Bauerle2018:

**(Bauerle2018)** T. Bauerle, A. Fischer, T. Speck, and C. Bechinger, Self-organization of active particles by quorum sensing rules, Nat. Commun. 9, 3232 (2018).

.. _Duan2023:

**(Duan2023)** Y. Duan, J. Agudo-Canalejo, R. Golestanian, and B. Mahault, Dynamical pattern formation without self-attraction in quorum-sensing active matter: the interplay between nonreciprocity and motility, Phys. Rev. Lett. 131, 148301 (2023).
