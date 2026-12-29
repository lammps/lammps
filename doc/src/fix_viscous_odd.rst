.. index:: fix viscous/odd

fix viscous/odd command
=======================

Syntax
""""""

.. code-block:: LAMMPS

   fix ID group-ID viscous/odd kappa keyword values ...

* ID, group-ID are documented in :doc:`fix <fix>` command
* viscous/odd = style name of this fix command
* kappa = strength of the odd (transverse) response, the sign selects the handedness

  .. parsed-literal::

       mode *velocity*: kappa in force/velocity units (mass/time), or mass units with *spin* = yes
       mode *mobility*: kappa is dimensionless, or in time units with *spin* = yes

* zero or more keyword/value pairs may be appended
* keyword = *mode* or *axis* or *spin*

  .. parsed-literal::

       *mode* value = *velocity* or *mobility*
         *velocity* = add an odd friction force proportional to the velocity (inertial dynamics)
         *mobility* = add an odd force proportional to the force (overdamped dynamics)
       *axis* values = ax ay az
         ax,ay,az = direction of the odd axis in the lab frame, normalized internally
       *spin* value = *yes* or *no*
         *yes* = use the angular velocity of each particle instead of a fixed axis
         *no* = use the fixed axis

Examples
""""""""

.. code-block:: LAMMPS

   fix 1 all viscous/odd 2.0
   fix 1 all viscous/odd -0.5 axis 1 1 0
   fix 1 all viscous/odd 1.0 mode mobility
   fix 1 spinners viscous/odd 0.25 spin yes

Description
"""""""""""

.. versionadded:: TBD

Add an "odd" force to each particle in the group that acts perpendicular
to its velocity (mode *velocity*) or perpendicular to the force acting on
it (mode *mobility*).  This is the antisymmetric (odd) part of the
friction or mobility tensor that particles feel when they spin, or when
they move through a medium of spinning particles: it does no work and
breaks parity and time-reversal symmetry, and it produces the transverse
("Hall" or "Lorentz") response and the odd diffusivity of chiral active
matter, such as spinning colloids, starfish embryos, or particles in a
fluid with odd viscosity :ref:`(Banerjee2017) <Banerjee2017>`,
:ref:`(Hargus2021) <Hargus2021>`, :ref:`(Kalz2022) <Kalz2022>`,
:ref:`(Fruchart2023) <Fruchart2023>`.  See the :doc:`Howto active matter
<Howto_active>` page for an overview of active matter models in LAMMPS.

For mode *velocity* the force

.. math::

   \mathbf{F}_i^\mathrm{odd} = \kappa\, \mathbf{n} \times \mathbf{v}_i

is added, where :math:`\mathbf{n}` is the unit vector given by the
*axis* keyword (the z axis by default) and :math:`\mathbf{v}_i` is the
velocity of particle *i*.  This is the same force as the Lorentz force
on a charged particle in a magnetic field along :math:`\mathbf{n}`, and
it is meant for inertial dynamics, for instance :doc:`fix nve <fix_nve>`
with :doc:`fix langevin <fix_langevin>` or :doc:`fix viscous
<fix_viscous>`, which provide the ordinary (even) friction
:math:`\gamma = m/\mathrm{damp}`.  A non-interacting particle in 2d then
has the velocity autocorrelation function

.. math::

   \langle \mathbf{v}(t) \cdot \mathbf{v}(0) \rangle = \frac{2 k_B T}{m}\,
   e^{-\gamma t/m} \cos(\kappa t/m)

and the mean-squared displacement

.. math::

   \langle \Delta r^2(t) \rangle = \frac{4 k_B T}{m}\,
   \mathrm{Re} \left[ \frac{t}{\lambda} - \frac{1 - e^{-\lambda t}}{\lambda^2} \right] ,
   \qquad \lambda = \frac{\gamma - i \kappa}{m} ,

so that at long times the particles diffuse with :math:`D_\parallel =
k_B T \gamma/(\gamma^2 + \kappa^2)`, while the odd diffusivity
:math:`D_\perp = k_B T \kappa/(\gamma^2 + \kappa^2)` describes fluxes
perpendicular to density gradients.  A constant force :math:`F` along x,
e.g. from :doc:`fix addforce <fix_addforce>`, results in the drift
velocity :math:`(\gamma F, \kappa F)/(\gamma^2 + \kappa^2)`, i.e. the
particles move at the Hall angle :math:`\tan\phi = \kappa/\gamma` with
respect to the force.  The force is computed from the velocities at the
time the fix is invoked, in the same way as for :doc:`fix langevin
<fix_langevin>` and :doc:`fix viscous <fix_viscous>`, so the time step
needs to be small compared to :math:`m/\kappa`.

For mode *mobility* the force

.. math::

   \mathbf{F}_i^\mathrm{odd} = \kappa\, \mathbf{n} \times \mathbf{F}_i

is added, where :math:`\mathbf{F}_i` is the force acting on particle *i*
when this fix is invoked.  This mode is meant for the overdamped
dynamics of :doc:`fix brownian <fix_brownian>`, :doc:`fix
brownian/sphere <fix_brownian>`, or :doc:`fix brownian/asphere
<fix_brownian>` with an isotropic translational friction coefficient
:math:`\gamma_t`, for which the velocity is not a smooth function of
time.  The equation of motion of the positions in 2d is then

.. math::

   \dot{\mathbf{r}}_i = \frac{1}{\gamma_t}\, (\mathbf{1} - \kappa\boldsymbol{\epsilon})
   \mathbf{F}_i + \sqrt{2 D_0}\, \boldsymbol{\eta}_i(t) , \qquad
   \boldsymbol{\epsilon} = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix} ,

with :math:`D_0 = k_B T/\gamma_t`, which is the odd diffusion tensor
:math:`\mathbf{D} = D_0 (\mathbf{1} - \kappa \boldsymbol{\epsilon})` of
:ref:`(Kalz2022) <Kalz2022>` (their :math:`\kappa` has the opposite
sign).  The odd mobility does not change the diffusion of free
particles or the equilibrium distribution, but it makes particles roll
around each other during collisions and in external potentials.  For
example, particles in a harmonic trap of stiffness :math:`k`, e.g.
from :doc:`fix spring/self <fix_spring_self>`, circle around the trap
center with the angular velocity :math:`-\kappa k/\gamma_t` (clockwise
for positive :math:`\kappa`), and the
long-time self-diffusion coefficient of hard disks at low area fraction
:math:`\phi` is :math:`D_s = D_0 [1 - 2\phi (1 - 3\kappa^2)/(1 +
\kappa^2)]`, i.e. collisions enhance self-diffusion for
:math:`|\kappa| > 1/\sqrt{3}` :ref:`(Kalz2022) <Kalz2022>`.  Because the
total force is transformed, all other fixes that add forces, such as
:doc:`fix propel/self <fix_propel_self>`, :doc:`fix addforce
<fix_addforce>` or :doc:`fix spring/self <fix_spring_self>`, must be
defined *before* this fix in the input; a warning is printed otherwise.

With *spin* = *yes*, the fixed axis is replaced by the angular velocity
:math:`\boldsymbol{\omega}_i` of each particle, i.e. the force is
:math:`\kappa\, \boldsymbol{\omega}_i \times \mathbf{v}_i` (a Magnus
force) or :math:`\kappa\, \boldsymbol{\omega}_i \times \mathbf{F}_i`.
This couples the transverse response to the spin of each particle, so
that "spinners" driven by the active torque of :doc:`fix torque/self
<fix_torque_self>` (with the rotational friction of :doc:`fix langevin
<fix_langevin>` with the *omega* keyword, or of :doc:`fix brownian/sphere
<fix_brownian>`) roll in the direction set by their spin, and mixtures
of particles that spin in opposite directions or at different rates can
be modeled.  In 2d simulations only the z component of the angular
velocity is used.

In 2d simulations the axis must be the z axis, and the odd force has no
z component.  The odd force does not contribute to the energy or virial
of the system.  In mode *velocity* it does no work; in mode *mobility*
the pair forces of two particles with the same :math:`\kappa` and axis
remain equal and opposite, so the total momentum is conserved as well.

----------

Restart, fix_modify, output, run start/stop, minimize info
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

No information about this fix is written to :doc:`binary restart files
<restart>`.  None of the :doc:`fix_modify <fix_modify>` options are
relevant to this fix.  No global or per-atom quantities are stored by
this fix for access by various :doc:`output commands <Howto_output>`.
No parameter of this fix can be used with the *start/stop* keywords of
the :doc:`run <run>` command.  This fix is not invoked during
:doc:`energy minimization <minimize>`.

For mode *velocity*, the :doc:`fix_modify <fix_modify>` *respa* option
is supported by this fix.  This allows to set at which level of the
:doc:`r-RESPA <run_style>` integrator the fix is adding its forces.
Default is the outermost level.

Restrictions
""""""""""""

This fix is part of the BROWNIAN package.  It is only enabled if LAMMPS
was built with that package.  See the :doc:`Build package
<Build_package>` page for more info.

Mode *mobility* cannot be used with :doc:`run_style respa <run_style>`.
The *spin* keyword requires that atoms store an angular velocity, e.g.
as defined by :doc:`atom_style sphere <atom_style>`.

Related commands
""""""""""""""""

:doc:`fix viscous <fix_viscous>`, :doc:`fix torque/self <fix_torque_self>`,
:doc:`fix propel/self <fix_propel_self>`, :doc:`fix brownian <fix_brownian>`,
:doc:`fix langevin <fix_langevin>`

Default
"""""""

The option defaults are mode = *velocity*, axis = (0,0,1), and spin = *no*.

----------

.. _Banerjee2017:

**(Banerjee2017)** D. Banerjee, A. Souslov, A. G. Abanov, and V. Vitelli, Odd viscosity in chiral active fluids, Nat. Commun. 8, 1573 (2017).

.. _Hargus2021:

**(Hargus2021)** C. Hargus, J. M. Epstein, and K. K. Mandadapu, Odd diffusivity of chiral random motion, Phys. Rev. Lett. 127, 178001 (2021).

.. _Kalz2022:

**(Kalz2022)** E. Kalz, H. D. Vuijk, I. Abdoli, J.-U. Sommer, H. Loewen, and A. Sharma, Collisions enhance self-diffusion in odd-diffusive systems, Phys. Rev. Lett. 129, 090601 (2022).

.. _Fruchart2023:

**(Fruchart2023)** M. Fruchart, C. Scheibner, and V. Vitelli, Odd viscosity and odd elasticity, Annu. Rev. Condens. Matter Phys. 14, 471 (2023).
