.. index:: fix torque/self

fix torque/self command
=======================

Syntax
""""""

.. code-block:: LAMMPS

   fix ID group-ID torque/self mode magnitude keyword values

* ID, group-ID are documented in :doc:`fix <fix>` command
* torque/self = style name of this fix command
* mode = *dipole* or *quat*

  .. parsed-literal::

       *dipole* = the torque axis is fixed in the lab frame
       *quat* = the torque axis is fixed in the body frame of ellipsoidal particles

* magnitude = magnitude of the active torque (torque units), the sign selects the handedness
* zero or one keyword/value pair may be appended
* keyword = *axis*

  .. parsed-literal::

       *axis* values = ax ay az
         ax,ay,az = direction of the torque axis (lab frame for mode *dipole*,
                    body frame for mode *quat*), normalized internally

Examples
""""""""

.. code-block:: LAMMPS

   fix 1 all torque/self dipole 2.0
   fix 1 left torque/self dipole -2.0
   fix 1 all torque/self dipole 0.5 axis 0 1 0
   fix 1 all torque/self quat 1.0 axis 0 0 1

Description
"""""""""""

.. versionadded:: TBD

Add a constant active torque :math:`T_0` to each particle in the group.
Combined with a self-propulsion force from :doc:`fix propel/self
<fix_propel_self>` and the overdamped rotational dynamics of :doc:`fix
brownian/sphere <fix_brownian>` or :doc:`fix brownian/asphere
<fix_brownian>`, this results in "chiral" or "circle" active Brownian
particles :ref:`(vanTeeffelen2008) <vanTeeffelen2008>`, :ref:`(Lowen2016)
<Lowen2016>`, which model, for instance, bacteria swimming near a
surface, asymmetric self-propelled colloids, or sperm cells.  See the
:doc:`Howto active matter <Howto_active>` page for an overview of active
matter models in LAMMPS.

In the overdamped limit the torque is turned into a constant angular
velocity :math:`\omega_0 = T_0/\gamma_r` of the orientation
:math:`\mathbf{e}_i`, with :math:`\gamma_r` the rotational friction
coefficient (the *gamma_r* keyword of :doc:`fix brownian/sphere
<fix_brownian>`).  In 2d simulations the orientation angle
:math:`\theta_i` of a particle then follows

.. math::

   \dot\theta_i = \omega_0 + \sqrt{2 D_r}\, \eta_i(t) ,

so that a non-interacting particle moves on circles of radius
:math:`v_0/\omega_0` that are randomized by the rotational diffusion.
A positive *magnitude* rotates the orientations counterclockwise (seen
from the +z direction) and a negative *magnitude* clockwise, so mixtures
of left- and right-handed swimmers are obtained by using two instances
of this fix with different groups.  The orientation autocorrelation
function of non-interacting particles is :math:`\langle \mathbf{e}(t)
\cdot \mathbf{e}(0) \rangle = \exp(-D_r t) \cos(\omega_0 t)` and their
mean-squared displacement :ref:`(vanTeeffelen2008) <vanTeeffelen2008>` is

.. math::

   \langle \Delta r^2(t) \rangle = 4 D_t t + \frac{2 v_0^2}{D_r^2 + \omega_0^2}
   \left[ D_r t + \frac{\omega_0^2 - D_r^2 + e^{-D_r t}
   \left( (D_r^2 - \omega_0^2) \cos\omega_0 t - 2 \omega_0 D_r \sin\omega_0 t \right)}
   {D_r^2 + \omega_0^2} \right]

which reduces to the result for active Brownian particles for
:math:`\omega_0 = 0`.  At long times the particles diffuse with the
effective diffusion coefficient :math:`D_t + v_0^2 D_r/(2 (D_r^2 +
\omega_0^2))`, i.e. the chirality suppresses the active diffusion.

For mode *dipole*, the torque is applied along a fixed direction in the
lab frame, the z axis by default.  This is the only choice in 2d
simulations, where the *axis* keyword may only be used with a vector
parallel to the z axis.  In 3d simulations, the dipole orientation
precesses about the given *axis* with the angular velocity
:math:`\omega_0`, so that the particles move on helices around it, as
for active particles in a rotating external field.  The orientation
autocorrelation function of non-interacting particles with random
initial orientations in 3d is then :math:`\langle \mathbf{e}(t) \cdot
\mathbf{e}(0) \rangle = \exp(-2 D_r t) [1 + 2 \cos(\omega_0 t)]/3`.
Since the torque does not depend on the dipole vector, the length of the
dipole moment does not matter for this fix.

For mode *quat*, the torque axis is fixed in the body frame of the
particles and given by the *axis* keyword with respect to the body
frame, the body z axis by default.  This requires :doc:`atom_style
ellipsoid <atom_style>` and is used with :doc:`fix brownian/asphere
<fix_brownian>` and :doc:`fix propel/self <fix_propel_self>` with mode
*quat*.  The axis then rotates with the particle, which is the model of
chiral active particles in 3d :ref:`(Wittkowski2012) <Wittkowski2012>`:
without noise, a particle whose torque axis is not parallel to its
propulsion direction swims on a helix.  With isotropic rotational
diffusion, the autocorrelation function of a body-fixed unit vector
:math:`\mathbf{e}_i` (e.g. the propulsion direction) is :math:`\langle
\mathbf{e}(t) \cdot \mathbf{e}(0) \rangle = \exp(-2 D_r t)\,[c^2 + (1 -
c^2) \cos(\omega_0 t)]`, where :math:`c` is the cosine of the angle
between :math:`\mathbf{e}_i` and the torque axis in the body frame.  For
2d simulations the axis must again be the (body) z axis.

The torque is added to the per-atom torque in the same way as for any
other force field contribution, so this fix may also be combined with
inertial dynamics, e.g. :doc:`fix nve/sphere <fix_nve_sphere>` with the
*update dipole* keyword and :doc:`fix langevin <fix_langevin>` with the
*omega* keyword, where the steady state angular velocity is the ratio of
the torque and the rotational friction of the thermostat.  It also
combines with the alignment torques of :doc:`fix align/neighbor
<fix_align_neighbor>` (e.g. for chiral flocking) and with :doc:`fix
tumble <fix_tumble>`.

The torque does not contribute to the energy or virial of the system.

.. note::

   The same torques can also be applied with :doc:`fix addtorque/atom
   <fix_addtorque_atom>` from the GRANULAR package: mode *dipole*
   corresponds to constant torque components, e.g. ``fix 1 all
   addtorque/atom 0.0 0.0 2.0``, and mode *quat* to atom-style
   variables that rotate the body-frame axis with the quaternion
   components from :doc:`compute property/atom <compute_property_atom>`
   (*quatw*, *quati*, *quatj*, *quatk*).  Both give the same
   trajectories up to round-off.  This fix does not require the
   GRANULAR package and avoids the evaluation of the variables, which
   in mode *quat* takes most of the time for non-interacting particles.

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

The :doc:`fix_modify <fix_modify>` *respa* option is supported by this
fix.  This allows to set at which level of the :doc:`r-RESPA
<run_style>` integrator the fix is adding its torques.  Default is the
outermost level.

Restrictions
""""""""""""

This fix is part of the BROWNIAN package.  It is only enabled if LAMMPS
was built with that package.  See the :doc:`Build package
<Build_package>` page for more info.

This fix requires that atoms store torques, e.g. as defined by
:doc:`atom_style sphere <atom_style>` or :doc:`atom_style ellipsoid
<atom_style>`.  Mode *dipole* requires that atoms store a dipole moment
as defined by :doc:`atom_style dipole <atom_style>` (part of the DIPOLE
package), mode *quat* requires :doc:`atom_style ellipsoid <atom_style>`
with all atoms in the group being extended particles.

Related commands
""""""""""""""""

:doc:`fix propel/self <fix_propel_self>`, :doc:`fix brownian/sphere <fix_brownian>`,
:doc:`fix tumble <fix_tumble>`, :doc:`fix align/neighbor <fix_align_neighbor>`,
:doc:`fix addtorque/atom <fix_addtorque_atom>`

Default
"""""""

The default axis is (0,0,1), i.e. the z axis of the lab frame for mode
*dipole* and of the body frame for mode *quat*.

----------

.. _vanTeeffelen2008:

**(vanTeeffelen2008)** S. van Teeffelen and H. Loewen, Dynamics of a Brownian circle swimmer, Phys. Rev. E 78, 020101(R) (2008).

.. _Lowen2016:

**(Lowen2016)** H. Loewen, Chirality in microswimmer motion: From circle swimmers to active turbulence, Eur. Phys. J. Special Topics 225, 2319 (2016).

.. _Wittkowski2012:

**(Wittkowski2012)** R. Wittkowski and H. Loewen, Self-propelled Brownian spinning top: Dynamics of a biaxial swimmer at low Reynolds numbers, Phys. Rev. E 85, 021406 (2012).
