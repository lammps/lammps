
Granular models
===============

Granular systems are composed of finite size particles with rotational
degrees of freedom, unlike point particles. This means an applied
torque can induce rotation at an angular velocity. This is commonly known as
the discrete element method or DEM. Typically, these particles are represented
as a single atom in LAMMPS and are spherical (or circular disks in 2D) with a
defined diameter using :doc:`atom_style sphere <atom_style>` such that the terms particle
and atom are often interchangeable in this discussion. However, aspherical
particles can also be modeled and some methods construct aspherical particles
out of many atoms such that an atom instead represents a sub-particle unit.
This page describes various methods available in the GRANULAR package to
simulate granular materials as well as other relevant computes and fixes.

----------

.. contents:: Outline of topics
   :local:

----------

.. _howto_granular_contact:

Contact models
^^^^^^^^^^^^^^

* **Pair style granular:** :doc:`pair_style granular <pair_granular>`
  composes a contact model from independently selectable sub-models
  (normal, damping, tangential, rolling, twisting, and heat), which can be
  mixed and matched and assigned per pair of atom types with
  :doc:`pair_coeff <pair_coeff>`. A brief description of these sub-models
  with some pertinent notes are included below.

Normal models
"""""""""""""

* **Normal sub-models:** see :doc:`granular_normal_models` and the
  *hooke*, *hertz*, *hertz/material*, *dmt*, *jkr*, *mdr*, *epa_linear*,
  and *epa_nonlinear* options in :doc:`pair_style granular
  <pair_granular>`.

* **Cohesive and plastic models:** cohesive models such as *jkr* extend
  beyond contact (affects the neighbor cutoff, see the optional *cutoff*
  keyword of :doc:`pair_style granular <pair_granular>`). Plastic models
  add history dependence to the normal force.

Damping models
""""""""""""""

* **Normal damping sub-models:** see :doc:`granular_damping_models` and the
  options *velocity*, *mass_velocity*, *viscoelastic* (default), *tsuji*,
  *coeff_restitution*, and *mdr* of the *damping* keyword in
  :doc:`pair_style granular <pair_granular>`.

* **Limiting damping:** the *limit_damping* keyword of :doc:`pair_style
  granular <pair_granular>` prevents an effectively attractive force when
  particles rapidly separate.

Tangential models
"""""""""""""""""

* **Tangential (sliding) friction sub-models:** see
  :doc:`granular_tangential_models` and the options *linear_nohistory*,
  *linear_history*, *linear_history/static*, *mindlin*, *mindlin/static*,
  *mindlin/force*, *mindlin_rescale*, and *mindlin_rescale/force* of the
  *tangential* keyword in :doc:`pair_style granular <pair_granular>`.

Rolling and twisting friction models
""""""""""""""""""""""""""""""""""""

* **Rolling friction:** see :doc:`granular_rolling_models` and the *sds* option
  of the *rolling* keyword in :doc:`pair_style granular <pair_granular>`.

* **Twisting friction:** see :doc:`granular_twisting_models` and the *sds* and
  *marshall* options of the *twisting* keyword in :doc:`pair_style
  granular <pair_granular>`.

Heat conduction models
""""""""""""""""""""""

* **Heat conduction sub-models:** see :doc:`granular_heat_models` and the
  *radius* and *area* options of the *heat* keyword in :doc:`pair_style
  granular <pair_granular>`.  Temperatures are integrated by :doc:`fix
  heat/flow <fix_heat_flow>` (see :ref:`Thermal integration and heat
  sources <howto_granular_thermal>`).

Adding a model
""""""""""""""

* **Writing new sub-models:** sub-models are designed to be modular and
  can be easily added into LAMMPS without modifying any core code. The same
  sub-model framework is shared by the granular wall fixes
  (:doc:`fix wall/gran <fix_wall_gran>`, :doc:`fix wall/gran/region
  <fix_wall_gran_region>`) and :doc:`pair surf/granular
  <pair_surf_granular>`.

  A description of this process is found in the
  :doc:`modifying granular sub-models <Modify_gran_sub_mod>` page.

Other interactions
""""""""""""""""""

Many other pair styles available in LAMMPS may be relevant to granular
simulations. This section briefly describes a selected assortment.

* **Combining pair styles:** :doc:`pair_style hybrid and hybrid/overlay
  <pair_hybrid>` to combine DEM with other pair styles such as
  :doc:`lj/cut <pair_lj>`, :doc:`dpd <pair_dpd>`, or :doc:`lubricate
  <pair_lubricate>`.

* **Legacy granular pair styles:**

  * :doc:`pair_style gran/hooke <pair_gran>`
  * :doc:`pair_style gran/hooke/history <pair_gran>`
  * :doc:`pair_style gran/hertz/history <pair_gran>`

  The *gran/X* pair styles were the first DEM pair styles. They are more
  limited than the *granular* pair style which allows one to
  pick a wider range of contact models.  However, they currently have
  more accelerator support (see :ref:`Acceleration
  <howto_granular_acceleration>`).

* **Long-range interactions:** electrostatics can be modeled with
  :doc:`pair coul/long <pair_coul>` and inter-particle gravitational
  forces can be modeled with :doc:`pair grav/long <pair_grav_long>`
  plus a :doc:`kspace_style <kspace_style>` solver (e.g. *pppm* or *pppm/grav*).

----------

.. _howto_granular_controls:

System controls
^^^^^^^^^^^^^^^

There are many ways to drive and control a granular system through
various fixes. Here is a brief, although not comprehensive,
list of some fixes that are more relevant to granular systems.  A
complete list of all fixes can be found in :doc:`Commands_fix`.

Integrators
"""""""""""

* **Integrating spheres:**

  To integrate both the translational and rotational degrees of
  freedom, :doc:`fix nve/sphere <fix_nve_sphere>` is commonly required.
  Exceptions include simulations of rigid overlapping spheres, bonded
  particles, or some barostats as described below.

  .. note::

     By default, for 2d systems, granular particles are still modeled
     as 3d spheres, not 2d discs (circles), meaning their moment of inertia
     will be the same as in 3d.  If you wish to model granular particles in
     2d as 2d discs, see the note on this topic on the :doc:`Howto 2d <Howto_2d>`
     doc page, where 2d simulations are discussed.

* **Integrating orientations:** some aspherical/bonded particles require
  tracking a quaternion. These models, as described :ref:`later in this HowTo <howto_granular_aspherical>`, require alternate integrators, e.g.
  :doc:`fix nve/asphere <fix_nve_asphere>`, :doc:`fix nve/body
  <fix_nve_body>`, :doc:`fix nve/bpm/sphere <fix_nve_bpm_sphere>`, and :doc:`fix rigid <fix_rigid>`.

* **Timestep selection:** a simulation timestep can be set using the
  :doc:`timestep command <timestep>` and adaptive
  timesteps can be specified using :doc:`fix dt/reset <fix_dt_reset>`.

Adding particles
""""""""""""""""

* **Initial configurations:** particles can be read from a file using
  the :doc:`read_data command <read_data>` or generated with the
  :doc:`create_atoms command <create_atoms>`. The latter can place
  particles on a lattice, at random positions (optionally rejecting
  overlaps with the *overlap* keyword), on the triangles of an STL
  surface mesh with the *mesh* style, or at positions defined by
  variables. Per-atom properties such as diameters and densities
  can then be assigned using the :doc:`set command <set>`.

* **Inserting particles during a run:** :doc:`fix pour <fix_pour>`
  repeatedly inserts non-overlapping particles into a region at a
  specified volume fraction. It accounts for the effects of :doc:`fix
  gravity <fix_gravity>` when choosing the delay between insertions so
  that particles exit the insertion region before new ones are added.
  Particles can also be inserted one or a few at a time using :doc:`fix
  deposit <fix_deposit>`.

* **Removing particles:** particles can be deleted during a simulation
  using :doc:`fix evaporate <fix_evaporate>` or between runs using the
  :doc:`delete_atoms command <delete_atoms>`.

Gravitational forces
""""""""""""""""""""

* **Uniform gravity:** :doc:`fix gravity <fix_gravity>` applies a constant
  acceleration to all atoms in a group along a selected axis or
  vector. Akin to :doc:`fix addforce <fix_addforce>`, it adds a force to
  each particle, but this force is scaled by the mass of the particle.
  Both the magnitude and direction can be specified with variables, for
  instance to tilt a chute after particles have settled. This is distinct
  from inter-particle gravitational forces described in :ref:`Contact
  models <howto_granular_contact>`.

Periodic deformation
""""""""""""""""""""

Deforming a periodic simulation box is a common way to pack particles or
to drive flow without introducing walls. See the :doc:`Howto triclinic
<Howto_triclinic>` page for details on orthogonal and triclinic
(tilted) simulation boxes.

* **Strain-controlled deformation:** :doc:`fix deform <fix_deform>` is
  the standard fix for applying a defined strain or strain rate to the
  simulation box, including constant rates (true or engineering strain),
  oscillations, or variable-defined box dimensions. The *remap* keyword
  determines whether particle positions (*x*) or velocities (*v*) are
  remapped as the box changes shape.

* **Stress-controlled deformation:** :doc:`fix deform/pressure
  <fix_deform_pressure>` generalizes fix deform such that box dimensions
  can also be driven toward a target stress using a linear controller,
  or a mixture of strain and stress controls can be applied in different
  directions. Options such as *vol/balance/p*, *normalize/pressure*, and
  *max/rate* make it possible to independently control the volumetric
  and deviatoric components of deformation and to limit the strain rate.
  This allows one to construct a wide range of triaxial tests including
  drained, undrained, cyclic, or arbitrary Lode angle loading paths.

* **Barostats:** other barostats common in molecular dynamics are also
  available, including a version of the :doc:`Nose-Hoover NPH barostat
  <fix_nph_sphere>` that accounts for rotational degrees of freedom and a
  :doc:`Berendsen barostat <fix_press_berendsen>`.

* **Unbounded shear and extensional flows:** if the tilt of a triclinic
  box exceeds half of the associated box length, the box can be flipped
  using the *flip* keyword of :doc:`fix deform <fix_deform>` (also
  available in fix deform/pressure). This allows simple shear to continue
  indefinitely, similar to Lees-Edwards boundary conditions. Generalized
  Kraynik-Reinelt boundaries for extensional flows are available with
  :doc:`fix nvt/uef <fix_nh_uef>`, although these do not yet rotate
  granular-specific properties such as frictional history.

Rigid walls
"""""""""""

In addition to periodic boundaries, any dimension can be fixed or
shrink-wrapped using the :doc:`boundary command <boundary>`. These are
typically combined with walls. LAMMPS offers three options for creating
granular walls with increasing complexity. A summary of all wall
commands in LAMMPS can also be found in the :doc:`Howto walls
<Howto_walls>` page.

* **Particle-based walls:** walls can be constructed from frozen particles
  using :doc:`fix freeze <fix_freeze>`. This acts like a combination of
  :doc:`fix setforce <fix_setforce>` and :doc:`fix settorque/atom
  <fix_settorque_atom>` with targets of zero. Wall particles can be created
  along an arbitrary surface mesh using the *mesh* style of the
  :doc:`create_atoms command <create_atoms>` and can be translated or
  rotated with :doc:`fix move <fix_move>`. For computational efficiency,
  needless pairwise calculations between frozen particles can be
  eliminated using the *exclude* keyword of the :doc:`neigh_modify
  command <neigh_modify>`. Note that walls made of particles are not
  smooth, and frictional history is reset as a particle moves from one
  wall atom to another.

* **Planar and region-based walls:** :doc:`fix wall/gran <fix_wall_gran>`
  creates flat planar walls without needing to define a region. :doc:`fix
  wall/gran/region <fix_wall_gran_region>` instead creates walls from
  the surface of a :doc:`region <region>`, which supports many geometric
  primitive shapes as well as unions and intersections of shapes. Both
  fixes use the same contact sub-models as :doc:`pair_style granular
  <pair_granular>`, and walls can be translated or rotated over time using
  keywords in the fix or in the region.

* **Triangle/line mesh walls:** arbitrary surfaces can be represented by
  a mesh of triangles (or lines in 2d), which interact with particles
  through :doc:`pair_style surf/granular <pair_surf_granular>`. The mesh
  can either be copied to every processor with :doc:`fix surface/global
  <fix_surface_global>`, which is useful for small or coarse meshes, or
  distributed across processors with :doc:`fix surface/local
  <fix_surface_local>`, which allows very large meshes. A description of
  how forces are calculated across connected triangles is found in the
  :doc:`Howto granular surfaces <Howto_granular_surfaces>` page.

Other capabilities
""""""""""""""""""

* **Particle size evolution:** the diameter of particles, along with other
  properties, can be changed during a simulation using :doc:`fix adapt
  <fix_adapt>`. This can be used to model processes such as wear or
  thermal expansion or to grow particles to fill a container. Combined
  with :doc:`fix controller <fix_controller>`, particle growth can be
  adjusted until a target value, such as a pressure, is reached.

* **Global damping:** several fixes apply drag to particles in addition
  to the damping in contact models:

  * :doc:`fix viscous <fix_viscous>` applies a damping force proportional
    to the velocity of a particle
  * :doc:`fix viscous/sphere <fix_viscous_sphere>` applies an analogous
    damping torque proportional to the angular velocity
  * :doc:`fix damping/cundall <fix_damping_cundall>` applies
    velocity-independent damping proportional to the current force and
    torque on a particle
  * :doc:`fix langevin <fix_langevin>` applies velocity-dependent damping
    forces with an optional thermostat and optional damping torques

  These can be used to model simple drag from a surrounding fluid or to
  remove energy from rattlers when preparing packings.

.. _howto_granular_thermal:

* **Thermal integration and heat sources:** by default, most atom styles
  such as :doc:`atom_style sphere <atom_style>` do not store thermal
  quantities. To enable thermal evolution, per-atom temperature and
  heat flow properties must first be added using
  :doc:`fix property/atom <fix_property_atom>`. Temperatures are then
  integrated using :doc:`fix heat/flow <fix_heat_flow>`. Conduction
  between particles requires a heat sub-model (see :ref:`Contact models
  <howto_granular_contact>`). To control the flow of heat into or out of
  the system, the granular wall fixes have a *temperature* keyword to set
  the temperature of a wall, and :doc:`fix add/heat <fix_add_heat>` adds
  or removes heat from atoms in a group at a constant rate or a rate
  that depends on the deviation from a target temperature.

* **Electric fields:** external electric fields can be
  applied to charged particles using :doc:`fix efield <fix_efield>`, or
  using :doc:`fix efield/lepton <fix_efield_lepton>` to define the field
  from an expression for the potential. Field components can be constants
  or variables that vary in time or space.

* **Moving particles and applying forces/torques:** :doc:`fix move
  <fix_move>` prescribes the trajectories of particles, overriding any
  forces or torques. It can also be used to move distributed surface
  triangles from :doc:`fix surface/local <fix_surface_local>`. Forces can
  be added or set using :doc:`fix addforce <fix_addforce>` and :doc:`fix
  setforce <fix_setforce>` and torques using :doc:`fix addtorque/atom
  <fix_addtorque_atom>` and :doc:`fix settorque/atom
  <fix_settorque_atom>`. Particles can be tethered to each other or to
  fixed points using :doc:`fix spring <fix_spring>` and :doc:`fix
  spring/self <fix_spring_self>`.

----------

.. _howto_granular_analytics:

Analytics
^^^^^^^^^

LAMMPS includes many computes which are helpful in a wide range of
scenarios and systems. Computes are only invoked when their data is
requested and do not alter the dynamics of a simulation. In this
section, a few of the more granular-specific computes are listed and
described. However, it is recommended that new users still browse the
list of all :doc:`available computes <Commands_compute>` in LAMMPS as
many of these are still very useful in granular simulations.

Note that per-atom computes, such as those with an */atom* suffix,
calculate values for each atom. For particles constructed from multiple
atoms, such as rigid bodies or bonded clusters, these values describe
individual sub-particles and contacts between atoms in the same body may
be included. Per-particle values can be obtained by summing or averaging
over the atoms of each body, e.g. using :doc:`compute chunk/atom molecule
<compute_chunk_atom>` with :doc:`compute reduce/chunk
<compute_reduce_chunk>`.

* **General computes:** many standard computes are directly useful in
  granular simulations, such as the stress tensor from :doc:`compute
  pressure <compute_pressure>` or :doc:`compute stress/atom
  <compute_stress_atom>` and measures of local order from :doc:`compute
  ackland/atom <compute_ackland_atom>` or :doc:`compute orientorder/atom
  <compute_orientorder_atom>`.

* **Rotational degrees of freedom:** most computes that calculate
  temperature or kinetic energy only account for translational degrees
  of freedom. Rotational contributions are included in :doc:`compute
  erotate/sphere <compute_erotate_sphere>`, :doc:`compute temp/sphere
  <compute_temp_sphere>`, and :doc:`compute temp/asphere
  <compute_temp_asphere>`.

* **Output:** global quantities can be printed to the log file using
  :doc:`thermo_style <thermo_style>` or written to a file using :doc:`fix
  ave/time <fix_ave_time>`. Per-atom and per-contact data can be
  saved using :doc:`dump custom and dump local <dump>`, respectively.
  See the :doc:`Howto output <Howto_output>` page for an overview.

.. _howto_granular_contact_stats:

Particle contact statistics and networks
""""""""""""""""""""""""""""""""""""""""

* **Coordination number:** the number of contacts per particle can be
  calculated using :doc:`compute contact/atom <compute_contact_atom>`,
  which accounts for the finite size of particles, or using
  :doc:`compute coord/atom <compute_coord_atom>` for general
  distance-based coordination. Radial distribution functions can be
  calculated using :doc:`compute rdf <compute_rdf>`.

* **Rattlers:** under-coordinated particles that are not part of a
  mechanically stable network can be identified using :doc:`compute
  rattlers/atom <compute_rattlers_atom>`. The coordination threshold
  depends on the dimension and the active friction modes and is set by
  the user. Like other computes, results can also be used to define a
  dynamic :doc:`group <group>`, for instance to damp rattlers with
  :doc:`fix viscous/sphere <fix_viscous_sphere>`.

* **Fabric tensors and contact networks:** the contact, branch, normal
  force, and tangential force fabric tensors can be calculated using
  :doc:`compute fabric <compute_fabric>`. Per-contact data, such as
  force vectors for rendering force chains, can be calculated using
  :doc:`compute pair/local <compute_pair_local>` and output with
  :doc:`dump local <dump>`.

.. _howto_granular_dynamics:

Particle dynamics
"""""""""""""""""

* **Standard statistics:** velocity auto-correlation functions and mean
  squared displacements can be calculated using :doc:`compute vacf
  <compute_vacf>` and :doc:`compute msd <compute_msd>`.

* **Nonaffine displacements:** :doc:`fix nonaffine/displacement
  <fix_nonaffine_displacement>` calculates a local strain tensor and the
  nonaffine deviations from this tensor, including the D2min metric.
  This is useful to identify features such as shear bands. It is
  implemented as a fix rather than a compute as it must be calculated
  regularly, but it does not affect dynamics.

* **Contact lifetimes:** :doc:`pair tracker <pair_tracker>` records
  details of individual contacts, such as their duration, maximum
  overlap, and where they formed or broke. It does not apply forces and
  is intended to be overlaid on a contact model using :doc:`pair_style
  hybrid/overlay <pair_hybrid>`.

Averaging and coarse-graining results
"""""""""""""""""""""""""""""""""""""

* **Reductions:** per-atom quantities can be reduced to global
  averages, sums, or extrema across a group or region using
  :doc:`compute reduce and reduce/region <compute_reduce>`.

* **Spatial averaging:** per-atom quantities can be binned into
  spatial chunks, such as 1d, 2d, or 3d grids or spherical/cylindrical
  shells, using :doc:`compute chunk/atom <compute_chunk_atom>` and then
  averaged over time using :doc:`fix ave/chunk <fix_ave_chunk>`. For
  grids with many bins, :doc:`fix ave/grid <fix_ave_grid>` distributes
  the grid across processors and may be more efficient.

* **Kernel-based coarse-graining of continuum fields:**
  :doc:`compute continuum/chunk <compute_continuum_chunk>` converts
  discrete particle data into continuum fields such as density, momentum,
  velocity gradients, fabric, stress, and granular temperature using a
  smoothing kernel. Optional boundary corrections are available for
  systems with walls. Results can be averaged over time using :doc:`fix
  ave/time <fix_ave_time>`.

----------

.. _howto_granular_advanced:

Advanced granular modeling
^^^^^^^^^^^^^^^^^^^^^^^^^^

Many applications require more sophisticated representations of
granular materials than monodisperse rigid spheres. This section
describes options for wide size distributions, aspherical shapes,
deformable particles, and coupling to fluids.

.. _howto_granular_dispersity:

Size dispersity
"""""""""""""""

When the ratio of the largest to smallest particle diameter is large,
the default neighbor list and communication algorithms become
inefficient as they must accommodate the largest particles.

* **Multi neighbor lists:** the *multi* style of the :doc:`neighbor
  command <neighbor>` groups atoms into collections, each with its
  own set of bins, such that the cost of finding neighbors scales
  similarly to the cost of computing forces. Collections can be defined
  by atom type or by ranges of particle radii using the *collection/type*
  or *collection/interval* keywords of the :doc:`neigh_modify command
  <neigh_modify>`. The optimal number of collections may require some
  benchmarking.

* **Multi communication:** the *mode multi* and *reduce/multi* options
  of the :doc:`comm_modify command <comm_modify>` limit the distance
  over which ghost atoms are communicated based on their collection.

* **Memory for extreme size ratios:** the *bin/hash* keyword of the
  :doc:`neigh_modify command <neigh_modify>` stores bins in a hash table
  such that empty bins inside large particles do not consume memory.

* **Integration with large size ratios:** the *synchronized_verlet*
  keyword of :doc:`pair_style granular <pair_granular>` corrects
  inconsistencies between the evaluation of forces and positions that
  can cause unphysical behavior when small particles contact much
  larger particles with high friction.

.. _howto_granular_aspherical:

Aspherical shapes
"""""""""""""""""

To simulate aspherical granular particles, there are several options:
using superellipsoids or body particles, or creating clusters of
spherical atoms using either the RIGID or BPM package.

* **Superellipsoids:** The :doc:`ellipsoid atom_style <atom_style>`
  allows each atom to represent an aspherical particle with shapes
  ranging from spheres and ellipsoids to cylinders and blocky cuboids.
  Contact forces are calculated with :doc:`pair_style
  granular/superellipsoid <pair_granular_superellipsoid>` which provides
  a selection of normal, damping, and tangential sub-models. Integration
  is performed using :doc:`fix nve/asphere <fix_nve_asphere>`. Also see
  the :doc:`Howto spherical <Howto_spherical>` page.

* **Body particles:** convex polygons and polyhedra with rounded edges
  and corners can be modeled as :doc:`body style atoms <atom_style>`
  (see the :doc:`Howto body <Howto_body>` page). Contact forces are
  calculated using :doc:`pair_style body/rounded/polygon
  <pair_body_rounded_polygon>` in 2d or :doc:`pair_style
  body/rounded/polyhedron <pair_body_rounded_polyhedron>` and :doc:`pair_style
  body/rounded/polyhedron/granular <pair_body_rounded_polyhedron_granular>`
  in 3d. Body particles are integrated with :doc:`fix nve/body
  <fix_nve_body>` and can interact with walls using :doc:`fix
  wall/body/polygon <fix_wall_body_polygon>`, :doc:`fix
  wall/body/polyhedron <fix_wall_body_polyhedron>`, or :doc:`fix
  wall/body/polyhedron/granular <fix_wall_body_polyhedron_granular>`.

* **Rigid bodies:** :doc:`fix rigid <fix_rigid>` and its variants combine
  an assortment of atoms into a single rigid body, also known as the
  multi-sphere or overlapping spheres approach. Fix rigid is best suited
  for a few large bodies while fix rigid/small is best suited for many
  bodies that are small relative to the processor subdomains. Both can be
  used in the same simulation. Pairs of atoms within the same body can
  be excluded using the *exclude molecule/intra* keyword of the
  :doc:`neigh_modify command <neigh_modify>`. For rigid/small, the
  *ghost/multi* keyword can significantly reduce the number of ghost atoms
  and improve performance such that larger bodies may still be efficiently
  simulated. Note that LAMMPS does not account for overlaps when calculating
  the mass, center of mass, and moments of inertia of a body, so these may
  need to be calculated externally and provided using the *infile* keyword.

* **Other aspherical models:** atoms can also be connected with
  flexible bonds into irregular shapes as described in :ref:`Deformable
  objects <howto_granular_deformable>`. To determine whether rigid or
  bonded clusters are better suited for an application, it is
  recommended that one consider the importance of absolute rigidity
  versus elasticity and benchmark the two options. The relative costs
  can depend on many factors including the size of a body relative to a
  processor's domain (fix rigid performance degrades with very large
  grains), whether bodies are hollow or solid, and the complexity of pair
  force calculations relative to bond force calculations.

.. _howto_granular_deformable:

Deformable objects
""""""""""""""""""

The :doc:`Bonded Particle Model (BPM) package <Howto_bpm>` connects
atoms with bonds to create elastic bodies with optional plasticity
or fracture. Unlike molecular bonds, BPM bonds store a reference state
and can be dissipative and break.

* **Rotational bonds for DEM particles:** :doc:`bond_style bpm/rotational
  <bond_bpm_rotational>` connects finite-size spheres with beam-like bonds
  that resist elongation, shearing, bending, and twisting. This
  reproduces the cohesive beam model or bonded discrete element method
  and is integrated with :doc:`fix nve/bpm/sphere <fix_nve_bpm_sphere>`.
  As this bond style exerts torques, it works in conjunction with
  :doc:`pair granular <pair_granular>` or other similar pair styles that
  operate on finite-size particles.

* **Point-particle spring networks:** a computationally cheaper option
  is to build bodies from point particles connected by springs using
  :doc:`bond_style bpm/spring <bond_bpm_spring>` or :doc:`bond_style
  bpm/spring/plastic <bond_bpm_spring_plastic>`. Since these atoms have
  no rotational degrees of freedom, non-bonded atoms, such as those in
  separate bodies, should interact through a pair style that only
  calculates forces, such as :doc:`pair_style bpm/spring
  <pair_bpm_spring>`, rather than a granular contact model.

* **Peridynamics:** bond-based and state-based peridynamics models are
  available in the BPM package using :doc:`bond_style bpm/peri
  <bond_bpm_peri>` and :doc:`pair_style bpm/peri <pair_bpm_peri>`, in
  addition to the original :doc:`PERI package <Howto_peri>`.

Fluid coupling
""""""""""""""

LAMMPS offers several options to couple granular particles to a
surrounding fluid, ranging from effective drag forces to explicit fluid
solvers.

* **Effective drag forces:** :doc:`fix viscous <fix_viscous>` and
  :doc:`fix viscous/sphere <fix_viscous_sphere>` apply drag forces and
  torques proportional to the velocity and angular velocity of a
  particle, which can reproduce Stokes drag. Radius-dependent drag can
  also be defined using per-atom variables in :doc:`fix addforce
  <fix_addforce>` and :doc:`fix addtorque/atom <fix_addtorque_atom>`,
  and a nonlinear drag correlation for larger Reynolds numbers is
  available in :doc:`fix viscous/nonlinear <fix_viscous_nonlinear>`.

* **Lubrication forces:** pairwise hydrodynamic interactions between
  particles can be included using :doc:`pair_style lubricate
  <pair_lubricate>` or :doc:`pair_style lubricateU <pair_lubricateU>`.

* **Multi-particle collision dynamics:** the SRD package implements
  stochastic rotation dynamics, also known as multi-particle collision
  dynamics (MPCD), using :doc:`fix srd <fix_srd>`. The fluid is
  represented by lightweight point particles which do not interact with
  each other. Instead, they move ballistically and are periodically
  binned on a grid where their velocities are randomly rotated about the
  local mean velocity, capturing momentum transfer and thermal
  fluctuations. Fluid particles collide with large granular particles,
  which can be spheres, ellipsoids, line segments, triangles, or rigid
  bodies, transferring momentum in two-way coupled simulations. The
  *collision* keyword selects either *slip* collisions, which only exert
  forces, or *noslip* collisions, which also exert torques on the
  granular particles. Fluid particles can also
  be confined by flat walls using :doc:`fix wall/srd <fix_wall_srd>`.

* **Other explicit fluids:** smoothed particle hydrodynamics coupled to
  bonded atoms is available in the :doc:`RHEO package <Howto_rheo>`, and
  the Lattice-Boltzmann method is available with :doc:`fix lb/fluid
  <fix_lb_fluid>`.

* **Coupling to external codes:** LAMMPS can be run as a library and
  coupled to external fluid solvers, see the :doc:`Howto couple
  <Howto_couple>` and :doc:`Howto library <Howto_library>` pages.

----------

.. _howto_granular_computational:

Computational considerations
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Load balancing
""""""""""""""

Granular simulations often have strongly nonuniform particle
distributions, for instance particles settling under gravity or
filling a hopper, which can leave some processors with far more work
than others.

* **Static decomposition:** the :doc:`processors command <processors>`
  controls how processors are arranged into a grid of subdomains. For
  instance, a shallow granular bed can be decomposed using a grid that
  is only a single processor deep along its height.

* **Balancing:** the :doc:`balance command <balance>` or, for systems
  that evolve over time, :doc:`fix balance <fix_balance>` can be used to
  adjust the domain decomposition to balance the number of atoms,
  and therefore the computational load, on each processor. The *shift*
  style adjusts the planes between processors in a regular grid while
  the *rcb* style recursively bisects the simulation box into tiles,
  which requires :doc:`comm_style tiled <comm_style>`. For instance, in a
  simulation of a conical hopper, load balancing might increase the
  domain size for processors assigned to the bottom of the cone to avoid
  idle time.

.. _howto_granular_acceleration:

Acceleration
""""""""""""

* **Accelerator packages:** LAMMPS includes several :doc:`accelerator
  packages <Speed_packages>`, including the :doc:`OPENMP package
  <Speed_omp>` for multithreading on CPUs and the :doc:`KOKKOS package
  <Speed_kokkos>` for CPUs and GPUs. Accelerated granular-relevant styles
  include the :doc:`gran/* pair styles <pair_gran>`, :doc:`fix wall/gran
  <fix_wall_gran>`, :doc:`fix wall/gran/region <fix_wall_gran_region>`,
  :doc:`fix rigid/small <fix_rigid>`, and many integrators and
  box-deformation fixes. Available accelerated variants are indicated
  by letters in the :doc:`Commands_fix` and :doc:`Commands_pair` pages.
