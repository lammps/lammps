.. index:: kspace_style ewald
.. index:: kspace_style ewald/gpu
.. index:: kspace_style ewald/dipole
.. index:: kspace_style ewald/dipole/spin
.. index:: kspace_style ewald/disp
.. index:: kspace_style ewald/disp/dipole
.. index:: kspace_style ewald/omp
.. index:: kspace_style ewald/electrode
.. index:: kspace_style ewald/grav
.. index:: kspace_style esp
.. index:: kspace_style pppm
.. index:: kspace_style pppm/kk
.. index:: kspace_style pppm/omp
.. index:: kspace_style pppm/gpu
.. index:: kspace_style pppm/intel
.. index:: kspace_style pppm/cg
.. index:: kspace_style pppm/grav
.. index:: kspace_style pppm/dielectric
.. index:: kspace_style pppm/dipole
.. index:: kspace_style pppm/dipole/spin
.. index:: kspace_style pppm/disp
.. index:: kspace_style pppm/disp/omp
.. index:: kspace_style pppm/disp/tip4p
.. index:: kspace_style pppm/disp/tip4p/omp
.. index:: kspace_style pppm/disp/intel
.. index:: kspace_style pppm/disp/dielectric
.. index:: kspace_style pppm/cg/omp
.. index:: kspace_style pppm/stagger
.. index:: kspace_style pppm/tip4p
.. index:: kspace_style pppm/tip4p/kk
.. index:: kspace_style pppm/tip4p/omp
.. index:: kspace_style pppm/xtb
.. index:: kspace_style pppm/tip4p/xtb
.. index:: kspace_style pppm/electrode
.. index:: kspace_style pppm/electrode/intel
.. index:: kspace_style pppm/rk
.. index:: kspace_style msm
.. index:: kspace_style msm/omp
.. index:: kspace_style msm/cg
.. index:: kspace_style msm/cg/omp
.. index:: kspace_style msm/dielectric
.. index:: kspace_style scafacos
.. index:: kspace_style zero

kspace_style command
====================

Syntax
""""""

.. code-block:: LAMMPS

   kspace_style style value

* style = *none* or *ewald* or ewald/gpu or *ewald/dipole* or *ewald/dipole/spin* or *ewald/disp* or *ewald/disp/dipole* or *ewald/omp* or *ewald/electrode* or *ewald/grav* or *pppm* or *pppm/cg* or *pppm/grav* or *pppm/disp* or *pppm/tip4p* or *pppm/xtb* or *pppm/tip4p/xtb* or *pppm/stagger* or *pppm/disp/tip4p* or *pppm/gpu* or *pppm/intel* or *pppm/disp/intel* or *pppm/kk* or *pppm/omp* or *pppm/cg/omp* or *pppm/disp/tip4p/omp* or *pppm/tip4p/kk* or *pppm/tip4p/omp* or *pppm/dielectric* or *pppm/disp/dielectric* or *pppm/electrode* or *pppm/electrode/intel* or *pppm/rk* or *msm* or *msm/cg* or *msm/omp* or *msm/cg/omp* or *msm/dielectric* or *scafacos* or *zero*

  .. parsed-literal::

       *none* value = none
       *ewald* value = accuracy
         accuracy = desired relative error in forces
       *ewald/gpu* value = accuracy
         accuracy = desired relative error in forces
       *ewald/dipole* value = accuracy
         accuracy = desired relative error in forces
       *ewald/dipole/spin* value = accuracy
         accuracy = desired relative error in forces
       *ewald/disp* value = accuracy
         accuracy = desired relative error in forces
       *ewald/disp/dipole* value = accuracy
         accuracy = desired relative error in forces
       *ewald/omp* value = accuracy
         accuracy = desired relative error in forces
       *ewald/electrode* value = accuracy
         accuracy = desired relative error in forces
       *ewald/grav* value = accuracy
         accuracy = desired relative error in forces
       *esp* value1 value2 = splitting_accuracy spreading_accuracy
          splitting_accuracy = desired relative error in forces from kernel splitting part
          spreading_accuracy = desired relative error in forces from charge spreading part (optional)
       *pppm* value = accuracy
         accuracy = desired relative error in forces
       *pppm/cg* values = accuracy (smallq)
         accuracy = desired relative error in forces
         smallq = cutoff for charges to be considered (optional) (charge units)
       *pppm/grav* value = accuracy
         accuracy = desired relative error in forces
       *pppm/dipole* value = accuracy
         accuracy = desired relative error in forces
       *pppm/dipole/spin* value = accuracy
         accuracy = desired relative error in forces
       *pppm/disp* value = accuracy
         accuracy = desired relative error in forces
       *pppm/tip4p* value = accuracy
         accuracy = desired relative error in forces
       *pppm/xtb* value = accuracy
         accuracy = desired relative error in forces
       *pppm/tip4p/xtb* value = accuracy
         accuracy = desired relative error in forces
       *pppm/disp/tip4p* value = accuracy
         accuracy = desired relative error in forces
       *pppm/gpu* value = accuracy
         accuracy = desired relative error in forces
       *pppm/intel* value = accuracy
         accuracy = desired relative error in forces
       *pppm/disp/intel* value = accuracy
         accuracy = desired relative error in forces
       *pppm/kk* value = accuracy
         accuracy = desired relative error in forces
       *pppm/omp* value = accuracy
         accuracy = desired relative error in forces
       *pppm/cg/omp* values = accuracy (smallq)
         accuracy = desired relative error in forces
         smallq = cutoff for charges to be considered (optional) (charge units)
       *pppm/disp/omp* value = accuracy
         accuracy = desired relative error in forces
       *pppm/tip4p/omp* value = accuracy
         accuracy = desired relative error in forces
       *pppm/disp/tip4p/omp* value = accuracy
         accuracy = desired relative error in forces
       *pppm/stagger* value = accuracy
         accuracy = desired relative error in forces
       *pppm/dielectric* value = accuracy
         accuracy = desired relative error in forces
       *pppm/disp/dielectric* value = accuracy
         accuracy = desired relative error in forces
       *pppm/electrode* value = accuracy
         accuracy = desired relative error in forces
       *pppm/electrode/intel* value = accuracy
         accuracy = desired relative error in forces
       *pppm/rk* value = accuracy
         accuracy = desired relative error in forces
       *msm* value = accuracy
         accuracy = desired relative error in forces
       *msm/cg* value = accuracy (smallq)
         accuracy = desired relative error in forces
         smallq = cutoff for charges to be considered (optional) (charge units)
       *msm/omp* value = accuracy
         accuracy = desired relative error in forces
       *msm/cg/omp* value = accuracy (smallq)
         accuracy = desired relative error in forces
         smallq = cutoff for charges to be considered (optional) (charge units)
       *msm/dielectric* value = accuracy
         accuracy = desired relative error in forces
       *scafacos* values = method accuracy
         method = fmm or p2nfft or p3m or ewald or direct
         accuracy = desired relative error in forces
       *zero* value = accuracy
         accuracy = desired relative error in forces

Examples
""""""""

.. code-block:: LAMMPS

   kspace_style esp 1.0e-4
   kspace_style pppm 1.0e-4
   kspace_style pppm/cg 1.0e-5 1.0e-6
   kspace_style msm 1.0e-4
   kspace_style ewald/grav 1.0e-8
   kspace_style pppm/grav 1.0e-6
   kspace_style scafacos fmm 1.0e-4
   kspace_style none
   kspace_style zero 1.0e-6

Used in input scripts:

   .. parsed-literal::

      examples/peptide/in.peptide
      examples/PACKAGES/kspace_grav/in.jeans
      examples/PACKAGES/kspace_grav/in.jeans_pppm
      examples/PACKAGES/kspace_grav/in.fewbody

Description
"""""""""""

Define a long-range solver for LAMMPS to use each timestep to compute
long-range Coulombic interactions or long-range :math:`1/r^6` interactions.
Most of the long-range solvers perform their computation in K-space,
hence the name of this command.

When such a solver is used in conjunction with an appropriate pair
style, the cutoff for Coulombic or :math:`1/r^N` interactions is effectively
infinite.  If the Coulombic case, this means each charge in the system
interacts with charges in an infinite array of periodic images of the
simulation domain.

Note that using a long-range solver requires use of a matching :doc:`pair style <pair_style>` to perform consistent short-range pairwise
calculations.  This means that the name of the pair style contains a
matching keyword to the name of the KSpace style, as in this table:

+----------------------+-----------------------+
| Pair style           | KSpace style          |
+----------------------+-----------------------+
| coul/long            | ewald or pppm         |
+----------------------+-----------------------+
| coul/esp             | esp                   |
+----------------------+-----------------------+
| coul/msm             | msm                   |
+----------------------+-----------------------+
| lj/long or buck/long | disp (for dispersion) |
+----------------------+-----------------------+
| tip4p/long           | tip4p                 |
+----------------------+-----------------------+
| dipole/long          | dipole                |
+----------------------+-----------------------+

----------

The *ewald* style performs a standard Ewald summation as described in
any solid-state physics text.

.. versionadded:: 4Jul2026

The *ewald/gpu* style is a GPU-accelerated version of the *ewald* style.
Unlike *pppm/gpu*, it requires no FFTs and therefore avoids the
bandwidth-intensive grid communication of the PPPM method, which makes
it competitive with *pppm/gpu* for smaller system sizes despite the less
favorable scaling of the Ewald method with system size.  The
reciprocal-space structure factors, per-atom forces, and per-atom energy
and virial are computed on the device; only the small structure-factor
vector is reduced across MPI ranks on the host.  Non-orthogonal
(triclinic) simulation boxes are not supported.  For best accuracy the
*mixed* or *double* precision builds of the GPU package are recommended;
the *single* precision build is not recommended for the Ewald summation
because of round-off in the structure-factor sums.

The *ewald/disp* style adds a long-range dispersion sum option for
:math:`1/r^6` potentials and is useful for simulation of interfaces
:ref:`(In 't Veld) <Veld>`.  It also performs standard Coulombic Ewald summations,
but in a more efficient manner than the *ewald* style.  The :math:`1/r^6`
capability means that Lennard-Jones or Buckingham potentials can be
used without a cutoff, i.e. they become full long-range potentials.

The *ewald/disp/dipole* style can also be used with point-dipoles, see
:ref:`(Toukmaji) <Toukmaji>`.

The *ewald/dipole* style adds long-range standard Ewald summations
for dipole-dipole interactions, see :ref:`(Toukmaji) <Toukmaji>`.

The *ewald/dipole/spin* style adds long-range standard Ewald
summations for magnetic dipole-dipole interactions between
magnetic spins.

.. versionadded:: 30Dec2026

The *ewald/grav* style performs an Ewald summation for Newtonian gravity
between point masses in a periodic system :ref:`(Hernquist)
<kspaceHernquist1991>`.  It must be used with :doc:`pair_style grav/long
<pair_grav_long>`, which computes the real-space part and sets the
gravitational constant G.  The masses of the atoms take the place of the
charges, so the atoms do not need a charge, and the interaction is
attractive.  Per-atom masses are required, either from the atom style
or from :doc:`fix property/atom rmass ghost yes <fix_property_atom>`.
Per-type masses are not used.  The :doc:`dielectric <dielectric>` command
has no effect on this style.

Since all masses are positive, the system always has a net "charge",
the total mass M.  As in comoving cosmological simulations, the masses
move in a uniform negative background of the same total mass, which
makes the periodic problem well defined.  The background contributes
the constant energy :math:`G \pi M^2 / (2 \alpha^2 V)`, where
:math:`\alpha` is the Ewald splitting parameter and V the volume, and
it contributes to the pressure.  Both are included.  The accuracy is
relative to the force between two unit masses at unit distance, G in
the current units.

.. versionadded:: 30Dec2026

The *pppm/grav* style is the particle-particle particle-mesh (PPPM)
version of *ewald/grav*.  It computes the same interaction, including
the uniform background and its contribution to the pressure, but scales
better with the number of atoms (as N log N), as discussed below for
*pppm*.  It must also be used with :doc:`pair_style grav/long
<pair_grav_long>`, and supports the same :doc:`kspace_modify
<kspace_modify>` options as *pppm*, e.g. *mesh*, *order*, *gewald*,
and *diff*, except *slab*.

----------

The *esp* style implements the Ewald Summation with Prolates (ESP) method
:ref:`(Liang2025) <Liang2025>`, a fast Ewald-summation approach that can reduce
the cost of long-range electrostatics compared to PPPM and PME. Without
any loss of accuracy, ESP alters the fast Ewald pipeline in two places.
First, for kernel splitting it uses prolate spheroidal wave functions (PSWFs)
instead of Gaussians, which, thanks to the optimal concentration of PSWFs
among band-limited functions, significantly reduces the required Fourier grid.
With everything else equal, the FFT length drops by about a factor of two
per dimension at high accuracy (:math:`\approx 8\times` in 3D). The residual
kernel also vanishes at the real-space cutoff, eliminating any need for an
"energy shift." Second, for particle-mesh operations ESP employs PSWFs in
place of the B-splines used by PPPM. For comparable accuracy without k-space
upsampling, PSWFs require fewer neighboring grid points (e.g., :math:`\approx 8` vs :math:`\approx 12`
for five-digit accuracy). In contrast, PPPM solvers typically sets the spreading/interpolation
order to order:math:`=5`, which forces substantial Fourier-space upsampling.
Consequently, at the same cutoff radius, it often needs a much larger FFT grid, whereas ESP
achieves similar accuracy with far shorter transforms, yielding roughly a sixfold
reduction in FFT length when other parameters are held fixed.

----------

The *pppm* style invokes a particle-particle particle-mesh solver
:ref:`(Hockney) <Hockney>` which maps atom charge to a 3d mesh, uses 3d FFTs
to solve Poisson's equation on the mesh, then interpolates electric
fields on the mesh points back to the atoms.  It is closely related to
the particle-mesh Ewald technique (PME) :ref:`(Darden) <Darden>` used in
AMBER and CHARMM.  The cost of traditional Ewald summation scales as
:math:`N^{\frac{3}{2}}` where :math:`N` is the number of atoms in the system.  The PPPM solver
scales as :math:`N \log{N}` due to the FFTs, so it is almost always a faster
choice :ref:`(Pollock) <Pollock>`.

The *pppm/cg* style is identical to the *pppm* style except that it
has an optimization for systems where most particles are uncharged.
Similarly the *msm/cg* style implements the same optimization for *msm*\ .
The optional *smallq* argument defines the cutoff for the absolute
charge value which determines whether a particle is considered charged
or not.  Its default value is 1.0e-5.

The *pppm/dipole* style invokes a particle-particle particle-mesh solver
for dipole-dipole interactions, following the method of :ref:`(Cerda) <Cerda2008>`.
When charges are present in the system, charge-charge and charge-dipole
interactions are also computed.

The *pppm/dipole/spin* style invokes a particle-particle particle-mesh solver
for magnetic dipole-dipole interactions between magnetic spins.

The *pppm/tip4p* style is identical to the *pppm* style except that it
adds a charge at the massless fourth site in each TIP4P water molecule.
It should be used with :doc:`pair styles <pair_style>` with a
*tip4p/long* in their style name.

.. versionadded:: 2Sep2026

The *pppm/xtb* and *pppm/tip4p/xtb* styles provide the corresponding
PPPM electrostatics together with the source-to-sensor potential projection
required by :doc:`fix qmmm/xtb <fix_qmmm_xtb>`.  They are part of the
QMMM-XTB package and are intended for use with that fix.  Other calculations
performed by these styles are inherited from *pppm* and *pppm/tip4p*,
respectively.

The *pppm/stagger* style performs calculations using two different
meshes, one shifted slightly with respect to the other.  This can
reduce force aliasing errors and increase the accuracy of the method
for a given mesh size.  Or a coarser mesh can be used for the same
target accuracy, which saves CPU time.  However, there is a trade-off
since FFTs on two meshes are now performed which increases the
computation required.  See :ref:`(Cerutti) <Cerutti>`, :ref:`(Neelov) <Neelov>`,
and :ref:`(Hockney) <Hockney>` for details of the method.

For high relative accuracy, using staggered PPPM allows the mesh size
to be reduced by a factor of 2 in each dimension as compared to
regular PPPM (for the same target accuracy).  This can give up to a 4x
speedup in the KSpace time (8x less mesh points, 2x more expensive).
However, for low relative accuracy, the staggered PPPM mesh size may
be essentially the same as for regular PPPM, which means the method
will be up to 2x slower in the KSpace time (simply 2x more expensive).
For more details and timings, see the :doc:`Speed tips <Speed_tips>` doc
page.

.. note::

   Using *pppm/stagger* may not give the same increase in the
   accuracy of energy and pressure as it does in forces, so some caution
   must be used if energy and/or pressure are quantities of interest,
   such as when using a barostat.

----------

The *pppm/disp* and *pppm/disp/tip4p* styles add a mesh-based long-range
dispersion sum option for 1/r\^6 potentials :ref:`(Isele-Holder) <Isele-Holder2012>`,
similar to the *ewald/disp* style. The 1/r\^6 capability means
that Lennard-Jones or Buckingham potentials can be used without a cutoff,
i.e. they become full long-range potentials.

For these styles, you will possibly want to adjust the default choice
of parameters by using the :doc:`kspace_modify <kspace_modify>` command.
This can be done by either choosing the Ewald and grid parameters, or
by specifying separate accuracies for the real and kspace
calculations. When not making any settings, the simulation will stop
with an error message. Further information on the influence of the
parameters and how to choose them is described in
:ref:`(Isele-Holder) <Isele-Holder2012>`,
:ref:`(Isele-Holder2) <Isele-Holder2013>` and the :doc:`Howto dispersion <Howto_dispersion>` doc page.

----------

.. versionadded:: 4Jul2026

The *pppm/rk* kspace style is a variant of *pppm* designed for a
heterogeneous multicore pppm computation of long-range forces.  The
heterogeneity is in the sense that the MPI communicator is partitioned
into two classes of MPI processes. Thus, the use of *pppm/rk* requires
the use of the command line `-partition` option.  E.g.,

.. code-block:: LAMMPS

  mpirun -n 100 lmp -partition 96 4 -in in.somescript

The R-process class of processes primarily computes the short-range
forces and atom-wise updates, the latter of which includes the
accumulation of charge densities.  In the above command-line example,
there would be 96 R-processes and 4 K-processes.  The K-process class is
mainly responsible for solving the Poisson equations with 3d FFT.  The
number of K-processes divides the number of R-processes, and the total
number of processes is furthermore partitioned orthogonally into
inter-RK blocks (as seen also in the `VerletSplit` class).  Each
inter-RK block communicator has one representative K process, with the
rest of the processes being R processes.

The *pppm/rk* kspace style must be paired with an analogous *rk* type
run style, e.g., :doc:`verlet/split/rk <run_style>`.  An error is
generated otherwise. Also, *pppm/rk* does not currently support
group/group computation (`group_group_enable==0`).

This approach is based on the enhanced baseline decomposition of
:ref:`(Dandurand) <kspaceDandurand2025>` and works cited within.

----------

.. note::

   All of the PPPM styles can be used with single-precision FFTs by
   using the compiler switch -DFFT_SINGLE for the FFT_INC setting in
   your low-level Makefile.  This setting also changes some of the PPPM
   operations (e.g. mapping charge to mesh and interpolating electric
   fields to particles) to be performed in single precision.  This
   option can speed-up long-range calculations, particularly in parallel
   or on GPUs.  The use of the -DFFT_SINGLE flag is discussed on the
   :doc:`Build settings <Build_settings>` doc page. MSM does not
   currently support the -DFFT_SINGLE compiler switch.

----------

The *electrode* styles add methods that are required for the constant potential
method implemented in :doc:`fix electrode/* <fix_electrode>`.  The styles
*ewald/electrode*, *pppm/electrode* and *pppm/electrode/intel* are available.
These styles do not support the `kspace_modify slab nozforce` command.

----------

The *msm* style invokes a multi-level summation method MSM solver,
:ref:`(Hardy) <Hardy2006>` or :ref:`(Hardy2) <Hardy2009>`, which maps atom charge
to a 3d mesh, and uses a multi-level hierarchy of coarser and coarser
meshes on which direct Coulomb solvers are done.  This method does not
use FFTs and scales as :math:`N`. It may therefore be faster than the other
K-space solvers for relatively large problems when running on large
core counts. MSM can also be used for non-periodic boundary conditions
and for mixed periodic and non-periodic boundaries.

MSM is most competitive versus Ewald and PPPM when only relatively
low accuracy forces, about 1e-4 relative error or less accurate,
are needed. Note that use of a larger Coulombic cutoff (i.e. 15
Angstroms instead of 10 Angstroms) provides better MSM accuracy for
both the real space and grid computed forces.

Currently calculation of the full pressure tensor in MSM is expensive.
Using the :doc:`kspace_modify <kspace_modify>` *pressure/scalar yes*
command provides a less expensive way to compute the scalar pressure
(Pxx + Pyy + Pzz)/3.0. The scalar pressure can be used, for example,
to run an isotropic barostat. If the full pressure tensor is needed,
then calculating the pressure at every timestep or using a fixed
pressure simulation with MSM will cause the code to run slower.

----------

The *scafacos* style is a wrapper on the `ScaFaCoS Coulomb solver
library <http://www.scafacos.de/>`_ which provides a variety of solver
methods which can be used with LAMMPS.  The paper by :ref:`(Sutmann2)
<Sutmann2014>` gives an overview of ScaFaCoS.

ScaFaCoS was developed by a consortium of German research facilities
with a BMBF (German Ministry of Science and Education) funded project
in 2009-2012. Participants of the consortium were the Universities of
Bonn, Chemnitz, Stuttgart, and Wuppertal as well as the
Forschungszentrum Juelich.

The library is available for download at "http://www.scafacos.de/" or can
be cloned from the git-repository
"https://github.com/scafacos/scafacos".

In order to use this KSpace style, you must download and build the
ScaFaCoS library, then build LAMMPS with the SCAFACOS package
installed package which links LAMMPS to the ScaFaCoS library.
See details on :ref:`this page <SCAFACOS>`.

.. note::

   Unlike other KSpace solvers in LAMMPS, ScaFaCoS computes all
   Coulombic interactions, both short- and long-range.  Thus you should
   NOT use a Coulombic pair style when using kspace_style scafacos.  This
   also means the total Coulombic energy (short- and long-range) will be
   tallied for :doc:`thermodynamic output <thermo_style>` command as part
   of the *elong* keyword; the *ecoul* keyword will be zero.

.. note::

   See the current restriction below about use of ScaFaCoS in
   LAMMPS with molecular charged systems or the TIP4P water model.

The specified *method* determines which ScaFaCoS algorithm is used.
These are the ScaFaCoS methods currently available from LAMMPS:

* *fmm* = Fast Multi-Pole method
* *p2nfft* = FFT-based Coulomb solver
* *ewald* = Ewald summation
* *direct* = direct O(N\^2) summation
* *p3m* = PPPM

We plan to support additional ScaFaCoS solvers from LAMMPS in the
future.  For an overview of the included solvers, refer to
:ref:`(Sutmann) <Sutmann2013>`

The specified *accuracy* is similar to the accuracy setting for other
LAMMPS KSpace styles, but is passed to ScaFaCoS, which can interpret
it in different ways for different methods it supports.  Within the
ScaFaCoS library the *accuracy* is treated as a tolerance level
(either absolute or relative) for the chosen quantity, where the
quantity can be either the Columic field values, the per-atom Columic
energy or the total Columic energy.  To select from these options, see
the :doc:`kspace_modify scafacos accuracy <kspace_modify>` doc page.

The :doc:`kspace_modify scafacos <kspace_modify>` command also explains
other ScaFaCoS options currently exposed to LAMMPS.

----------

.. versionadded:: 12Jun2025

The *zero* style does not do any calculations, but is compatible
with all pair styles that require some version of a kspace style.
The accuracy argument is required for some internal calculations
but has no impact of forces or energy, since those will always
be zero.

----------

The specified *accuracy* determines the relative RMS error in per-atom
forces calculated by the long-range solver.  It is set as a
dimensionless number, relative to the force that two unit point
charges (e.g. 2 monovalent ions) exert on each other at a distance of
1 Angstrom.  This reference value was chosen as representative of the
magnitude of electrostatic forces in atomic systems.  Thus an accuracy
value of 1.0e-4 means that the RMS error will be a factor of 10000
smaller than the reference force.

The accuracy setting is used in conjunction with the pairwise cutoff
to determine the number of K-space vectors for style *ewald* or the
grid size for style *esp*, *pppm* or *msm*\ .

For style *esp*, one accuracy value requests the overall relative
force accuracy and is used as the PSWF kernel-splitting target.
LAMMPS applies a tighter internal default to the PSWF
spreading/interpolation target so that the automatically selected FFT
grid and stencil order meet the requested accuracy.  A second value can
be specified to set the spreading/interpolation target explicitly.

Note that styles *esp* and *pppm* only computes the grid size at the beginning of
a simulation, so if the length or triclinic tilt of the simulation
cell increases dramatically during the course of the simulation, the
accuracy of the simulation may degrade.  Likewise, if the
:doc:`kspace_modify slab <kspace_modify>` option is used with
shrink-wrap boundaries in the z-dimension, and the box size changes
dramatically in z.  For example, for a triclinic system with all three
tilt factors set to the maximum limit, the PPPM grid should be
increased roughly by a factor of 1.5 in the y direction and 2.0 in the
z direction as compared to the same system using a cubic orthogonal
simulation cell.  One way to handle this issue if you have a long
simulation where the box size changes dramatically, is to break it
into shorter simulations (multiple :doc:`run <run>` commands).  This
works because the grid size is re-computed at the beginning of each
run.  Another way to ensure the described accuracy requirement is met
is to run a short simulation at the maximum expected tilt or length,
note the required grid size, and then use the
:doc:`kspace_modify <kspace_modify>` *mesh* command to manually set the
ESP/PPPM grid size to this value for the long run.  The simulation then
will be "too accurate" for some portion of the run.

RMS force errors in real space for *ewald* and *pppm* are estimated
using equation 18 of :ref:`(Kolafa) <Kolafa>`, which is also referenced as
equation 9 of :ref:`(Petersen2) <Petersen>`. RMS force errors in K-space for
*ewald* are estimated using equation 11 of :ref:`(Petersen2) <Petersen>`,
which is similar to equation 32 of :ref:`(Kolafa) <Kolafa>`. RMS force
errors in K-space for *pppm* are estimated using equation 38 of
:ref:`(Deserno) <Deserno>`. RMS force errors for *msm* are estimated
using ideas from chapter 3 of :ref:`(Hardy) <Hardy2006>`, with equation 3.197
of particular note. When using *msm* with non-periodic boundary
conditions, it is expected that the error estimation will be too
pessimistic. RMS force errors for dipoles when using *ewald/disp*
or *ewald/dipole* are estimated using equations 33 and 46 of
:ref:`(Wang3) <Wang>`. The RMS force errors for *pppm/dipole* are estimated
using the equations in :ref:`(Cerda) <Cerda2008>`.

See the :doc:`kspace_modify <kspace_modify>` command for additional
options of the K-space solvers that can be set, including a *force*
option for setting an absolute RMS error in forces, as opposed to a
relative RMS error.

----------

.. include:: accel_styles.rst

.. note::

  For the GPU package, the *pppm/gpu* style performs charge assignment
  and force interpolation calculations on the GPU.  These processes
  are performed either in single or double precision, depending on
  whether the -DFFT_SINGLE setting was specified in your low-level
  Makefile, as discussed above.  The FFTs themselves are still
  calculated on the CPU.  If *pppm/gpu* is used with a GPU-enabled
  pair style, part of the PPPM calculation can be performed
  concurrently on the GPU while other calculations for non-bonded and
  bonded force calculation are performed on the CPU.

.. note::

  For the KOKKOS package, the *pppm/kk* style performs charge
  assignment and force interpolation calculations, along with the FFTs
  themselves, on the GPU or (optionally) threaded on the CPU when
  using OpenMP and FFTW3. The specific FFT library is selected using
  the FFT_KOKKOS CMake parameter. See the
  :doc:`Build settings <Build_settings>` doc page for how to select a
  3rd-party FFT library.

  The *pppm/tip4p/kk* style performs the same on-device work for TIP4P
  systems: the off-atom M (massless charge) site is located, the charge
  is mapped to the grid from that site, and the resulting force and
  per-atom energy/virial are redistributed back onto the O atom and its
  two H atoms, all in device kernels. Like *pppm/kk* it requires
  *newton on* and does not (yet) support *kspace_modify diff ad* or
  triclinic (non-orthogonal) boxes; use the non-accelerated
  *pppm/tip4p* style for those cases.

----------

Restrictions
""""""""""""

Note that the long-range electrostatic solvers in LAMMPS assume conducting
metal (tinfoil) boundary conditions for both charge and dipole
interactions. Vacuum boundary conditions are not currently supported.

The *ewald/disp*, *ewald*, *esp*, *pppm*, *pppm/disp*, and *msm* styles
support non-orthogonal (triclinic symmetry) simulation boxes. However,
triclinic simulation cells may not yet be supported by all suffix
versions of these styles.

The *ewald/grav* and *pppm/grav* styles support triclinic simulation
boxes (*pppm/grav* only with the default *diff ik*), but not the
:doc:`kspace_modify <kspace_modify>` *slab* option, nor
:doc:`compute group/group <compute_group_group>` with the *kspace*
keyword.  They require :doc:`pair_style grav/long <pair_grav_long>`
and per-atom masses.  The total mass that enters the background terms
is recomputed at the start of each run, when the number of atoms
changes, and when :doc:`fix adapt <fix_adapt>` changes the particle
diameters with its *mass* option enabled.  Other changes of the masses
of existing atoms during a run are not detected.

The *pppm/xtb* and *pppm/tip4p/xtb* styles currently require an orthorhombic
simulation box, as does :doc:`fix qmmm/xtb <fix_qmmm_xtb>`.

.. versionchanged:: 2Sep2026

The *pppm/cg/omp* style now supports triclinic simulation boxes in the
same way as the *pppm/cg* and *pppm/omp* styles.

.. versionchanged:: 4Jul2026

Triclinic (non-orthogonal) box support was added to the *pppm/disp*
style and its *pppm/disp/tip4p*, *pppm/disp/omp*, and
*pppm/disp/tip4p/omp* variants.  It requires *ik* differentiation (the
default; the :doc:`kspace_modify <kspace_modify>` *diff ad* option is not
supported together with a triclinic box).  The :doc:`kspace_modify
<kspace_modify>` *slab* correction is supported for a triclinic box only
in the EW3DC *volfactor* form and only with an *xy* tilt (xz = yz = 0, so
the slab normal remains the z axis); *slab nozforce* and *slab ew2d* are
not available for a triclinic box.  For the *tip4p* variants the slab
correction is not (yet) available together with a triclinic box, and (as
for all TIP4P styles) the communication cutoff must be large enough to
reconstruct the M-site, see the :doc:`TIP4P howto <Howto_tip4p>`.

Most of the base kspace styles are part of the KSPACE package.  They are
only enabled if LAMMPS was built with that package.  See the :doc:`Build
package <Build_package>` page for more info.

The *msm/dielectric* and *pppm/dielectric* kspace styles are part of the
DIELECTRIC package. They are only enabled if LAMMPS was built with
that package **and** the KSPACE package.  See the :doc:`Build package
<Build_package>` page for more info.

For MSM, a simulation must be 3d and one can use any combination of
periodic, non-periodic, but not shrink-wrapped boundaries (specified
using the :doc:`boundary <boundary>` command).

For Ewald, ESP and PPPM, a simulation must be 3d and periodic in all
dimensions.  The only exception is if the slab option is set with
:doc:`kspace_modify <kspace_modify>`, in which case the xy dimensions
must be periodic and the z dimension must be non-periodic.

The scafacos KSpace style will only be enabled if LAMMPS is built with
the SCAFACOS package.  See the :doc:`Build package <Build_package>`
doc page for more info.

The use of ScaFaCos in LAMMPS does not yet support molecular charged
systems where the short-range Coulombic interactions between atoms in
the same bond/angle/dihedral are weighted by the
:doc:`special_bonds <special_bonds>` command.  Likewise it does not
support the "TIP4P water style" where a fictitious charge site is
introduced in each water molecule.
Finally, the methods *p3m* and *ewald* do not support computing the
virial, so this contribution is not included.

Related commands
""""""""""""""""

:doc:`kspace_modify <kspace_modify>`, :doc:`pair_style lj/cut/coul/esp <pair_lj_cut_coul>`, :doc:`pair_style lj/cut/coul/long <pair_lj_cut_coul>`, :doc:`pair_style lj/charmm/coul/long <pair_charmm>`, :doc:`pair_style lj/long/coul/long <pair_lj_long>`, :doc:`pair_style buck/coul/long <pair_buck>`, :doc:`pair_style grav/long <pair_grav_long>`

Default
"""""""

.. code-block:: LAMMPS

   kspace_style none

----------

.. _kspaceDandurand2025:

**(Dandurand)** Dandurand, Vandierendonck, de Supinski, 39th IEEE IPDPS,
June 3-7, (2025).

.. _Darden:

**(Darden)** Darden, York, Pedersen, J Chem Phys, 98, 10089 (1993).

.. _Deserno:

**(Deserno)** Deserno and Holm, J Chem Phys, 109, 7694 (1998).

.. _Hockney:

**(Hockney)** Hockney and Eastwood, Computer Simulation Using Particles,
Adam Hilger, NY (1989).

.. _Kolafa:

**(Kolafa)** Kolafa and Perram, Molecular Simulation, 9, 351 (1992).

.. _Liang2025:

**(Liang2025)** Liang, Lu, Barnett, Greengard, Jiang, arXiv:2505.09727 (2025).

.. _Petersen:

**(Petersen2)** Petersen, J Chem Phys, 103, 3668 (1995).

.. _Wang:

**(Wang3)** Wang and Holm, J Chem Phys, 115, 6277 (2001).

.. _Pollock:

**(Pollock)** Pollock and Glosli, Comp Phys Comm, 95, 93 (1996).

.. _Cerutti:

**(Cerutti)** Cerutti, Duke, Darden, Lybrand, Journal of Chemical Theory
and Computation 5, 2322 (2009)

.. _Neelov:

**(Neelov)** Neelov, Holm, J Chem Phys 132, 234103 (2010)

.. _Veld:

**(In 't Veld)** In 't Veld, Ismail, Grest, J Chem Phys, 127, 144711 (2007).

.. _kspaceHernquist1991:

**(Hernquist)** L. Hernquist, F. R. Bouchet, and Y. Suto, ApJS, 75, 231 (1991).

.. _Toukmaji:

**(Toukmaji)** Toukmaji, Sagui, Board, and Darden, J Chem Phys, 113,
10913 (2000).

.. _Isele-Holder2012:

**(Isele-Holder)** Isele-Holder, Mitchell, Ismail, J Chem Phys, 137,
174107 (2012).

.. _Isele-Holder2013:

**(Isele-Holder2)** Isele-Holder, Mitchell, Hammond, Kohlmeyer, Ismail,
J Chem Theory Comput 9, 5412 (2013).

.. _Hardy2006:

**(Hardy)** David Hardy thesis: Multilevel Summation for the Fast
Evaluation of Forces for the Simulation of Biomolecules, University of
Illinois at Urbana-Champaign, (2006).

.. _Hardy2009:

**(Hardy2)** Hardy, Stone, Schulten, Parallel Computing, 35, 164-177
(2009).

.. _Sutmann2013:

**(Sutmann)** Sutmann, Arnold, Fahrenberger, et. al., Physical review / E 88(6), 063308 (2013)

.. _Cerda2008:

**(Cerda)** Cerda, Ballenegger, Lenz, Holm, J Chem Phys 129, 234104 (2008)

.. _Sutmann2014:

**(Sutmann2)** G. Sutmann. ScaFaCoS - a Scalable library of Fast Coulomb Solvers for particle Systems.
  In Bajaj, Zavattieri, Koslowski, Siegmund, Proceedings of the Society of Engineering Science 51st Annual Technical Meeting. 2014.
