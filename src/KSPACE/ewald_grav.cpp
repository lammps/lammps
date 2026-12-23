/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   Contributing author: Joel Clemmer (SNL)

   Ewald summation for Newtonian gravity in fully periodic systems,
   see kspace_grav_extra.cpp.
------------------------------------------------------------------------- */

#include "ewald_grav.h"

#include "atom.h"
#include "comm.h"
#include "error.h"
#include "force.h"
#include "kspace_grav_extra.h"
#include "math_const.h"
#include "memory.h"

using namespace LAMMPS_NS;
using MathConst::MY_PI2;

/* ---------------------------------------------------------------------- */

EwaldGrav::EwaldGrav(LAMMPS *lmp) : Ewald(lmp), gconst(0.0), mass_src(nullptr), mass_type(nullptr),
    nmax_type(0)
{
  require_q = 0;
  gravflag = 1;
  group_group_enable = 0;
}

/* ---------------------------------------------------------------------- */

EwaldGrav::~EwaldGrav()
{
  memory->destroy(mass_type);
}

/* ---------------------------------------------------------------------- */

void EwaldGrav::init()
{
  gconst = KSpaceGravExtra::gconst_from_pair(lmp);
  if (slabflag)
    error->all(FLERR, "KSpace style {} does not support the slab correction",
               force->kspace_style);

  // base class computes the parameters using this->qsum_qsq() and
  // this->two_charge(), which use the masses and G

  Ewald::init();

  // gravity is attractive: masses act like charges with prefactor -G

  qqrd2e = -gconst;
}

/* ---------------------------------------------------------------------- */

void EwaldGrav::compute(int eflag, int vflag)
{
  mass_src = KSpaceGravExtra::update_masses(atom, memory, mass_type, nmax_type);
  Ewald::compute(eflag, vflag);
  if (qsqsum == 0.0) return;

  const double bgfac = -qqrd2e * scale * MY_PI2 / (g_ewald * g_ewald * volume);
  KSpaceGravExtra::background_virial(bgfac, qsum, mass_src, atom->nlocal, vflag_global,
                                     vflag_atom, virial, vatom);
}

/* ----------------------------------------------------------------------
   total mass and sum of squared masses
   q2 is used for the accuracy estimates and therefore must be positive
------------------------------------------------------------------------- */

void EwaldGrav::qsum_qsq(int warning_flag)
{
  mass_src = KSpaceGravExtra::update_masses(atom, memory, mass_type, nmax_type);
  KSpaceGravExtra::mass_sums(mass_src, atom->nlocal, world, qsum, qsqsum);

  if ((qsqsum == 0.0) && (comm->me == 0) && warn_nocharge && warning_flag) {
    error->warning(FLERR, "Using kspace style {} on system with no mass", force->kspace_style);
    warn_nocharge = 0;
  }

  q2 = qsqsum * gconst;
}

/* ----------------------------------------------------------------------
   force between two unit masses at unit distance
   reference for the relative accuracy
------------------------------------------------------------------------- */

void EwaldGrav::two_charge()
{
  two_charge_force = gconst;
}

/* ---------------------------------------------------------------------- */

double EwaldGrav::memory_usage()
{
  return Ewald::memory_usage() + (double) nmax_type * sizeof(double);
}
