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

   Common code of the Ewald and PPPM solvers for Newtonian gravity in
   fully periodic systems.

   Point masses interact like charges of a one-component plasma: the
   per-atom mass is the source of the field, the prefactor is -G, and
   the uniform background (the mean density that is subtracted in
   comoving cosmological simulations) is the standard correction for
   non-neutral systems.  The Coulomb solvers read the source strengths
   via KSpace::source_array().
   Reference: L. Hernquist, F. R. Bouchet, Y. Suto, ApJS 75, 231 (1991).
------------------------------------------------------------------------- */

#include "kspace_grav_extra.h"

#include "atom.h"
#include "error.h"
#include "force.h"
#include "lammps.h"
#include "memory.h"
#include "pair.h"

using namespace LAMMPS_NS;

/* ----------------------------------------------------------------------
   return G as set by the pair style, so that the short-range and
   long-range parts of the interaction always agree
------------------------------------------------------------------------- */

double KSpaceGravExtra::gconst_from_pair(LAMMPS *lmp)
{
  Force *force = lmp->force;
  Error *error = lmp->error;

  if (force->pair == nullptr)
    error->all(FLERR, "KSpace style {} requires a pair style", force->kspace_style);
  int itmp;
  auto *p_gconst = (double *) force->pair->extract("G_grav", itmp);
  if (p_gconst == nullptr)
    error->all(FLERR, "KSpace style {} requires a gravity pair style like grav/long",
               force->kspace_style);
  if (*p_gconst <= 0.0)
    error->all(FLERR, "KSpace style {} requires a positive gravitational constant",
               force->kspace_style);
  return *p_gconst;
}

/* ----------------------------------------------------------------------
   return the per-atom masses of owned atoms to use as source strengths
   with per-atom masses, this is atom->rmass itself, so it is always current
   otherwise, the per-type masses are copied into mtype, which is
   (re)allocated to atom->nmax entries as needed
------------------------------------------------------------------------- */

double *KSpaceGravExtra::update_masses(Atom *atom, Memory *memory, double *&mtype, int &nmax)
{
  if (atom->rmass) return atom->rmass;

  if (atom->nmax > nmax) {
    memory->destroy(mtype);
    nmax = atom->nmax;
    memory->create(mtype, nmax, "kspace/grav:mass_type");
  }

  const int nlocal = atom->nlocal;
  const double *const mass = atom->mass;
  const int *const type = atom->type;
  for (int i = 0; i < nlocal; i++) mtype[i] = mass[type[i]];
  return mtype;
}

/* ----------------------------------------------------------------------
   total mass and sum of squared masses, used in place of the charge sums
   a net mass is the normal case, so there is no neutrality check
------------------------------------------------------------------------- */

void KSpaceGravExtra::mass_sums(const double *msrc, int nlocal, MPI_Comm world, double &msum,
                                double &msqsum)
{
  double msum_local = 0.0, msqsum_local = 0.0;
  for (int i = 0; i < nlocal; i++) {
    msum_local += msrc[i];
    msqsum_local += msrc[i] * msrc[i];
  }

  MPI_Allreduce(&msum_local, &msum, 1, MPI_DOUBLE, MPI_SUM, world);
  MPI_Allreduce(&msqsum_local, &msqsum, 1, MPI_DOUBLE, MPI_SUM, world);
}

/* ----------------------------------------------------------------------
   add the virial of the uniform background, E_bg = bgfac M^2 with
   bgfac = G pi / (2 g_ewald^2 V), which the Coulomb solvers add to the
   energy but not to the virial.  Not in Hernquist et al. (1991), which
   only uses forces.  Akin to virial_self for TERM_COUL in EwaldDisp
   (global and per-atom), but with the opposite sign; the sign used here
   matches a finite-difference pressure.  This may be an error in
   EwaldDisp, although relatively unimportant there for nearly charge
   neutral systems.
------------------------------------------------------------------------- */

void KSpaceGravExtra::background_virial(double bgfac, double msum, const double *msrc,
                                        int nlocal, int vflag_global, int vflag_atom,
                                        double *virial, double **vatom)
{
  if (vflag_global) {
    const double ebg = bgfac * msum * msum;
    virial[0] += ebg;
    virial[1] += ebg;
    virial[2] += ebg;
  }

  if (vflag_atom) {
    for (int i = 0; i < nlocal; i++) {
      const double ebg = bgfac * msrc[i] * msum;
      vatom[i][0] += ebg;
      vatom[i][1] += ebg;
      vatom[i][2] += ebg;
    }
  }
}
