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
   Contributing author: Ram Chand (BNBWU Sukkur)
------------------------------------------------------------------------- */

#include "fix_torque_self.h"

#include "atom.h"
#include "atom_vec_ellipsoid.h"
#include "domain.h"
#include "error.h"
#include "math_extra.h"
#include "respa.h"
#include "update.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;
using namespace FixConst;

enum { DIPOLE, QUAT };

static constexpr double SMALL = 1.0e-14;

/* ---------------------------------------------------------------------- */

FixTorqueSelf::FixTorqueSelf(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), ilevel_respa(0), avec(nullptr)
{
  if (narg < 5) utils::missing_cmd_args(FLERR, "fix torque/self", error);

  respa_level_support = 1;

  if (strcmp(arg[3], "dipole") == 0) {
    mode = DIPOLE;
  } else if (strcmp(arg[3], "quat") == 0) {
    mode = QUAT;
  } else {
    error->all(FLERR, 3, "Unknown fix torque/self mode {}", arg[3]);
  }

  magnitude = utils::numeric(FLERR, arg[4], false, lmp);

  // default axis is the z axis (of the lab frame for mode dipole,
  // of the body frame for mode quat)

  axis[0] = axis[1] = 0.0;
  axis[2] = 1.0;

  int iarg = 5;
  while (iarg < narg) {
    if (strcmp(arg[iarg], "axis") == 0) {
      if (iarg + 4 > narg) utils::missing_cmd_args(FLERR, "fix torque/self axis", error);
      axis[0] = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      axis[1] = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
      axis[2] = utils::numeric(FLERR, arg[iarg + 3], false, lmp);
      const double len = MathExtra::len3(axis);
      if (len < SMALL)
        error->all(FLERR, iarg + 1, "Fix torque/self axis vector length {} is too small", len);
      MathExtra::scale3(1.0 / len, axis);
      iarg += 4;
    } else {
      error->all(FLERR, iarg, "Unknown fix torque/self keyword {}", arg[iarg]);
    }
  }

  // in 2d the orientations rotate in the xy plane, so only a torque
  // along the z axis is meaningful

  if ((domain->dimension == 2) && ((axis[0] != 0.0) || (axis[1] != 0.0)))
    error->all(FLERR, Error::NOLASTLINE,
               "Fix torque/self axis must be parallel to the z axis for 2d simulations");
}

/* ---------------------------------------------------------------------- */

int FixTorqueSelf::setmask()
{
  int mask = 0;
  mask |= POST_FORCE;
  mask |= POST_FORCE_RESPA;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixTorqueSelf::init()
{
  if (!atom->torque_flag)
    error->all(FLERR, Error::NOLASTLINE, "Fix torque/self requires atom attribute torque");

  if (mode == DIPOLE && !atom->mu_flag)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix torque/self with mode dipole requires atom attribute mu");

  if (mode == QUAT) {
    avec = dynamic_cast<AtomVecEllipsoid *>(atom->style_match("ellipsoid"));
    if (!avec)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix torque/self with mode quat requires atom style ellipsoid");

    int *ellipsoid = atom->ellipsoid;
    int *mask = atom->mask;
    const int nlocal = atom->nlocal;
    for (int i = 0; i < nlocal; i++)
      if ((mask[i] & groupbit) && (ellipsoid[i] < 0))
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix torque/self with mode quat requires extended particles");
  }

  if (utils::strmatch(update->integrate_style, "^respa")) {
    int max_respa = (dynamic_cast<Respa *>(update->integrate))->nlevels - 1;
    ilevel_respa = max_respa;
    if (respa_level >= 0) ilevel_respa = MIN(respa_level, max_respa);
  }
}

/* ---------------------------------------------------------------------- */

void FixTorqueSelf::setup(int vflag)
{
  if (utils::strmatch(update->integrate_style, "^verlet")) {
    post_force(vflag);
  } else {
    auto *respa = dynamic_cast<Respa *>(update->integrate);
    respa->copy_flevel_f(ilevel_respa);
    post_force_respa(vflag, ilevel_respa, 0);
    respa->copy_f_flevel(ilevel_respa);
  }
}

/* ---------------------------------------------------------------------- */

void FixTorqueSelf::post_force(int /*vflag*/)
{
  if (mode == DIPOLE)
    post_force_dipole();
  else
    post_force_quat();
}

/* ---------------------------------------------------------------------- */

void FixTorqueSelf::post_force_respa(int vflag, int ilevel, int /*iloop*/)
{
  if (ilevel == ilevel_respa) post_force(vflag);
}

/* ----------------------------------------------------------------------
   constant torque along a fixed axis of the lab frame.  the orientation
   (dipole) of an overdamped particle then precesses about the axis
   with the angular velocity magnitude/gamma_r.
------------------------------------------------------------------------- */

void FixTorqueSelf::post_force_dipole()
{
  double **torque = atom->torque;
  int *mask = atom->mask;
  const int nlocal = atom->nlocal;

  const double tx = magnitude * axis[0];
  const double ty = magnitude * axis[1];
  const double tz = magnitude * axis[2];

  for (int i = 0; i < nlocal; i++) {
    if (mask[i] & groupbit) {
      torque[i][0] += tx;
      torque[i][1] += ty;
      torque[i][2] += tz;
    }
  }
}

/* ----------------------------------------------------------------------
   constant torque along a fixed axis of the body frame of an ellipsoid,
   i.e. the axis rotates with the particle.
------------------------------------------------------------------------- */

void FixTorqueSelf::post_force_quat()
{
  double **torque = atom->torque;
  int *mask = atom->mask;
  int *ellipsoid = atom->ellipsoid;
  const int nlocal = atom->nlocal;
  AtomVecEllipsoid::Bonus *bonus = avec->bonus;

  double Q[3][3], t[3];

  for (int i = 0; i < nlocal; i++) {
    if (mask[i] & groupbit) {
      MathExtra::quat_to_mat(bonus[ellipsoid[i]].quat, Q);
      MathExtra::matvec(Q, axis, t);
      torque[i][0] += magnitude * t[0];
      torque[i][1] += magnitude * t[1];
      torque[i][2] += magnitude * t[2];
    }
  }
}
