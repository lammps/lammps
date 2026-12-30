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

#include "fix_viscous_odd.h"

#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "math_extra.h"
#include "modify.h"
#include "respa.h"
#include "update.h"

#include <cstring>

using namespace LAMMPS_NS;
using namespace FixConst;

enum { VELOCITY, MOBILITY };

static constexpr double SMALL = 1.0e-14;

/* ---------------------------------------------------------------------- */

FixViscousOdd::FixViscousOdd(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), mode(VELOCITY), spinflag(0), ilevel_respa(0)
{
  if (narg < 4) utils::missing_cmd_args(FLERR, "fix viscous/odd", error);

  dynamic_group_allow = 1;

  kappa = utils::numeric(FLERR, arg[3], false, lmp);

  // default axis is the z axis of the lab frame

  axis[0] = axis[1] = 0.0;
  axis[2] = 1.0;

  int iarg = 4;
  while (iarg < narg) {
    if (strcmp(arg[iarg], "mode") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix viscous/odd mode", error);
      if (strcmp(arg[iarg + 1], "velocity") == 0) {
        mode = VELOCITY;
      } else if (strcmp(arg[iarg + 1], "mobility") == 0) {
        mode = MOBILITY;
      } else {
        error->all(FLERR, iarg + 1, "Unknown fix viscous/odd mode {}", arg[iarg + 1]);
      }
      iarg += 2;
    } else if (strcmp(arg[iarg], "axis") == 0) {
      if (iarg + 4 > narg) utils::missing_cmd_args(FLERR, "fix viscous/odd axis", error);
      axis[0] = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      axis[1] = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
      axis[2] = utils::numeric(FLERR, arg[iarg + 3], false, lmp);
      const double len = MathExtra::len3(axis);
      if (len < SMALL)
        error->all(FLERR, iarg + 1, "Fix viscous/odd axis vector length {} is too small", len);
      MathExtra::scale3(1.0 / len, axis);
      iarg += 4;
    } else if (strcmp(arg[iarg], "spin") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix viscous/odd spin", error);
      spinflag = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else {
      error->all(FLERR, iarg, "Unknown fix viscous/odd keyword {}", arg[iarg]);
    }
  }

  // in 2d the motion is confined to the xy plane, so the odd axis
  // must be the z axis

  if ((domain->dimension == 2) && ((axis[0] != 0.0) || (axis[1] != 0.0)))
    error->all(FLERR, Error::NOLASTLINE,
               "Fix viscous/odd axis must be parallel to the z axis for 2d simulations");

  if (mode == VELOCITY) respa_level_support = 1;
}

/* ---------------------------------------------------------------------- */

int FixViscousOdd::setmask()
{
  int mask = 0;
  mask |= POST_FORCE;
  if (mode == VELOCITY) mask |= POST_FORCE_RESPA;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixViscousOdd::init()
{
  if (spinflag && !atom->omega_flag)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix viscous/odd with spin yes requires atom attribute omega");

  // in mode mobility the total force is transformed, so all other
  // forces added by fixes must already be included

  bool after = false;
  bool brownian = false;
  for (const auto &ifix : modify->get_fix_list()) {
    if (utils::strmatch(ifix->style, "^brownian")) brownian = true;
    if (ifix == this) {
      after = true;
      continue;
    }
    // fix enforce2d only removes the z components, which are ignored in 2d

    if (after && (mode == MOBILITY) && (modify->get_fix_mask(ifix) & POST_FORCE) &&
        !utils::strmatch(ifix->style, "^enforce2d") && (comm->me == 0))
      error->warning(FLERR,
                     "Fix {} adds forces after fix viscous/odd with mode mobility, "
                     "they are not included in the odd mobility",
                     ifix->style);
  }

  if (comm->me == 0) {
    if ((mode == VELOCITY) && brownian)
      error->warning(FLERR,
                     "Fix viscous/odd with mode velocity used with overdamped dynamics, "
                     "consider using mode mobility");
    if ((mode == MOBILITY) && !brownian)
      error->warning(FLERR,
                     "Fix viscous/odd with mode mobility is meant for overdamped "
                     "dynamics with fix brownian");
  }

  if (utils::strmatch(update->integrate_style, "^respa")) {
    if (mode == MOBILITY)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix viscous/odd with mode mobility does not support run style respa");
    int max_respa = (dynamic_cast<Respa *>(update->integrate))->nlevels - 1;
    ilevel_respa = max_respa;
    if (respa_level >= 0) ilevel_respa = MIN(respa_level, max_respa);
  }
}

/* ---------------------------------------------------------------------- */

void FixViscousOdd::setup(int vflag)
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

/* ----------------------------------------------------------------------
   add the odd force kappa * (n x u), where n is the odd axis (or the
   angular velocity of the particle) and u is the velocity (mode velocity)
   or the force acting on the particle (mode mobility).
------------------------------------------------------------------------- */

void FixViscousOdd::post_force(int /*vflag*/)
{
  double **f = atom->f;
  double **v = atom->v;
  double **omega = atom->omega;
  int *mask = atom->mask;
  const int nlocal = atom->nlocal;
  const int dim2 = (domain->dimension == 2);

  double n[3], u[3], fodd[3];
  n[0] = axis[0];
  n[1] = axis[1];
  n[2] = axis[2];

  for (int i = 0; i < nlocal; i++) {
    if (mask[i] & groupbit) {
      if (spinflag) {
        if (dim2) {
          n[0] = n[1] = 0.0;
          n[2] = omega[i][2];
        } else {
          n[0] = omega[i][0];
          n[1] = omega[i][1];
          n[2] = omega[i][2];
        }
      }
      if (mode == VELOCITY) {
        u[0] = v[i][0];
        u[1] = v[i][1];
        u[2] = v[i][2];
      } else {
        u[0] = f[i][0];
        u[1] = f[i][1];
        u[2] = f[i][2];
      }
      if (dim2) u[2] = 0.0;
      MathExtra::cross3(n, u, fodd);
      f[i][0] += kappa * fodd[0];
      f[i][1] += kappa * fodd[1];
      if (!dim2) f[i][2] += kappa * fodd[2];
    }
  }
}

/* ---------------------------------------------------------------------- */

void FixViscousOdd::post_force_respa(int vflag, int ilevel, int /*iloop*/)
{
  if (ilevel == ilevel_respa) post_force(vflag);
}
