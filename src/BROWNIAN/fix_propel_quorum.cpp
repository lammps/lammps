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

#include "fix_propel_quorum.h"

#include "atom.h"
#include "atom_vec_ellipsoid.h"
#include "domain.h"
#include "error.h"
#include "group.h"
#include "math_const.h"
#include "math_extra.h"
#include "memory.h"
#include "neigh_list.h"
#include "neigh_request.h"
#include "neighbor.h"
#include "respa.h"
#include "update.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;
using namespace FixConst;
using MathConst::MY_PI;

enum { DIPOLE, QUAT };
enum { LINEAR, EXPONENTIAL, TANH };
enum { BUMP, STEP };

static constexpr double SMALL = 1.0e-14;

// integral of exp(-1/(1-r^2)) over the unit disk and the unit sphere:
//   2d: 2 pi int_0^1 u exp(-1/(1-u^2)) du = pi (exp(-1) - E1(1))
//   3d: 4 pi int_0^1 u^2 exp(-1/(1-u^2)) du (numerical quadrature)

static constexpr double BUMP_NORM_2D = 0.46651239317833004;
static constexpr double BUMP_NORM_3D = 0.44108888727660434;

/* ---------------------------------------------------------------------- */

FixPropelQuorum::FixPropelQuorum(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), kernel(BUMP), selfflag(0), sensebit(0), offset(0.0), par1(0.0), par2(0.0),
    par3(0.0), knorm(0.0), ilevel_respa(0), idsense(nullptr), density(nullptr), avec(nullptr),
    list(nullptr)
{
  if (narg < 8) utils::missing_cmd_args(FLERR, "fix propel/quorum", error);

  virial_global_flag = virial_peratom_flag = 1;
  thermo_virial = 1;
  respa_level_support = 1;
  peratom_flag = 1;
  size_peratom_cols = 2;
  peratom_freq = 1;

  if (strcmp(arg[3], "dipole") == 0) {
    mode = DIPOLE;
  } else if (strcmp(arg[3], "quat") == 0) {
    mode = QUAT;
  } else {
    error->all(FLERR, 3, "Unknown fix propel/quorum mode {}", arg[3]);
  }

  magnitude = utils::numeric(FLERR, arg[4], false, lmp);
  cutoff = utils::numeric(FLERR, arg[5], false, lmp);
  if (cutoff <= 0.0) error->all(FLERR, 5, "Fix propel/quorum cutoff must be > 0");
  cutsq = cutoff * cutoff;

  int iarg = 6;
  if (strcmp(arg[iarg], "linear") == 0) {
    law = LINEAR;
    par1 = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
    if (par1 <= 0.0) error->all(FLERR, iarg + 1, "Fix propel/quorum linear density must be > 0");
    iarg += 2;
  } else if (strcmp(arg[iarg], "exp") == 0) {
    law = EXPONENTIAL;
    par1 = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
    if (par1 <= 0.0) error->all(FLERR, iarg + 1, "Fix propel/quorum exp density must be > 0");
    iarg += 2;
  } else if (strcmp(arg[iarg], "tanh") == 0) {
    if (iarg + 4 > narg) utils::missing_cmd_args(FLERR, "fix propel/quorum tanh", error);
    law = TANH;
    par1 = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
    par2 = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
    par3 = utils::numeric(FLERR, arg[iarg + 3], false, lmp);
    if (par1 < 0.0) error->all(FLERR, iarg + 1, "Fix propel/quorum tanh speed ratio must be >= 0");
    if (par3 <= 0.0) error->all(FLERR, iarg + 3, "Fix propel/quorum tanh width must be > 0");
    iarg += 4;
  } else {
    error->all(FLERR, iarg, "Unknown fix propel/quorum speed law {}", arg[iarg]);
  }

  // optional keywords

  sx = 1.0;
  sy = sz = 0.0;

  while (iarg < narg) {
    if (strcmp(arg[iarg], "kernel") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix propel/quorum kernel", error);
      if (strcmp(arg[iarg + 1], "bump") == 0) {
        kernel = BUMP;
      } else if (strcmp(arg[iarg + 1], "step") == 0) {
        kernel = STEP;
      } else {
        error->all(FLERR, iarg + 1, "Unknown fix propel/quorum kernel {}", arg[iarg + 1]);
      }
      iarg += 2;
    } else if (strcmp(arg[iarg], "sense") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix propel/quorum sense", error);
      if (group->find(arg[iarg + 1]) < 0)
        error->all(FLERR, iarg + 1, "Fix propel/quorum sense group {} does not exist",
                   arg[iarg + 1]);
      delete[] idsense;
      idsense = utils::strdup(arg[iarg + 1]);
      iarg += 2;
    } else if (strcmp(arg[iarg], "offset") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix propel/quorum offset", error);
      offset = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "self") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix propel/quorum self", error);
      selfflag = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "qvector") == 0) {
      if (iarg + 4 > narg) utils::missing_cmd_args(FLERR, "fix propel/quorum qvector", error);
      if (mode != QUAT)
        error->all(FLERR, iarg, "Fix propel/quorum keyword qvector requires mode quat");
      sx = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      sy = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
      sz = utils::numeric(FLERR, arg[iarg + 3], false, lmp);
      const double snorm = sqrt(sx * sx + sy * sy + sz * sz);
      if (snorm < SMALL)
        error->all(FLERR, iarg + 1, "Fix propel/quorum qvector magnitude {} is too small", snorm);
      sx /= snorm;
      sy /= snorm;
      sz /= snorm;
      iarg += 4;
    } else {
      error->all(FLERR, iarg, "Unknown fix propel/quorum keyword {}", arg[iarg]);
    }
  }

  // kernel normalization so that the kernel integrates to one and
  // the local density of an ideal gas of number density rho is rho

  if (domain->dimension == 2) {
    if (kernel == BUMP)
      knorm = 1.0 / (BUMP_NORM_2D * cutsq);
    else
      knorm = 1.0 / (MY_PI * cutsq);
  } else {
    if (kernel == BUMP)
      knorm = 1.0 / (BUMP_NORM_3D * cutsq * cutoff);
    else
      knorm = 3.0 / (4.0 * MY_PI * cutsq * cutoff);
  }

  // per-atom output: local density and speed factor

  FixPropelQuorum::grow_arrays(atom->nmax);
  atom->add_callback(Atom::GROW);
  for (int i = 0; i < atom->nlocal; i++) density[i][0] = density[i][1] = 0.0;
}

/* ---------------------------------------------------------------------- */

FixPropelQuorum::~FixPropelQuorum()
{
  if (copymode) return;
  atom->delete_callback(id, Atom::GROW);
  memory->destroy(density);
  delete[] idsense;
}

/* ---------------------------------------------------------------------- */

int FixPropelQuorum::setmask()
{
  int mask = 0;
  mask |= POST_FORCE;
  mask |= POST_FORCE_RESPA;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixPropelQuorum::init()
{
  if ((mode == DIPOLE) && !atom->mu_flag)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix propel/quorum with mode dipole requires atom attribute mu");

  if (mode == QUAT) {
    avec = dynamic_cast<AtomVecEllipsoid *>(atom->style_match("ellipsoid"));
    if (!avec)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix propel/quorum with mode quat requires atom style ellipsoid");

    int *ellipsoid = atom->ellipsoid;
    int *mask = atom->mask;
    const int nlocal = atom->nlocal;
    for (int i = 0; i < nlocal; i++)
      if ((mask[i] & groupbit) && (ellipsoid[i] < 0))
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix propel/quorum with mode quat requires extended particles");
  }

  // atoms that contribute to the local density: the fix group or the sense group.
  // look up the sense group here, since it may have been deleted and re-created.

  if (idsense) {
    const int isense = group->find(idsense);
    if (isense < 0)
      error->all(FLERR, Error::NOLASTLINE, "Fix propel/quorum sense group {} does not exist",
                 idsense);
    sensebit = group->bitmask[isense];
  } else {
    sensebit = groupbit;
  }

  // full neighbor list with a fixed cutoff that covers the kernel around the
  // (possibly displaced) sensing point. the cutoff may be larger than the
  // pair style cutoff; the neighbor list code checks that it fits within
  // the communication cutoff.

  neighbor->add_request(this, NeighConst::REQ_FULL)->set_cutoff_fixed(cutoff + fabs(offset));

  if (utils::strmatch(update->integrate_style, "^respa")) {
    int max_respa = (dynamic_cast<Respa *>(update->integrate))->nlevels - 1;
    ilevel_respa = max_respa;
    if (respa_level >= 0) ilevel_respa = MIN(respa_level, max_respa);
  }
}

/* ---------------------------------------------------------------------- */

void FixPropelQuorum::init_list(int /*id*/, NeighList *ptr)
{
  list = ptr;
}

/* ---------------------------------------------------------------------- */

void FixPropelQuorum::setup(int vflag)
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

void FixPropelQuorum::post_force_respa(int vflag, int ilevel, int /*iloop*/)
{
  if (ilevel == ilevel_respa) post_force(vflag);
}

/* ----------------------------------------------------------------------
   kernel K(r) for r < cutoff, normalized to unit integral
------------------------------------------------------------------------- */

double FixPropelQuorum::kernel_value(double rsq) const
{
  if (rsq >= cutsq) return 0.0;
  if (kernel == STEP) return knorm;
  return knorm * exp(-cutsq / (cutsq - rsq));
}

/* ----------------------------------------------------------------------
   speed factor g(rho) = v(rho)/v(0) of the speed law
------------------------------------------------------------------------- */

double FixPropelQuorum::speed_factor(double rho) const
{
  if (law == LINEAR) {
    const double g = 1.0 - rho / par1;
    return (g > 0.0) ? g : 0.0;
  } else if (law == EXPONENTIAL) {
    return exp(-rho / par1);
  }
  return 1.0 + 0.5 * (par1 - 1.0) * (1.0 + tanh((rho - par2) / par3));
}

/* ----------------------------------------------------------------------
   propulsion direction of atom i in the lab frame
------------------------------------------------------------------------- */

void FixPropelQuorum::orientation(int i, double *e) const
{
  if (mode == DIPOLE) {
    e[0] = atom->mu[i][0];
    e[1] = atom->mu[i][1];
    e[2] = atom->mu[i][2];
  } else {
    double Q[3][3];
    const double s[3] = {sx, sy, sz};
    MathExtra::quat_to_mat(avec->bonus[atom->ellipsoid[i]].quat, Q);
    MathExtra::matvec(Q, s, e);
  }
}

/* ----------------------------------------------------------------------
   local density at the sensing point p_i = x_i + offset e_i
     rho_i = sum_{j in sense group, j != i} K(|p_i - x_j|)  (+ K(offset) if self yes)
   followed by the propulsion force F_i = magnitude g(rho_i) e_i.
   a full neighbor list including ghost atoms is used, so no reverse
   communication is needed and the result is independent of the
   number of MPI ranks.
------------------------------------------------------------------------- */

void FixPropelQuorum::post_force(int vflag)
{
  double **x = atom->x;
  double **f = atom->f;
  int *mask = atom->mask;
  imageint *image = atom->image;
  const int nlocal = atom->nlocal;

  // energy and virial setup

  v_init(vflag);

  for (int i = 0; i < nlocal; i++) density[i][0] = density[i][1] = 0.0;

  const int inum = list->inum;
  int *ilist = list->ilist;
  int *numneigh = list->numneigh;
  int **firstneigh = list->firstneigh;

  double e[3], p[3], unwrap[3], vi[6];

  for (int ii = 0; ii < inum; ii++) {
    const int i = ilist[ii];
    if (!(mask[i] & groupbit)) continue;

    orientation(i, e);

    p[0] = x[i][0];
    p[1] = x[i][1];
    p[2] = x[i][2];
    if (offset != 0.0) {
      const double elen = MathExtra::len3(e);
      if (elen > SMALL) {
        const double scale = offset / elen;
        p[0] += scale * e[0];
        p[1] += scale * e[1];
        p[2] += scale * e[2];
      }
    }

    double rho = 0.0;
    if (selfflag && (mask[i] & sensebit)) rho += kernel_value(offset * offset);

    int *jlist = firstneigh[i];
    const int jnum = numneigh[i];

    for (int jj = 0; jj < jnum; jj++) {
      const int j = jlist[jj] & NEIGHMASK;
      if (!(mask[j] & sensebit)) continue;

      const double delx = p[0] - x[j][0];
      const double dely = p[1] - x[j][1];
      const double delz = p[2] - x[j][2];
      const double rsq = delx * delx + dely * dely + delz * delz;
      if (rsq < cutsq) rho += kernel_value(rsq);
    }

    const double g = speed_factor(rho);
    density[i][0] = rho;
    density[i][1] = g;

    const double fx = magnitude * g * e[0];
    const double fy = magnitude * g * e[1];
    const double fz = magnitude * g * e[2];
    f[i][0] += fx;
    f[i][1] += fy;
    f[i][2] += fz;

    if (evflag) {
      domain->unmap(x[i], image[i], unwrap);
      vi[0] = fx * unwrap[0];
      vi[1] = fy * unwrap[1];
      vi[2] = fz * unwrap[2];
      vi[3] = fx * unwrap[1];
      vi[4] = fx * unwrap[2];
      vi[5] = fy * unwrap[2];
      v_tally(i, vi);
    }
  }
}

/* ----------------------------------------------------------------------
   allocate per-atom output array
------------------------------------------------------------------------- */

void FixPropelQuorum::grow_arrays(int nmax)
{
  memory->grow(density, nmax, 2, "propel/quorum:density");
  array_atom = density;
}

/* ----------------------------------------------------------------------
   copy values within local per-atom array
------------------------------------------------------------------------- */

void FixPropelQuorum::copy_arrays(int i, int j, int /*delflag*/)
{
  density[j][0] = density[i][0];
  density[j][1] = density[i][1];
}

/* ----------------------------------------------------------------------
   pack values in local per-atom array for exchange with another proc
------------------------------------------------------------------------- */

int FixPropelQuorum::pack_exchange(int i, double *buf)
{
  buf[0] = density[i][0];
  buf[1] = density[i][1];
  return 2;
}

/* ----------------------------------------------------------------------
   unpack values in local per-atom array from exchange with another proc
------------------------------------------------------------------------- */

int FixPropelQuorum::unpack_exchange(int nlocal, double *buf)
{
  density[nlocal][0] = buf[0];
  density[nlocal][1] = buf[1];
  return 2;
}

/* ----------------------------------------------------------------------
   memory usage of local per-atom array
------------------------------------------------------------------------- */

double FixPropelQuorum::memory_usage()
{
  return (double) atom->nmax * 2 * sizeof(double);
}
