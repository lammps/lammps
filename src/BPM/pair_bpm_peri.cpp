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
   Contributing authors: Joel Clemmer (SNL) and Axel Kohlmeyer (Temple U).

   Short-range contact pair style for the BPM peridynamics model. It supplies
   the repulsive contact force between non-bonded pairs of nearby atoms.
   (bonded atoms are excluded via the 1-2 special weight and handled by
   bond_style bpm/peri). Companion to bond_style bpm/peri. Derived from the
   contact term in the PERI package pair_peri_pmb.cpp (Mike Parks, SNL).
------------------------------------------------------------------------- */

#include "pair_bpm_peri.h"

#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "lattice.h"
#include "memory.h"
#include "neigh_list.h"
#include "neighbor.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;

/* ---------------------------------------------------------------------- */

PairBPMPeri::PairBPMPeri(LAMMPS *_lmp) :
    Pair(_lmp), kspring(nullptr), cut(nullptr), onset(nullptr), donset(nullptr), index_vfrac(-1)
{
  writedata = 1;
  single_enable = 1;
  no_virial_fdotr_compute = 1;
}

/* ---------------------------------------------------------------------- */

PairBPMPeri::~PairBPMPeri()
{
  if (allocated) {
    memory->destroy(setflag);
    memory->destroy(cutsq);
    memory->destroy(kspring);
    memory->destroy(cut);
    memory->destroy(onset);
    memory->destroy(donset);
  }
}

/* ---------------------------------------------------------------------- */

void PairBPMPeri::compute(int eflag, int vflag)
{
  int i, j, ii, jj, inum, jnum, itype, jtype;
  double xtmp, ytmp, ztmp, delx, dely, delz, evdwl, fpair;
  double fxtmp, fytmp, fztmp;
  double r, rsq, dr, rk, vprod;
  int *ilist, *jlist, *numneigh, **firstneigh;

  evdwl = 0.0;
  if (eflag || vflag)
    ev_setup(eflag, vflag);
  else
    evflag = vflag_fdotr = 0;

  double **x = atom->x;
  double **f = atom->f;
  int *type = atom->type;
  int nlocal = atom->nlocal;
  int newton_pair = force->newton_pair;
  double *special_lj = force->special_lj;
  double *vfrac = atom->dvector[index_vfrac];

  inum = list->inum;
  ilist = list->ilist;
  numneigh = list->numneigh;
  firstneigh = list->firstneigh;

  for (ii = 0; ii < inum; ii++) {
    i = ilist[ii];
    xtmp = x[i][0];
    ytmp = x[i][1];
    ztmp = x[i][2];
    itype = type[i];
    jlist = firstneigh[i];
    jnum = numneigh[i];
    // accumulate the force on atom i in registers across the inner loop and
    // write it back once, avoiding repeated indexed loads/stores of f[i][*]
    fxtmp = fytmp = fztmp = 0.0;

    for (jj = 0; jj < jnum; jj++) {
      j = jlist[jj];

      // skip bonded pairs (excluded via the 1-2 special weight) and 1-3/1-4
      if (special_lj[sbmask(j)] == 0.0) continue;
      j &= NEIGHMASK;

      delx = xtmp - x[j][0];
      dely = ytmp - x[j][1];
      delz = ztmp - x[j][2];
      rsq = delx * delx + dely * dely + delz * delz;
      jtype = type[j];

      if (rsq >= cutsq[itype][jtype]) continue;
      r = sqrt(rsq);
      const double d_ij = donset[itype][jtype];
      if (r >= d_ij) continue;

      // short-range repulsion (the 15 constant is from the EMU Theory Manual).
      // f[] holds true forces (the atom mass is the true nodal mass), so the
      // legacy force density, which carries vfrac[j], is multiplied by vfrac[i].
      // The product is symmetric, so the contact is equal and opposite also for
      // non-uniform nodal volume.
      dr = r - d_ij;
      vprod = vfrac[i] * vfrac[j];
      rk = 15.0 * kspring[itype][jtype] * vprod * (dr / cut[itype][jtype]);
      fpair = (r > 0.0) ? -(rk / r) : 0.0;

      fxtmp += delx * fpair;
      fytmp += dely * fpair;
      fztmp += delz * fpair;
      if (newton_pair || (j < nlocal)) {
        f[j][0] -= delx * fpair;
        f[j][1] -= dely * fpair;
        f[j][2] -= delz * fpair;
      }

      if (eflag) evdwl = 0.5 * rk * dr;
      if (evflag) ev_tally(i, j, nlocal, newton_pair, evdwl, 0.0, fpair, delx, dely, delz);
    }

    f[i][0] += fxtmp;
    f[i][1] += fytmp;
    f[i][2] += fztmp;
  }

  if (vflag_fdotr) virial_fdotr_compute();
}

/* ----------------------------------------------------------------------
   allocate all arrays
------------------------------------------------------------------------- */

void PairBPMPeri::allocate()
{
  allocated = 1;
  const int np1 = atom->ntypes + 1;

  memory->create(setflag, np1, np1, "pair:setflag");
  for (int i = 1; i < np1; i++)
    for (int j = i; j < np1; j++) setflag[i][j] = 0;

  memory->create(cutsq, np1, np1, "pair:cutsq");
  memory->create(kspring, np1, np1, "pair:kspring");
  memory->create(cut, np1, np1, "pair:cut");
  memory->create(onset, np1, np1, "pair:onset");
  memory->create(donset, np1, np1, "pair:donset");
}

/* ----------------------------------------------------------------------
   global settings
------------------------------------------------------------------------- */

void PairBPMPeri::settings(int narg, char ** /*arg*/)
{
  if (narg != 0) error->all(FLERR, "Illegal pair_style bpm/peri command");
}

/* ----------------------------------------------------------------------
   set coeffs for one or more type pairs
   pair_coeff <i> <j> <contact stiffness> <horizon> [<contact onset distance>]
------------------------------------------------------------------------- */

void PairBPMPeri::coeff(int narg, char **arg)
{
  if ((narg != 4) && (narg != 5))
    error->all(FLERR, "Incorrect args for pair coefficients" + utils::errorurl(21));
  if (!allocated) allocate();

  int ilo, ihi, jlo, jhi;
  utils::bounds(FLERR, arg[0], 1, atom->ntypes, ilo, ihi, error);
  utils::bounds(FLERR, arg[1], 1, atom->ntypes, jlo, jhi, error);

  double k_one = utils::numeric(FLERR, arg[2], false, lmp);
  double cut_one = utils::numeric(FLERR, arg[3], false, lmp);
  if (cut_one <= 0.0) error->all(FLERR, 3, "Invalid horizon value {} for pair style bpm/peri", cut_one);

  // a negative onset marks the default, which is resolved from the lattice in init_one()
  double onset_one = -1.0;
  if (narg == 5) {
    onset_one = utils::numeric(FLERR, arg[4], false, lmp);
    if (onset_one <= 0.0)
      error->all(FLERR, 4, "Invalid contact onset distance {} for pair style bpm/peri", onset_one);
    if (onset_one > cut_one)
      error->all(FLERR, 4,
                 "Contact onset distance {} for pair style bpm/peri must not exceed the horizon {}",
                 onset_one, cut_one);
  }

  int count = 0;
  for (int i = ilo; i <= ihi; i++) {
    for (int j = MAX(jlo, i); j <= jhi; j++) {
      kspring[i][j] = k_one;
      cut[i][j] = cut_one;
      onset[i][j] = onset_one;
      setflag[i][j] = 1;
      count++;
    }
  }

  if (count == 0) error->all(FLERR, "Incorrect args for pair coefficients" + utils::errorurl(21));
}

/* ----------------------------------------------------------------------
   init specific to this pair style
------------------------------------------------------------------------- */

void PairBPMPeri::init_style()
{
  // per-atom nodal volume (vfrac), supplied by the user via fix property/atom
  int flag, cols;
  index_vfrac = atom->find_custom("vfrac", flag, cols);
  if ((index_vfrac < 0) || (flag != 1) || (cols != 0))
    error->all(FLERR, Error::NOLASTLINE,
               "Pair style bpm/peri requires a per-atom vfrac property; add "
               "'fix <ID> all property/atom d_vfrac ghost yes'");

  // handshake: reject a non-bpm/peri bond style. The check tolerates force->bond
  // being unset because this runs during create_bonds (before bond_style in the
  // standard BPM deck order); the requirement is enforced once a bond style is
  // attached.
  if (force->bond && !utils::strmatch(force->bond_style, "^bpm/peri"))
    error->all(FLERR, Error::NOLASTLINE, "Pair style bpm/peri requires bond style bpm/peri");

  neighbor->add_request(this);
}

/* ----------------------------------------------------------------------
   init for one type pair i,j and corresponding j,i
------------------------------------------------------------------------- */

double PairBPMPeri::init_one(int i, int j)
{
  if (setflag[i][j] == 0)
    error->all(FLERR, Error::NOLASTLINE,
               "All pair_coeff for pair style bpm/peri must be set explicitly");

  // default contact onset distance: 0.9 lattice spacings, so non-bonded nodes at
  // a distance of one lattice spacing or more (e.g. the two faces of a crack or
  // the nodes of a broken bond) do not repel each other
  if (onset[i][j] < 0.0) {
    if (!domain->lattice || (domain->lattice->style == Lattice::NONE))
      error->all(FLERR, Error::NOLASTLINE,
                 "Pair style bpm/peri requires a lattice be defined unless the contact onset "
                 "distance is given in pair_coeff");
    if ((domain->lattice->xlattice != domain->lattice->ylattice) ||
        (domain->lattice->xlattice != domain->lattice->zlattice))
      error->all(FLERR, Error::NOLASTLINE,
                 "Pair style bpm/peri requires equal lattice spacing in x, y, and z unless the "
                 "contact onset distance is given in pair_coeff");
    donset[i][j] = 0.9 * domain->lattice->xlattice;
    if (donset[i][j] > cut[i][j])
      error->all(FLERR, Error::NOLASTLINE,
                 "Default contact onset distance {} for pair style bpm/peri types {} {} exceeds "
                 "the horizon {}",
                 donset[i][j], i, j, cut[i][j]);
  } else {
    donset[i][j] = onset[i][j];
  }

  kspring[j][i] = kspring[i][j];
  cut[j][i] = cut[i][j];
  onset[j][i] = onset[i][j];
  donset[j][i] = donset[i][j];

  return cut[i][j];
}

/* ----------------------------------------------------------------------
   proc 0 writes to restart file
------------------------------------------------------------------------- */

void PairBPMPeri::write_restart(FILE *fp)
{
  for (int i = 1; i <= atom->ntypes; i++)
    for (int j = i; j <= atom->ntypes; j++) {
      fwrite(&setflag[i][j], sizeof(int), 1, fp);
      if (setflag[i][j]) {
        fwrite(&kspring[i][j], sizeof(double), 1, fp);
        fwrite(&cut[i][j], sizeof(double), 1, fp);
        fwrite(&onset[i][j], sizeof(double), 1, fp);
      }
    }
}

/* ----------------------------------------------------------------------
   proc 0 reads from restart file, bcasts
------------------------------------------------------------------------- */

void PairBPMPeri::read_restart(FILE *fp)
{
  allocate();

  int me = comm->me;
  for (int i = 1; i <= atom->ntypes; i++)
    for (int j = i; j <= atom->ntypes; j++) {
      if (me == 0) utils::sfread(FLERR, &setflag[i][j], sizeof(int), 1, fp, nullptr, error);
      MPI_Bcast(&setflag[i][j], 1, MPI_INT, 0, world);
      if (setflag[i][j]) {
        if (me == 0) {
          utils::sfread(FLERR, &kspring[i][j], sizeof(double), 1, fp, nullptr, error);
          utils::sfread(FLERR, &cut[i][j], sizeof(double), 1, fp, nullptr, error);
          utils::sfread(FLERR, &onset[i][j], sizeof(double), 1, fp, nullptr, error);
        }
        MPI_Bcast(&kspring[i][j], 1, MPI_DOUBLE, 0, world);
        MPI_Bcast(&cut[i][j], 1, MPI_DOUBLE, 0, world);
        MPI_Bcast(&onset[i][j], 1, MPI_DOUBLE, 0, world);
      }
    }
}

/* ----------------------------------------------------------------------
   proc 0 writes to data file; the onset distance is written only if it
   was given explicitly, so the default is re-evaluated when the file is read
------------------------------------------------------------------------- */

void PairBPMPeri::write_data(FILE *fp)
{
  for (int i = 1; i <= atom->ntypes; i++) {
    if (onset[i][i] < 0.0)
      utils::print(fp, "{} {} {}\n", i, kspring[i][i], cut[i][i]);
    else
      utils::print(fp, "{} {} {} {}\n", i, kspring[i][i], cut[i][i], onset[i][i]);
  }
}

/* ----------------------------------------------------------------------
   proc 0 writes all pairs to data file
------------------------------------------------------------------------- */

void PairBPMPeri::write_data_all(FILE *fp)
{
  for (int i = 1; i <= atom->ntypes; i++) {
    for (int j = i; j <= atom->ntypes; j++) {
      if (onset[i][j] < 0.0)
        utils::print(fp, "{} {} {} {}\n", i, j, kspring[i][j], cut[i][j]);
      else
        utils::print(fp, "{} {} {} {} {}\n", i, j, kspring[i][j], cut[i][j], onset[i][j]);
    }
  }
}

/* ---------------------------------------------------------------------- */

double PairBPMPeri::single(int i, int j, int itype, int jtype, double rsq,
                           double /*factor_coul*/, double /*factor_lj*/, double &fforce)
{
  double *vfrac = atom->dvector[index_vfrac];
  const double d_ij = donset[itype][jtype];

  double r = sqrt(rsq);
  if (r >= d_ij) {
    fforce = 0.0;
    return 0.0;
  }

  double dr = r - d_ij;
  double rk = 15.0 * kspring[itype][jtype] * vfrac[i] * vfrac[j] * (dr / cut[itype][jtype]);
  fforce = (r > 0.0) ? -(rk / r) : 0.0;

  return 0.5 * rk * dr;
}
