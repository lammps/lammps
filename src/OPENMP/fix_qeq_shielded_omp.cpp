// clang-format off
/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   This software is distributed under the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#include "fix_qeq_shielded_omp.h"

#include "atom.h"
#include "comm.h"
#include "error.h"
#include "force.h"
#include "kspace.h"
#include "neigh_list.h"
#include "neighbor.h"
#include "update.h"

#include <cmath>

#if defined(_OPENMP)
#include <omp.h>
#endif

#include "omp_compat.h"

using namespace LAMMPS_NS;

/* ---------------------------------------------------------------------- */

FixQEqShieldedOMP::FixQEqShieldedOMP(LAMMPS *lmp, int narg, char **arg) :
  FixQEqShielded(lmp, narg, arg), QEqSparseOMP(memory)
{
}

/* ---------------------------------------------------------------------- */

void FixQEqShieldedOMP::pre_force(int /*vflag*/)
{
  if (update->ntimestep % nevery) return;

  nlocal = atom->nlocal;

  if (atom->nmax > nmax) reallocate_storage();

  if (nlocal > n_cap*DANGER_ZONE || m_fill > m_cap*DANGER_ZONE)
    reallocate_matrix();

  ensure_b_temp(comm->nthreads, atom->nmax, "qeq/shielded/omp:b_temp");

  init_matvec_thr();
  matvecs = solve_st();
  calculate_Q();

  if (force->kspace) force->kspace->qsum_qsq();
}

/* ---------------------------------------------------------------------- */

void FixQEqShieldedOMP::init_matvec_thr()
{
  compute_H_thr();

  int inum, ii, i;
  int *ilist;

  inum = list->inum;
  ilist = list->ilist;

  for (ii = 0; ii < inum; ++ii) {
    i = ilist[ii];
    if (atom->mask[i] & groupbit) {
      Hdia[i]     = eta[atom->type[i]];
      Hdia_inv[i] = 1. / eta[atom->type[i]];
      b_s[i]      = -(chi[atom->type[i]] + chizj[i]);
      b_t[i]      = -1.0;
      t[i] = t_hist[i][2] + 3 * (t_hist[i][0] - t_hist[i][1]);
      s[i] = 4*(s_hist[i][0]+s_hist[i][2])-(6*s_hist[i][1]+s_hist[i][3]);
    } else {
      // atoms outside the group act as fixed charges on the s-solution only
      s[i] = atom->q[i];
      t[i] = 0.0;
    }
  }

  pack_flag = 2;
  comm->forward_comm(this); //Dist_vector(s);
  pack_flag = 3;
  comm->forward_comm(this); //Dist_vector(t);
}

/* ----------------------------------------------------------------------
   threaded build of the sparse H matrix (shielded coulomb).  Serial
   sum-scan over per-atom filtered neighbor counts gives contiguous,
   non-overlapping CSR blocks, so the two per-atom fill passes are race-free
   and reproduce the serial FixQEqShielded::compute_H() layout.
------------------------------------------------------------------------- */

void FixQEqShieldedOMP::compute_H_thr()
{
  int *ilist, *numneigh, **firstneigh;
  int *type = atom->type;
  double **x = atom->x;
  int *mask = atom->mask;

  const int inum = list->inum;
  ilist = list->ilist;
  numneigh = list->numneigh;
  firstneigh = list->firstneigh;

  // pass 1: count neighbors within cutoff for each atom

#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic,50) default(shared)
#endif
  for (int ii = 0; ii < inum; ii++) {
    const int i = ilist[ii];
    const bool igroup = mask[i] & groupbit;
    const int *jlist = firstneigh[i];
    const int jnum = numneigh[i];
    int cnt = 0;
    for (int jj = 0; jj < jnum; jj++) {
      const int j = jlist[jj] & NEIGHMASK;
      if (!igroup && !(mask[j] & groupbit)) continue;
      const double dx = x[j][0] - x[i][0];
      const double dy = x[j][1] - x[i][1];
      const double dz = x[j][2] - x[i][2];
      if (dx*dx + dy*dy + dz*dz <= cutoff_sq) cnt++;
    }
    H.numnbrs[i] = cnt;
  }

  // serial sum-scan: assign contiguous CSR offsets in ilist order

  m_fill = 0;
  for (int ii = 0; ii < inum; ii++) {
    const int i = ilist[ii];
    // include the rows of atoms outside the group for their fixed charges
    H.firstnbr[i] = m_fill;
    m_fill += H.numnbrs[i];
  }

  // pass 2: fill each atom's contiguous block (race-free)

#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic,50) default(shared)
#endif
  for (int ii = 0; ii < inum; ii++) {
    const int i = ilist[ii];
    const bool igroup = mask[i] & groupbit;
    const int *jlist = firstneigh[i];
    const int jnum = numneigh[i];
    const int itype = type[i];
    int mfill = H.firstnbr[i];
    for (int jj = 0; jj < jnum; jj++) {
      const int j = jlist[jj] & NEIGHMASK;
      if (!igroup && !(mask[j] & groupbit)) continue;
      const double dx = x[j][0] - x[i][0];
      const double dy = x[j][1] - x[i][1];
      const double dz = x[j][2] - x[i][2];
      const double r_sqr = dx*dx + dy*dy + dz*dz;
      if (r_sqr <= cutoff_sq) {
        H.jlist[mfill] = j;
        H.val[mfill] = 0.5 * calculate_H(sqrt(r_sqr), shld[itype][type[j]]);
        mfill++;
      }
    }
  }
}

/* ---------------------------------------------------------------------- */

void FixQEqShieldedOMP::sparse_matvec(sparse_matrix *A, double *x, double *b)
{
  nlocal = atom->nlocal;
  nall = atom->nlocal + atom->nghost;
  sparse_matvec_omp(A, nlocal, nullptr, nall, comm->nthreads, atom->mask, groupbit, Hdia, nullptr,
                    x, b);
}
