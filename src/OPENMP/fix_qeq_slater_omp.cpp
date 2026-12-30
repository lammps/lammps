// clang-format off
/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   This software is distributed under the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#include "fix_qeq_slater_omp.h"

#include "atom.h"
#include "comm.h"
#include "error.h"
#include "force.h"
#include "kspace.h"
#include "math_const.h"
#include "neigh_list.h"
#include "neighbor.h"
#include "update.h"

#include <cmath>

#if defined(_OPENMP)
#include <omp.h>
#endif

#include "omp_compat.h"

using namespace LAMMPS_NS;
using namespace MathConst;

/* ---------------------------------------------------------------------- */

FixQEqSlaterOMP::FixQEqSlaterOMP(LAMMPS *lmp, int narg, char **arg) :
  FixQEqSlater(lmp, narg, arg), QEqSparseOMP(memory)
{
}

/* ---------------------------------------------------------------------- */

void FixQEqSlaterOMP::pre_force(int /*vflag*/)
{
  if (update->ntimestep % nevery) return;

  nlocal = atom->nlocal;
  nall = atom->nlocal + atom->nghost;

  if (atom->nmax > nmax) reallocate_storage();

  if (nlocal > n_cap*DANGER_ZONE || m_fill > m_cap*DANGER_ZONE)
    reallocate_matrix();

  ensure_b_temp(comm->nthreads, atom->nmax, "qeq/slater/omp:b_temp");

  init_matvec_thr();
  matvecs = solve_st();
  calculate_Q();

  if (force->kspace) force->kspace->qsum_qsq();
}

/* ---------------------------------------------------------------------- */

void FixQEqSlaterOMP::init_matvec_thr()
{
  compute_H_thr();

  int inum, ii, i;
  int *ilist;

  inum = list->inum;
  ilist = list->ilist;
  const double woself = 0.50*erfc(alpha*cutoff)/cutoff + alpha/MY_PIS;

  for (ii = 0; ii < inum; ++ii) {
    i = ilist[ii];
    if (atom->mask[i] & groupbit) {
      Hdia[i]     = eta[atom->type[i]] - 2.0*force->qqr2e*woself;
      // keep unshifted 1/eta preconditioner (differs from shifted Hdia)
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
   threaded build of the slater H matrix.  Two-pass (count -> serial
   sum-scan offsets -> fill) gives contiguous, non-overlapping CSR blocks
   that reproduce FixQEqSlater::compute_H().  The per-i chizj accumulation
   stays local to each atom's block, so no cross-atom race occurs.
------------------------------------------------------------------------- */

void FixQEqSlaterOMP::compute_H_thr()
{
  int *ilist, *numneigh, **firstneigh;
  int *type = atom->type;
  double **x = atom->x;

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
    const int *jlist = firstneigh[i];
    const int jnum = numneigh[i];
    int cnt = 0;
    for (int jj = 0; jj < jnum; jj++) {
      const int j = jlist[jj] & NEIGHMASK;
      const double dx = x[i][0] - x[j][0];
      const double dy = x[i][1] - x[j][1];
      const double dz = x[i][2] - x[j][2];
      if (dx*dx + dy*dy + dz*dz <= cutoff_sq) cnt++;
    }
    H.numnbrs[i] = cnt;
  }

  // serial sum-scan: assign contiguous CSR offsets in ilist order

  m_fill = 0;
  for (int ii = 0; ii < inum; ii++) {
    const int i = ilist[ii];
    H.firstnbr[i] = m_fill;
    m_fill += H.numnbrs[i];
  }

  // check before filling the matrix to avoid writing past its end

  if (m_fill >= H.m)
    error->one(FLERR,"Fix qeq/slater/omp has insufficient H "
                     "matrix size: m_fill={} H.m={}\n",m_fill,H.m);

  // pass 2: fill each atom's contiguous block (race-free)

#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic,50) default(shared)
#endif
  for (int ii = 0; ii < inum; ii++) {
    const int i = ilist[ii];
    const int itype = type[i];
    const double zei = zeta[itype];
    const int *jlist = firstneigh[i];
    const int jnum = numneigh[i];
    int mfill = H.firstnbr[i];
    double zjtmp = 0.0;

    for (int jj = 0; jj < jnum; jj++) {
      const int j = jlist[jj] & NEIGHMASK;
      const int jtype = type[j];
      const double zej = zeta[jtype];
      const double zj = zcore[jtype];

      const double dx = x[i][0] - x[j][0];
      const double dy = x[i][1] - x[j][1];
      const double dz = x[i][2] - x[j][2];
      const double rsq = dx*dx + dy*dy + dz*dz;
      if (rsq > cutoff_sq) continue;

      const double r = sqrt(rsq);
      H.jlist[mfill] = j;
      if (vtype == 0)
        H.val[mfill] = calculate_H(zei, zej, zj, r, zjtmp);
      else if (vtype == 1)
        H.val[mfill] = calculate_H_wolf(zei, zej, zj, r, zjtmp);
      else if (vtype == 2)
        H.val[mfill] = calculate_H_dsf(zei, zej, zj, r, zjtmp);
      mfill++;
    }
    chizj[i] = zjtmp;
  }

}

/* ---------------------------------------------------------------------- */

void FixQEqSlaterOMP::sparse_matvec(sparse_matrix *A, double *x, double *b)
{
  nlocal = atom->nlocal;
  nall = atom->nlocal + atom->nghost;
  sparse_matvec_omp(A, nlocal, nullptr, nall, comm->nthreads, atom->mask, groupbit, Hdia, nullptr,
                    x, b);
}
