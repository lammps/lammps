// clang-format off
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
   Contributing authors: Aidan Thompson, Christian Trott, SNL
------------------------------------------------------------------------- */

#include "sna.h"

#include "comm.h"
#include "error.h"
#include "math_const.h"
#include "math_special.h"
#include "memory.h"

#include <cmath>

using namespace std;
using namespace LAMMPS_NS;
using namespace MathConst;
using namespace MathSpecial;

/* ----------------------------------------------------------------------

   this implementation is based on the method outlined
   in Bartok[1], using formulae from VMK[2].

   for the Clebsch-Gordan coefficients, we
   convert the VMK half-integral labels
   a, b, c, alpha, beta, gamma
   to array offsets j1, j2, j, m1, m2, m
   using the following relations:

   j1 = 2*a
   j2 = 2*b
   j =  2*c

   m1 = alpha+a      2*alpha = 2*m1 - j1
   m2 = beta+b    or 2*beta = 2*m2 - j2
   m =  gamma+c      2*gamma = 2*m - j

   in this way:

   -a <= alpha <= a
   -b <= beta <= b
   -c <= gamma <= c

   becomes:

   0 <= m1 <= j1
   0 <= m2 <= j2
   0 <= m <= j

   and the requirement that
   a+b+c be integral implies that
   j1+j2+j must be even.
   The requirement that:

   gamma = alpha+beta

   becomes:

   2*m - j = 2*m1 - j1 + 2*m2 - j2

   Similarly, for the Wigner U-functions U(J,m,m') we
   convert the half-integral labels J,m,m' to
   array offsets j,ma,mb:

   j = 2*J
   ma = J+m
   mb = J+m'

   so that:

   0 <= j <= 2*Jmax
   0 <= ma, mb <= j.

   For the bispectrum components B(J1,J2,J) we convert to:

   j1 = 2*J1
   j2 = 2*J2
   j = 2*J

   and the requirement:

   |J1-J2| <= J <= J1+J2, for j1+j2+j integral

   becomes:

   |j1-j2| <= j <= j1+j2, for j1+j2+j even integer

   or

   j = |j1-j2|, |j1-j2|+2,...,j1+j2-2,j1+j2

   [1] Albert Bartok-Partay, "Gaussian Approximation..."
   Doctoral Thesis, Cambridge University, (2009)

   [2] D. A. Varshalovich, A. N. Moskalev, and V. K. Khersonskii,
   "Quantum Theory of Angular Momentum," World Scientific (1988)

------------------------------------------------------------------------- */

SNA::SNA(LAMMPS* lmp, double rfac0_in, int twojmax_in,
         double rmin0_in, int switch_flag_in, int bzero_flag_in,
         int chem_flag_in, int bnorm_flag_in, int wselfall_flag_in,
         int nelements_in, int switch_inner_flag_in) : Pointers(lmp)
{
  wself = 1.0;

  rfac0 = rfac0_in;
  rmin0 = rmin0_in;
  switch_flag = switch_flag_in;
  switch_inner_flag = switch_inner_flag_in;
  bzero_flag = bzero_flag_in;
  chem_flag = chem_flag_in;
  bnorm_flag = bnorm_flag_in;
  wselfall_flag = wselfall_flag_in;

  if (bnorm_flag != chem_flag)
    lmp->error->warning(FLERR, "bnormflag and chemflag are not equal."
                        "This is probably not what you intended");

  if (chem_flag)
    nelements = nelements_in;
  else
    nelements = 1;

  twojmax = twojmax_in;

  compute_ncoeff();

  rij = nullptr;
  inside = nullptr;
  wj = nullptr;
  rcutij = nullptr;
  sinnerij = nullptr;
  dinnerij = nullptr;
  element = nullptr;
  nmax = 0;
  idxz = nullptr;
  idxb = nullptr;
  ulist_r_ij = nullptr;
  ulist_i_ij = nullptr;
  r_ij = nullptr;
  z0_ij = nullptr;
  dz0dr_ij = nullptr;
  r0inv_ij = nullptr;
  sfac_ij = nullptr;

  build_indexlist();
  create_twojmax_arrays();

  if (bzero_flag) {
    double www = wself*wself*wself;
    for (int j = 0; j <= twojmax; j++)
      if (bnorm_flag)
        bzero[j] = www;
      else
        bzero[j] = www*(j+1);
  }

}

/* ---------------------------------------------------------------------- */

SNA::~SNA()
{
  memory->destroy(rij);
  memory->destroy(inside);
  memory->destroy(wj);
  memory->destroy(rcutij);
  memory->destroy(sinnerij);
  memory->destroy(dinnerij);
  if (chem_flag) memory->destroy(element);
  memory->destroy(ulist_r_ij);
  memory->destroy(ulist_i_ij);
  memory->destroy(r_ij);
  memory->destroy(z0_ij);
  memory->destroy(dz0dr_ij);
  memory->destroy(r0inv_ij);
  memory->destroy(sfac_ij);
  delete[] idxz;
  delete[] idxb;
  destroy_twojmax_arrays();
}

void SNA::build_indexlist()
{

  // index list for cglist

  int jdim = twojmax + 1;
  memory->create(idxcg_block, jdim, jdim, jdim,
                 "sna:idxcg_block");

  int idxcg_count = 0;
  for (int j1 = 0; j1 <= twojmax; j1++)
    for (int j2 = 0; j2 <= j1; j2++)
      for (int j = j1 - j2; j <= MIN(twojmax, j1 + j2); j += 2) {
        idxcg_block[j1][j2][j] = idxcg_count;
        for (int m1 = 0; m1 <= j1; m1++)
          for (int m2 = 0; m2 <= j2; m2++)
            idxcg_count++;
      }
  idxcg_max = idxcg_count;

  // anti-diagonal packed index list for cg_diag
  memory->create(idxcg_diag_block, jdim, jdim, jdim, "sna:idxcg_diag_block");
  int diag_m_count = 0;
  int diag_val_count = 0;
  for (int j1 = 0; j1 <= twojmax; j1++)
    for (int j2 = 0; j2 <= j1; j2++)
      for (int j = j1 - j2; j <= MIN(twojmax, j1 + j2); j += 2) {
        idxcg_diag_block[j1][j2][j] = diag_m_count;
        const int off = (j1 + j2 - j) / 2;
        for (int m = 0; m <= j; m++) {
          const int M = m + off;
          const int m1_lo = MAX(0, M - j2);
          const int m1_hi = MIN(j1, M);
          diag_val_count += (m1_hi - m1_lo + 1);
          diag_m_count++;
        }
      }
  idxcg_diag_entries = diag_m_count;
  idxcg_diag_max = diag_val_count;
  memory->create(idxcg_diag, idxcg_diag_entries, "sna:idxcg_diag");
  diag_m_count = 0;
  diag_val_count = 0;
  for (int j1 = 0; j1 <= twojmax; j1++)
    for (int j2 = 0; j2 <= j1; j2++)
      for (int j = j1 - j2; j <= MIN(twojmax, j1 + j2); j += 2) {
        const int off = (j1 + j2 - j) / 2;
        for (int m = 0; m <= j; m++) {
          idxcg_diag[diag_m_count++] = diag_val_count;
          const int M = m + off;
          const int m1_lo = MAX(0, M - j2);
          const int m1_hi = MIN(j1, M);
          diag_val_count += (m1_hi - m1_lo + 1);
        }
      }

  // index list for uarray
  // need to include both halves

  memory->create(idxu_block, jdim,
                 "sna:idxu_block");

  int idxu_count = 0;

  for (int j = 0; j <= twojmax; j++) {
    idxu_block[j] = idxu_count;
    for (int mb = 0; mb <= j; mb++)
      for (int ma = 0; ma <= j; ma++)
        idxu_count++;
  }
  idxu_max = idxu_count;

  // index list for beta and B

  int idxb_count = 0;
  for (int j1 = 0; j1 <= twojmax; j1++)
    for (int j2 = 0; j2 <= j1; j2++)
      for (int j = j1 - j2; j <= MIN(twojmax, j1 + j2); j += 2)
        if (j >= j1) idxb_count++;

  idxb_max = idxb_count;
  idxb = new SNA_BINDICES[idxb_max];

  idxb_count = 0;
  for (int j1 = 0; j1 <= twojmax; j1++)
    for (int j2 = 0; j2 <= j1; j2++)
      for (int j = j1 - j2; j <= MIN(twojmax, j1 + j2); j += 2)
        if (j >= j1) {
          idxb[idxb_count].j1 = j1;
          idxb[idxb_count].j2 = j2;
          idxb[idxb_count].j = j;
          idxb_count++;
        }

  // reverse index list for beta and b

  memory->create(idxb_block, jdim, jdim, jdim,
                 "sna:idxb_block");
  idxb_count = 0;
  for (int j1 = 0; j1 <= twojmax; j1++)
    for (int j2 = 0; j2 <= j1; j2++)
      for (int j = j1 - j2; j <= MIN(twojmax, j1 + j2); j += 2) {
        if (j >= j1) {
          idxb_block[j1][j2][j] = idxb_count;
          idxb_count++;
        }
      }

  // index list for zlist

  int idxz_count = 0;

  for (int j1 = 0; j1 <= twojmax; j1++)
    for (int j2 = 0; j2 <= j1; j2++)
      for (int j = j1 - j2; j <= MIN(twojmax, j1 + j2); j += 2)
        for (int mb = 0; 2*mb <= j; mb++)
          for (int ma = 0; ma <= j; ma++)
            idxz_count++;

  idxz_max = idxz_count;
  idxz = new SNA_ZINDICES[idxz_max];

  memory->create(idxz_block, jdim, jdim, jdim,
                 "sna:idxz_block");

  idxz_count = 0;
  for (int j1 = 0; j1 <= twojmax; j1++)
    for (int j2 = 0; j2 <= j1; j2++)
      for (int j = j1 - j2; j <= MIN(twojmax, j1 + j2); j += 2) {
        idxz_block[j1][j2][j] = idxz_count;

        // find right beta[jjb] entry
        // multiply and divide by j+1 factors
        // account for multiplicity of 1, 2, or 3

        for (int mb = 0; 2*mb <= j; mb++)
          for (int ma = 0; ma <= j; ma++) {
            idxz[idxz_count].j1 = j1;
            idxz[idxz_count].j2 = j2;
            idxz[idxz_count].j = j;
            idxz[idxz_count].ma1min = MAX(0, (2 * ma - j - j2 + j1) / 2);
            idxz[idxz_count].ma2max = (2 * ma - j - (2 * idxz[idxz_count].ma1min - j1) + j2) / 2;
            idxz[idxz_count].na = MIN(j1, (2 * ma - j + j2 + j1) / 2) - idxz[idxz_count].ma1min + 1;
            idxz[idxz_count].mb1min = MAX(0, (2 * mb - j - j2 + j1) / 2);
            idxz[idxz_count].mb2max = (2 * mb - j - (2 * idxz[idxz_count].mb1min - j1) + j2) / 2;
            idxz[idxz_count].nb = MIN(j1, (2 * mb - j + j2 + j1) / 2) - idxz[idxz_count].mb1min + 1;
            // apply to z(j1,j2,j,ma,mb) to unique element of y(j)

            const int jju = idxu_block[j] + (j+1)*mb + ma;
            idxz[idxz_count].jju = jju;

            idxz_count++;
          }
      }
}

/* ---------------------------------------------------------------------- */

void SNA::init()
{
  init_clebsch_gordan();
  //   print_clebsch_gordan();
  init_rootpqarray();
}

void SNA::grow_rij(int newnmax)
{
  if (newnmax <= nmax) return;

  nmax = newnmax;

  memory->destroy(rij);
  memory->destroy(inside);
  memory->destroy(wj);
  memory->destroy(rcutij);
  memory->destroy(sinnerij);
  memory->destroy(dinnerij);
  if (chem_flag) memory->destroy(element);
  memory->destroy(ulist_r_ij);
  memory->destroy(ulist_i_ij);
  memory->destroy(r_ij);
  memory->destroy(z0_ij);
  memory->destroy(dz0dr_ij);
  memory->destroy(r0inv_ij);
  memory->destroy(sfac_ij);
  memory->create(rij, nmax, 3, "pair:rij");
  memory->create(inside, nmax, "pair:inside");
  memory->create(wj, nmax, "pair:wj");
  memory->create(rcutij, nmax, "pair:rcutij");
  memory->create(sinnerij, nmax, "pair:sinnerij");
  memory->create(dinnerij, nmax, "pair:dinnerij");
  if (chem_flag) memory->create(element, nmax, "sna:element");
  memory->create(ulist_r_ij, nmax, idxu_max, "sna:ulist_ij");
  memory->create(ulist_i_ij, nmax, idxu_max, "sna:ulist_ij");
  memory->create(r_ij, nmax, "sna:r_ij");
  memory->create(z0_ij, nmax, "sna:z0_ij");
  memory->create(dz0dr_ij, nmax, "sna:dz0dr_ij");
  memory->create(r0inv_ij, nmax, "sna:r0inv_ij");
  memory->create(sfac_ij, nmax, "sna:sfac_ij");
}

/* ----------------------------------------------------------------------
   compute Ui by summing over neighbors j
------------------------------------------------------------------------- */

void SNA::compute_ui(int jnum, int ielem)
{
  double rsq, r, x, y, z, z0, theta0;

  // utot(j,ma,mb) = 0 for all j,ma,ma
  // utot(j,ma,ma) = 1 for all j,ma
  // for j in neighbors of i:
  //   compute r0 = (x,y,z,z0)
  //   utot(j,ma,mb) += u(r0;j,ma,mb) for all j,ma,mb

  zero_uarraytot(ielem);

  for (int j = 0; j < jnum; j++) {
    x = rij[j][0];
    y = rij[j][1];
    z = rij[j][2];
    rsq = x * x + y * y + z * z;
    r = sqrt(rsq);

    const double rscale0 = rfac0 * MY_PI / (rcutij[j] - rmin0);
    theta0 = (r - rmin0) * rscale0;
    const double cs = cos(theta0);
    const double sn = sin(theta0);
    z0 = r * cs / sn;

    r_ij[j] = r;
    z0_ij[j] = z0;
    dz0dr_ij[j] = z0 / r - (r * rscale0) * (rsq + z0 * z0) / rsq;
    r0inv_ij[j] = 1.0 / sqrt(rsq + z0 * z0);

    compute_uarray(x, y, z, z0, j);
    add_uarraytot(r, j);
  }

  // fill right half of ulisttot by inversion symmetry VMK 4.4(2) once per atom
  for (int jelem = 0; jelem < nelements; jelem++) {
    double *utot_r = &ulisttot_r[jelem * idxu_max];
    double *utot_i = &ulisttot_i[jelem * idxu_max];
    for (int j = 1; j <= twojmax; j++) {
      int jju = idxu_block[j];
      int jjup = jju + (j + 1) * (j + 1) - 1;
      int mbpar = 1;
      for (int mb = 0; 2 * mb < j; mb++) {
        int mapar = mbpar;
        for (int ma = 0; ma <= j; ma++) {
          if (mapar == 1) {
            utot_r[jjup] = utot_r[jju];
            utot_i[jjup] = -utot_i[jju];
          } else {
            utot_r[jjup] = -utot_r[jju];
            utot_i[jjup] = utot_i[jju];
          }
          mapar = -mapar;
          jju++;
          jjup--;
        }
        mbpar = -mbpar;
      }
    }
  }

}

/* ----------------------------------------------------------------------
   compute Zi by summing over products of Ui
------------------------------------------------------------------------- */

void SNA::compute_zi()
{
  double mr_stack[81];
  double mi_stack[81];
  double * _noalias const pr_buf = (twojmax <= 8) ? mr_stack : yi_pr;
  double * _noalias const pi_buf = (twojmax <= 8) ? mi_stack : yi_pi;
  const double * _noalias const cgd = cg_diag;
  const int * _noalias const idxd = idxcg_diag;

  int idouble = 0;
  for (int elem1 = 0; elem1 < nelements; elem1++) {
    const double * _noalias const utot1_r = &ulisttot_r[elem1 * idxu_max];
    const double * _noalias const utot1_i = &ulisttot_i[elem1 * idxu_max];
    for (int elem2 = 0; elem2 < nelements; elem2++) {
      const double * _noalias const utot2_r = &ulisttot_r[elem2 * idxu_max];
      const double * _noalias const utot2_i = &ulisttot_i[elem2 * idxu_max];
      double * _noalias const zptr_r = &zlist_r[idouble * idxz_max];
      double * _noalias const zptr_i = &zlist_i[idouble * idxz_max];

      for (int j1 = 0; j1 <= twojmax; j1++) {
        const int n1 = j1 + 1;
        const int idxu1 = idxu_block[j1];
        for (int j2 = 0; j2 <= j1; j2++) {
          const int n2 = j2 + 1;
          const int idxu2 = idxu_block[j2];
          const int jmin = j1 - j2;
          int jmax = MIN(twojmax, j1 + j2);
          if ((jmax - jmin) & 1) jmax--;
          const int mb_min = (j1 + j2 - jmax) / 2;
          const int mb_max = (j1 + j2) / 2;
          const int ma_min = (j1 + j2 - jmax) / 2;
          const int ma_max = (j1 + j2 + jmax) / 2;
          const bool sym = (j1 == j2) && (elem1 == elem2);

          for (int Mb = mb_min; Mb <= mb_max; Mb++) {
            const int j_start_mb = MAX(jmin, j1 + j2 - 2 * Mb);
            const int mb1_lo = MAX(0, Mb - j2);
            const int mb1_hi = MIN(j1, Mb);
            const int nb = mb1_hi - mb1_lo + 1;
            const int nb_eff = sym ? ((nb + 1) / 2) : nb;

            for (int Ma = ma_min; Ma <= ma_max; Ma++) {
              const int ma_abs = (2 * Ma >= j1 + j2) ? (2 * Ma - j1 - j2) : (j1 + j2 - 2 * Ma);
              const int j_lo = MAX(j_start_mb, ma_abs);
              const int ma1_lo = MAX(0, Ma - j2);
              const int ma1_hi = MIN(j1, Ma);
              const int na = ma1_hi - ma1_lo + 1;
              const int ma2_hi = Ma - ma1_lo;

              for (int ib = 0; ib < nb_eff; ib++) {
                const int mb1 = mb1_lo + ib;
                const int mb2 = Mb - mb1;
                const double w = (sym && (2 * ib < nb - 1)) ? 2.0 : 1.0;
                const double * _noalias const u1_r = utot1_r + idxu1 + n1 * mb1 + ma1_lo;
                const double * _noalias const u1_i = utot1_i + idxu1 + n1 * mb1 + ma1_lo;
                const double * _noalias const u2_r = utot2_r + idxu2 + n2 * mb2 + ma2_hi;
                const double * _noalias const u2_i = utot2_i + idxu2 + n2 * mb2 + ma2_hi;
                double * _noalias const mr = pr_buf + ib * na;
                double * _noalias const mi = pi_buf + ib * na;
                for (int ia = 0; ia < na; ia++) {
                  const double u1r = w * u1_r[ia];
                  const double u1i = w * u1_i[ia];
                  const double u2r = u2_r[-ia];
                  const double u2i = u2_i[-ia];
                  mr[ia] = u1r * u2r - u1i * u2i;
                  mi[ia] = u1r * u2i + u1i * u2r;
                }
              }

              for (int j = j_lo; j <= jmax; j += 2) {
                const int off = (j1 + j2 - j) / 2;
                const int ma = Ma - off;
                const int mb = Mb - off;
                const int blk = idxcg_diag_block[j1][j2][j];
                const double * _noalias const cga = cgd + idxd[blk + ma];
                const double * _noalias const cgb = cgd + idxd[blk + mb];

                double ztmp_r = 0.0;
                double ztmp_i = 0.0;
                for (int ib = 0; ib < nb_eff; ib++) {
                  const double * _noalias const mr = pr_buf + ib * na;
                  const double * _noalias const mi = pi_buf + ib * na;
                  double sr = 0.0;
                  double si = 0.0;
                  for (int ia = 0; ia < na; ia++) {
                    const double c = cga[ia];
                    sr += c * mr[ia];
                    si += c * mi[ia];
                  }
                  const double cb = cgb[ib];
                  ztmp_r += cb * sr;
                  ztmp_i += cb * si;
                }

                if (bnorm_flag) {
                  const double invj = 1.0 / (j + 1);
                  ztmp_r *= invj;
                  ztmp_i *= invj;
                }
                const int jjz = idxz_block[j1][j2][j] + (j + 1) * mb + ma;
                zptr_r[jjz] = ztmp_r;
                zptr_i[jjz] = ztmp_i;
              }
            }
          }
        }
      }
      idouble++;
    }
  }
}

/* ----------------------------------------------------------------------
   compute Yi from Ui without storing Zi, looping over (j1, j2, Mb, Ma) tiles
------------------------------------------------------------------------- */

void SNA::compute_yi(const double* beta)
{
  double mr_stack[81];
  double mi_stack[81];
  double * _noalias const pr_buf = (twojmax <= 8) ? mr_stack : yi_pr;
  double * _noalias const pi_buf = (twojmax <= 8) ? mi_stack : yi_pi;
  double * _noalias const beta_buf = yi_beta;
  const double * _noalias const cgd = cg_diag;
  const int * _noalias const idxd = idxcg_diag;

  for (int ielem1 = 0; ielem1 < nelements; ielem1++)
    for (int j = 0; j <= twojmax; j++) {
      int jju = idxu_block[j];
      for (int mb = 0; 2*mb <= j; mb++)
        for (int ma = 0; ma <= j; ma++) {
          ylist_r[ielem1*idxu_max+jju] = 0.0;
          ylist_i[ielem1*idxu_max+jju] = 0.0;
          jju++;
        }
    }

  for (int elem1 = 0; elem1 < nelements; elem1++) {
    const double * _noalias const utot1_r = &ulisttot_r[elem1 * idxu_max];
    const double * _noalias const utot1_i = &ulisttot_i[elem1 * idxu_max];
    for (int elem2 = 0; elem2 < nelements; elem2++) {
      const double * _noalias const utot2_r = &ulisttot_r[elem2 * idxu_max];
      const double * _noalias const utot2_i = &ulisttot_i[elem2 * idxu_max];

      for (int j1 = 0; j1 <= twojmax; j1++) {
        const int n1 = j1 + 1;
        const int idxu1 = idxu_block[j1];
        for (int j2 = 0; j2 <= j1; j2++) {
          const int n2 = j2 + 1;
          const int idxu2 = idxu_block[j2];
          const int jmin = j1 - j2;
          int jmax = MIN(twojmax, j1 + j2);
          if ((jmax - jmin) & 1) jmax--;
          const int nj_all = (jmax - jmin) / 2 + 1;

          // Precompute effective beta for each (j, elem3) once per (j1, j2) block
          for (int ij = 0; ij < nj_all; ij++) {
            const int j = jmin + 2 * ij;
            const double jscale = bnorm_flag ? (1.0 / (j + 1.0))
                                             : ((j1 > j) ? ((j1 + 1.0) / (j + 1.0)) : 1.0);
            for (int elem3 = 0; elem3 < nelements; elem3++) {
              double betaj;
              if (j >= j1) {
                const int jjb = idxb_block[j1][j2][j];
                const int itriple = ((elem1 * nelements + elem2) * nelements + elem3) * idxb_max + jjb;
                betaj = beta[itriple];
                if (j1 == j) {
                  betaj += beta[((elem3 * nelements + elem2) * nelements + elem1) * idxb_max + jjb];
                  if (j2 == j)
                    betaj += beta[((elem1 * nelements + elem3) * nelements + elem2) * idxb_max + jjb];
                }
              } else if (j >= j2) {
                const int jjb = idxb_block[j][j2][j1];
                const int itriple = ((elem3 * nelements + elem2) * nelements + elem1) * idxb_max + jjb;
                betaj = beta[itriple];
                if (j2 == j)
                  betaj += beta[((elem2 * nelements + elem3) * nelements + elem1) * idxb_max + jjb];
              } else {
                const int jjb = idxb_block[j2][j][j1];
                const int itriple = ((elem2 * nelements + elem3) * nelements + elem1) * idxb_max + jjb;
                betaj = beta[itriple];
              }
              beta_buf[ij * nelements + elem3] = betaj * jscale;
            }
          }

          const int mb_min = (j1 + j2 - jmax) / 2;
          const int mb_max = (j1 + j2) / 2;
          const int ma_min = (j1 + j2 - jmax) / 2;
          const int ma_max = (j1 + j2 + jmax) / 2;
          const bool sym = (j1 == j2) && (elem1 == elem2);

          for (int Mb = mb_min; Mb <= mb_max; Mb++) {
            const int j_start_mb = MAX(jmin, j1 + j2 - 2 * Mb);
            const int mb1_lo = MAX(0, Mb - j2);
            const int mb1_hi = MIN(j1, Mb);
            const int nb = mb1_hi - mb1_lo + 1;
            const int nb_eff = sym ? ((nb + 1) / 2) : nb;

            for (int Ma = ma_min; Ma <= ma_max; Ma++) {
              const int ma_abs = (2 * Ma >= j1 + j2) ? (2 * Ma - j1 - j2) : (j1 + j2 - 2 * Ma);
              const int j_lo = MAX(j_start_mb, ma_abs);
              const int ma1_lo = MAX(0, Ma - j2);
              const int ma1_hi = MIN(j1, Ma);
              const int na = ma1_hi - ma1_lo + 1;
              const int ma2_hi = Ma - ma1_lo;

              // Build nb_eff x na complex outer-product tile once across all active j
              for (int ib = 0; ib < nb_eff; ib++) {
                const int mb1 = mb1_lo + ib;
                const int mb2 = Mb - mb1;
                const double w = (sym && (2 * ib < nb - 1)) ? 2.0 : 1.0;
                const double * _noalias const u1_r = utot1_r + idxu1 + n1 * mb1 + ma1_lo;
                const double * _noalias const u1_i = utot1_i + idxu1 + n1 * mb1 + ma1_lo;
                const double * _noalias const u2_r = utot2_r + idxu2 + n2 * mb2 + ma2_hi;
                const double * _noalias const u2_i = utot2_i + idxu2 + n2 * mb2 + ma2_hi;
                double * _noalias const mr = pr_buf + ib * na;
                double * _noalias const mi = pi_buf + ib * na;
                for (int ia = 0; ia < na; ia++) {
                  const double u1r = w * u1_r[ia];
                  const double u1i = w * u1_i[ia];
                  const double u2r = u2_r[-ia];
                  const double u2i = u2_i[-ia];
                  mr[ia] = u1r * u2r - u1i * u2i;
                  mi[ia] = u1r * u2i + u1i * u2r;
                }
              }

              for (int j = j_lo; j <= jmax; j += 2) {
                const int ij = (j - jmin) / 2;
                const int off = (j1 + j2 - j) / 2;
                const int ma = Ma - off;
                const int mb = Mb - off;
                const int blk = idxcg_diag_block[j1][j2][j];
                const double * _noalias const cga = cgd + idxd[blk + ma];
                const double * _noalias const cgb = cgd + idxd[blk + mb];

                double ztmp_r = 0.0;
                double ztmp_i = 0.0;
                for (int ib = 0; ib < nb_eff; ib++) {
                  const double * _noalias const mr = pr_buf + ib * na;
                  const double * _noalias const mi = pi_buf + ib * na;
                  double sr = 0.0;
                  double si = 0.0;
                  for (int ia = 0; ia < na; ia++) {
                    const double c = cga[ia];
                    sr += c * mr[ia];
                    si += c * mi[ia];
                  }
                  const double cb = cgb[ib];
                  ztmp_r += cb * sr;
                  ztmp_i += cb * si;
                }

                const int jju = idxu_block[j] + (j + 1) * mb + ma;
                if (nelements == 1) {
                  const double betaj = beta_buf[ij];
                  ylist_r[jju] += betaj * ztmp_r;
                  ylist_i[jju] += betaj * ztmp_i;
                } else {
                  const double *const bptr = beta_buf + ij * nelements;
                  for (int elem3 = 0; elem3 < nelements; elem3++) {
                    const double betaj = bptr[elem3];
                    ylist_r[elem3 * idxu_max + jju] += betaj * ztmp_r;
                    ylist_i[elem3 * idxu_max + jju] += betaj * ztmp_i;
                  }
                }
              }
            }
          }
        }
      }
    }
  }
}

/* ----------------------------------------------------------------------
   compute dEidRj
------------------------------------------------------------------------- */

void SNA::compute_deidrj(double* dedr)
{
  double dedr4[4] = {0.0, 0.0, 0.0, 0.0};

  const int jelem = elem_duarray;
  const double *const yr = &ylist_r[jelem * idxu_max];
  const double *const yi = &ylist_i[jelem * idxu_max];
  const double *const dur = dulist_r;
  const double *const dui = dulist_i;

  for (int j = 0; j <= twojmax; j++) {
    int jju = idxu_block[j];

    for (int mb = 0; 2*mb < j; mb++)
      for (int ma = 0; ma <= j; ma++) {
        const double *const dudr_r = &dur[4 * jju];
        const double *const dudr_i = &dui[4 * jju];
        const double jjjmambyarray_r = yr[jju];
        const double jjjmambyarray_i = yi[jju];

        for (int k = 0; k < 4; k++)
          dedr4[k] +=
            dudr_r[k] * jjjmambyarray_r +
            dudr_i[k] * jjjmambyarray_i;
        jju++;
      }

    // For j even, handle middle column

    if (j%2 == 0) {
      int mb = j/2;
      for (int ma = 0; ma < mb; ma++) {
        const double *const dudr_r = &dur[4 * jju];
        const double *const dudr_i = &dui[4 * jju];
        const double jjjmambyarray_r = yr[jju];
        const double jjjmambyarray_i = yi[jju];

        for (int k = 0; k < 4; k++)
          dedr4[k] +=
            dudr_r[k] * jjjmambyarray_r +
            dudr_i[k] * jjjmambyarray_i;
        jju++;
      }

      const double *const dudr_r = &dur[4 * jju];
      const double *const dudr_i = &dui[4 * jju];
      const double jjjmambyarray_r = yr[jju];
      const double jjjmambyarray_i = yi[jju];

      for (int k = 0; k < 4; k++)
        dedr4[k] +=
          (dudr_r[k] * jjjmambyarray_r +
           dudr_i[k] * jjjmambyarray_i)*0.5;
    }
  }

  for (int k = 0; k < 3; k++)
    dedr[k] = 2.0 * dedr4[k];
}

/* ----------------------------------------------------------------------
   compute dEidRj directly via reverse-mode adjoint of Wigner U-recursion
------------------------------------------------------------------------- */

void SNA::compute_deidrj_adjoint(int jj, double *dedr)
{
  const double rcut = rcutij[jj];
  const double x = rij[jj][0];
  const double y = rij[jj][1];
  const double z = rij[jj][2];
  const double r = r_ij[jj];
  const double z0 = z0_ij[jj];
  const double dz0dr = dz0dr_ij[jj];
  const double r0inv = r0inv_ij[jj];

  const double rinv = 1.0 / r;
  const double ux = x * rinv;
  const double uy = y * rinv;
  const double uz = z * rinv;

  const double a_r = z0 * r0inv;
  const double a_i = -z * r0inv;
  const double b_r = y * r0inv;
  const double b_i = -x * r0inv;

  const double dr0invdr = -cube(r0inv) * (r + z0 * dz0dr);
  const double uvec[3] = {ux, uy, uz};
  double da_r[3], da_i[3], db_r[3], db_i[3];
  for (int k = 0; k < 3; k++) {
    const double dr0 = dr0invdr * uvec[k];
    const double dz0k = dz0dr * uvec[k];
    da_r[k] = dz0k * r0inv + z0 * dr0;
    da_i[k] = -z * dr0;
    db_r[k] = y * dr0;
    db_i[k] = -x * dr0;
  }
  da_i[2] -= r0inv;
  db_i[0] -= r0inv;
  db_r[1] += r0inv;

  const int jelem = chem_flag ? element[jj] : 0;
  const double *const yr = &ylist_r[jelem * idxu_max];
  const double *const yi = &ylist_i[jelem * idxu_max];
  const double *const ulist_r = ulist_r_ij[jj];
  const double *const ulist_i = ulist_i_ij[jj];
  double *const ar = adj_r;
  double *const ai = adj_i;

  // Seed adjoint with active left-half ylist entries and compute <tilde_y, u>
  double sum_uy = 0.0;
  for (int j = 0; j <= twojmax; j++) {
    int jju = idxu_block[j];
    for (int mb = 0; 2 * mb < j; mb++) {
      for (int ma = 0; ma <= j; ma++) {
        const double yrv = yr[jju];
        const double yiv = yi[jju];
        ar[jju] = yrv;
        ai[jju] = yiv;
        sum_uy += yrv * ulist_r[jju] + yiv * ulist_i[jju];
        jju++;
      }
    }
    if ((j & 1) == 0) {
      const int mb = j / 2;
      for (int ma = 0; ma < mb; ma++) {
        const double yrv = yr[jju];
        const double yiv = yi[jju];
        ar[jju] = yrv;
        ai[jju] = yiv;
        sum_uy += yrv * ulist_r[jju] + yiv * ulist_i[jju];
        jju++;
      }
      const double yrv = 0.5 * yr[jju];
      const double yiv = 0.5 * yi[jju];
      ar[jju] = yrv;
      ai[jju] = yiv;
      sum_uy += yrv * ulist_r[jju] + yiv * ulist_i[jju];
      jju++;
      for (int ma = mb + 1; ma <= j; ma++) {
        ar[jju] = 0.0;
        ai[jju] = 0.0;
        jju++;
      }
    } else if (j < twojmax) {
      // Zero the single mirror column mb = j/2 + 1 read by level j+1
      const int mb_dst = j / 2 + 1;
      int jju_d = idxu_block[j] + (j + 1) * mb_dst;
      for (int ma = 0; ma <= j; ma++) {
        ar[jju_d + ma] = 0.0;
        ai[jju_d + ma] = 0.0;
      }
    }
  }

  // Reverse pass from j = twojmax down to 1
  double dE_dar = 0.0;
  double dE_dai = 0.0;
  double dE_dbr = 0.0;
  double dE_dbi = 0.0;

  for (int j = twojmax; j >= 1; j--) {
    // Adjoint of single-column mirror for odd j < twojmax
    if ((j & 1) && j < twojmax) {
      const int mb_src = j / 2;
      const int mb_dst = mb_src + 1;
      int jju_s = idxu_block[j] + (j + 1) * mb_src;
      int jju_d = idxu_block[j] + (j + 1) * mb_dst + j;
      int mapar = (mb_src & 1) ? -1 : 1;
      for (int ma = 0; ma <= j; ma++) {
        if (mapar == 1) {
          ar[jju_s] += ar[jju_d];
          ai[jju_s] -= ai[jju_d];
        } else {
          ar[jju_s] -= ar[jju_d];
          ai[jju_s] += ai[jju_d];
        }
        mapar = -mapar;
        jju_s++;
        jju_d--;
      }
    }

    int jju = idxu_block[j];
    int jjup = idxu_block[j - 1];
    for (int mb = 0; 2 * mb <= j; mb++) {
      const double *const rpq = rootpqarray[j - mb];
      for (int ma = 0; ma < j; ma++) {
        const double ar0 = ar[jju];
        const double ai0 = ai[jju];
        const double ar1 = ar[jju + 1];
        const double ai1 = ai[jju + 1];
        const double ur = ulist_r[jjup];
        const double ui = ulist_i[jjup];
        const double p1 = rpq[j - ma];
        const double p2 = rpq[ma + 1];

        dE_dar += p1 * (ar0 * ur + ai0 * ui);
        dE_dai += p1 * (ar0 * ui - ai0 * ur);
        dE_dbr -= p2 * (ar1 * ur + ai1 * ui);
        dE_dbi -= p2 * (ar1 * ui - ai1 * ur);

        ar[jjup] += p1 * (ar0 * a_r - ai0 * a_i) - p2 * (ar1 * b_r - ai1 * b_i);
        ai[jjup] += p1 * (ar0 * a_i + ai0 * a_r) - p2 * (ar1 * b_i + ai1 * b_r);
        jju++;
        jjup++;
      }
      jju++;
    }
  }

  const double w = wj[jj];
  const double sfac = sfac_ij[jj];
  const double dsfac = compute_dsfac(r, rcut, sinnerij[jj], dinnerij[jj]) * w;
  const double c_u = 2.0 * dsfac * sum_uy;
  const double c_s = 2.0 * sfac;

  for (int k = 0; k < 3; k++) {
    dedr[k] = c_u * uvec[k] + c_s * (dE_dar * da_r[k] + dE_dai * da_i[k] +
                                     dE_dbr * db_r[k] + dE_dbi * db_i[k]);
  }
}

/* ----------------------------------------------------------------------
   compute Bi by summing conj(Ui)*Zi
------------------------------------------------------------------------- */

void SNA::compute_bi(int ielem) {
  // for j1 = 0,...,twojmax
  //   for j2 = 0,twojmax
  //     for j = |j1-j2|,Min(twojmax,j1+j2),2
  //        b(j1,j2,j) = 0
  //        for mb = 0,...,jmid
  //          for ma = 0,...,j
  //            b(j1,j2,j) +=
  //              2*Conj(u(j,ma,mb))*z(j1,j2,j,ma,mb)

  int itriple = 0;
  int idouble = 0;
  for (int elem1 = 0; elem1 < nelements; elem1++)
    for (int elem2 = 0; elem2 < nelements; elem2++) {

      double *zptr_r = &zlist_r[idouble*idxz_max];
      double *zptr_i = &zlist_i[idouble*idxz_max];

      for (int elem3 = 0; elem3 < nelements; elem3++) {
        for (int jjb = 0; jjb < idxb_max; jjb++) {
          const int j1 = idxb[jjb].j1;
          const int j2 = idxb[jjb].j2;
          const int j = idxb[jjb].j;

          int jjz = idxz_block[j1][j2][j];
          int jju = idxu_block[j];
          double sumzu = 0.0;
          for (int mb = 0; 2 * mb < j; mb++)
            for (int ma = 0; ma <= j; ma++) {
              sumzu += ulisttot_r[elem3*idxu_max+jju] * zptr_r[jjz] +
                       ulisttot_i[elem3*idxu_max+jju] * zptr_i[jjz];
              jjz++;
              jju++;
            } // end loop over ma, mb

          // For j even, handle middle column

          if (j % 2 == 0) {
            int mb = j / 2;
            for (int ma = 0; ma < mb; ma++) {
              sumzu += ulisttot_r[elem3*idxu_max+jju] * zptr_r[jjz] +
                       ulisttot_i[elem3*idxu_max+jju] * zptr_i[jjz];
              jjz++;
              jju++;
            }

            sumzu += 0.5 * (ulisttot_r[elem3*idxu_max+jju] * zptr_r[jjz] +
                            ulisttot_i[elem3*idxu_max+jju] * zptr_i[jjz]);
          } // end if jeven

          blist[itriple*idxb_max+jjb] = 2.0 * sumzu;

        }
        itriple++;
      }
      idouble++;
    }

  // apply bzero shift

  if (bzero_flag) {
    if (!wselfall_flag) {
      itriple = (ielem*nelements+ielem)*nelements+ielem;
      for (int jjb = 0; jjb < idxb_max; jjb++) {
        const int j = idxb[jjb].j;
        blist[itriple*idxb_max+jjb] -= bzero[j];
      } // end loop over JJ
    } else {
      int itriple = 0;
      for (int elem1 = 0; elem1 < nelements; elem1++)
        for (int elem2 = 0; elem2 < nelements; elem2++) {
          for (int elem3 = 0; elem3 < nelements; elem3++) {
            for (int jjb = 0; jjb < idxb_max; jjb++) {
              const int j = idxb[jjb].j;
              blist[itriple*idxb_max+jjb] -= bzero[j];
            } // end loop over JJ
            itriple++;
          } // end loop over elem3
        } // end loop over elem1,elem2
    }
  }
}

/* ----------------------------------------------------------------------
   calculate derivative of Bi w.r.t. atom j
   variant using indexlist for j1,j2,j
   variant using symmetry relation
------------------------------------------------------------------------- */

void SNA::compute_dbidrj()
{
  // for j1 = 0,...,twojmax
  //   for j2 = 0,twojmax
  //     for j = |j1-j2|,Min(twojmax,j1+j2),2
  //        zdb = 0
  //        for mb = 0,...,jmid
  //          for ma = 0,...,j
  //            zdb +=
  //              Conj(dudr(j,ma,mb))*z(j1,j2,j,ma,mb)
  //        dbdr(j1,j2,j) += 2*zdb
  //        zdb = 0
  //        for mb1 = 0,...,j1mid
  //          for ma1 = 0,...,j1
  //            zdb +=
  //              Conj(dudr(j1,ma1,mb1))*z(j,j2,j1,ma1,mb1)
  //        dbdr(j1,j2,j) += 2*zdb*(j+1)/(j1+1)
  //        zdb = 0
  //        for mb2 = 0,...,j2mid
  //          for ma2 = 0,...,j2
  //            zdb +=
  //              Conj(dudr(j2,ma2,mb2))*z(j1,j,j2,ma2,mb2)
  //        dbdr(j1,j2,j) += 2*zdb*(j+1)/(j2+1)

  double* dbdr;
  double* dudr_r, *dudr_i;
  double sumzdu_r[3];
  double* zptr_r;
  double* zptr_i;
  int jjz, jju;

  int idouble;
  int itriple;

  // set all the derivatives to zero once

  for (int jjb = 0; jjb < idxb_max; jjb++) {

    for (int elem1 = 0; elem1 < nelements; elem1++)
      for (int elem2 = 0; elem2 < nelements; elem2++)
        for (int elem3 = 0; elem3 < nelements; elem3++) {

          itriple = (elem1 * nelements + elem2) * nelements + elem3;

          dbdr = dblist[itriple*idxb_max+jjb];
          dbdr[0] = 0.0;
          dbdr[1] = 0.0;
          dbdr[2] = 0.0;
        }

  }

  int elem3 = elem_duarray;

  for (int jjb = 0; jjb < idxb_max; jjb++) {
    const int j1 = idxb[jjb].j1;
    const int j2 = idxb[jjb].j2;
    const int j = idxb[jjb].j;


    // Sum terms Conj(dudr(j,ma,mb))*z(j1,j2,j,ma,mb)

    for (int elem1 = 0; elem1 < nelements; elem1++)
      for (int elem2 = 0; elem2 < nelements; elem2++) {

        jjz = idxz_block[j1][j2][j];
        jju = idxu_block[j];
        idouble = elem1*nelements+elem2;
        itriple = (elem1*nelements+elem2)*nelements+elem3;
        dbdr = dblist[itriple*idxb_max+jjb];
        zptr_r = &zlist_r[idouble*idxz_max];
        zptr_i = &zlist_i[idouble*idxz_max];

        for (int k = 0; k < 3; k++)
          sumzdu_r[k] = 0.0;

        for (int mb = 0; 2 * mb < j; mb++)
          for (int ma = 0; ma <= j; ma++) {
            dudr_r = &dulist_r[4 * jju];
            dudr_i = &dulist_i[4 * jju];
            for (int k = 0; k < 3; k++)
              sumzdu_r[k] +=
                  dudr_r[k] * zptr_r[jjz] +
                  dudr_i[k] * zptr_i[jjz];
            jjz++;
            jju++;
          } //end loop over ma mb

        // For j even, handle middle column

        if (j % 2 == 0) {
          int mb = j / 2;
          for (int ma = 0; ma < mb; ma++) {
            dudr_r = &dulist_r[4 * jju];
            dudr_i = &dulist_i[4 * jju];
            for (int k = 0; k < 3; k++)
              sumzdu_r[k] +=
                  dudr_r[k] * zptr_r[jjz] +
                  dudr_i[k] * zptr_i[jjz];
            jjz++;
            jju++;
          }
          dudr_r = &dulist_r[4 * jju];
          dudr_i = &dulist_i[4 * jju];
          for (int k = 0; k < 3; k++)
            sumzdu_r[k] +=
                (dudr_r[k] * zptr_r[jjz] +
                 dudr_i[k] * zptr_i[jjz]) * 0.5;
          // jjz++;
          // jju++;
        } // end if jeven

        for (int k = 0; k < 3; k++)
          dbdr[k] += 2.0 * sumzdu_r[k];
        // Sum over Conj(dudr(j1,ma1,mb1))*z(j,j2,j1,ma1,mb1)

        double j1fac = (j + 1) / (j1 + 1.0);

        idouble = elem1*nelements+elem2;
        itriple = (elem3*nelements+elem2)*nelements+elem1;
        dbdr = dblist[itriple*idxb_max+jjb];
        jjz = idxz_block[j][j2][j1];
        jju = idxu_block[j1];
        zptr_r = &zlist_r[idouble*idxz_max];
        zptr_i = &zlist_i[idouble*idxz_max];

        for (int k = 0; k < 3; k++)
          sumzdu_r[k] = 0.0;

        for (int mb = 0; 2 * mb < j1; mb++)
          for (int ma = 0; ma <= j1; ma++) {
            dudr_r = &dulist_r[4 * jju];
            dudr_i = &dulist_i[4 * jju];
            for (int k = 0; k < 3; k++)
              sumzdu_r[k] +=
                  dudr_r[k] * zptr_r[jjz] +
                  dudr_i[k] * zptr_i[jjz];
            jjz++;
            jju++;
          } //end loop over ma mb

        // For j1 even, handle middle column

        if (j1 % 2 == 0) {
          int mb = j1 / 2;
          for (int ma = 0; ma < mb; ma++) {
            dudr_r = &dulist_r[4 * jju];
            dudr_i = &dulist_i[4 * jju];
            for (int k = 0; k < 3; k++)
              sumzdu_r[k] +=
                  dudr_r[k] * zptr_r[jjz] +
                  dudr_i[k] * zptr_i[jjz];
            jjz++;
            jju++;
          }
          dudr_r = &dulist_r[4 * jju];
          dudr_i = &dulist_i[4 * jju];
          for (int k = 0; k < 3; k++)
            sumzdu_r[k] +=
                (dudr_r[k] * zptr_r[jjz] +
                 dudr_i[k] * zptr_i[jjz]) * 0.5;
          // jjz++;
          // jju++;
        } // end if j1even

        for (int k = 0; k < 3; k++)
          if (bnorm_flag)
            dbdr[k] += 2.0 * sumzdu_r[k];
          else
            dbdr[k] += 2.0 * sumzdu_r[k] * j1fac;

        // Sum over Conj(dudr(j2,ma2,mb2))*z(j,j1,j2,ma2,mb2)

        double j2fac = (j + 1) / (j2 + 1.0);

        idouble = elem2*nelements+elem1;
        itriple = (elem1*nelements+elem3)*nelements+elem2;
        dbdr = dblist[itriple*idxb_max+jjb];
        jjz = idxz_block[j][j1][j2];
        jju = idxu_block[j2];
        zptr_r = &zlist_r[idouble*idxz_max];
        zptr_i = &zlist_i[idouble*idxz_max];

        for (int k = 0; k < 3; k++)
          sumzdu_r[k] = 0.0;

        for (int mb = 0; 2 * mb < j2; mb++)
          for (int ma = 0; ma <= j2; ma++) {
            dudr_r = &dulist_r[4 * jju];
            dudr_i = &dulist_i[4 * jju];
            for (int k = 0; k < 3; k++)
              sumzdu_r[k] +=
                  dudr_r[k] * zptr_r[jjz] +
                  dudr_i[k] * zptr_i[jjz];
            jjz++;
            jju++;
          } //end loop over ma mb

        // For j2 even, handle middle column

        if (j2 % 2 == 0) {
          int mb = j2 / 2;
          for (int ma = 0; ma < mb; ma++) {
            dudr_r = &dulist_r[4 * jju];
            dudr_i = &dulist_i[4 * jju];
            for (int k = 0; k < 3; k++)
              sumzdu_r[k] +=
                  dudr_r[k] * zptr_r[jjz] +
                  dudr_i[k] * zptr_i[jjz];
            jjz++;
            jju++;
          }
          dudr_r = &dulist_r[4 * jju];
          dudr_i = &dulist_i[4 * jju];
          for (int k = 0; k < 3; k++)
            sumzdu_r[k] +=
                (dudr_r[k] * zptr_r[jjz] +
                 dudr_i[k] * zptr_i[jjz]) * 0.5;
          // jjz++;
          // jju++;
        } // end if j2even

        for (int k = 0; k < 3; k++)
          if (bnorm_flag)
            dbdr[k] += 2.0 * sumzdu_r[k];
          else
            dbdr[k] += 2.0 * sumzdu_r[k] * j2fac;

      }
  } //end loop over j1 j2 j

}

/* ----------------------------------------------------------------------
   calculate derivative of Ui w.r.t. atom j
------------------------------------------------------------------------- */

void SNA::compute_duidrj(int jj)
{
  double rsq, r, x, y, z, z0, theta0, cs, sn;
  double dz0dr;
  double rcut = rcutij[jj];

  x = rij[jj][0];
  y = rij[jj][1];
  z = rij[jj][2];
  rsq = x * x + y * y + z * z;
  r = sqrt(rsq);
  double rscale0 = rfac0 * MY_PI / (rcut - rmin0);
  theta0 = (r - rmin0) * rscale0;
  cs = cos(theta0);
  sn = sin(theta0);
  z0 = r * cs / sn;
  dz0dr = z0 / r - (r*rscale0) * (rsq + z0 * z0) / rsq;

  if (chem_flag) elem_duarray = element[jj];
  else elem_duarray = 0;

  compute_duarray(x, y, z, z0, r, dz0dr, wj[jj], rcut, jj);
}

/* ---------------------------------------------------------------------- */

void SNA::zero_uarraytot(int ielem)
{
  for (int jelem = 0; jelem < nelements; jelem++)
  for (int j = 0; j <= twojmax; j++) {
    int jju = idxu_block[j];
    for (int mb = 0; mb <= j; mb++) {
      for (int ma = 0; ma <= j; ma++) {
        ulisttot_r[jelem*idxu_max+jju] = 0.0;
        ulisttot_i[jelem*idxu_max+jju] = 0.0;

        // utot(j,ma,ma) = wself, sometimes
        if (jelem == ielem || wselfall_flag)
          if (ma==mb)
          ulisttot_r[jelem*idxu_max+jju] = wself; ///// double check this
        jju++;
      }
    }
  }
}

/* ----------------------------------------------------------------------
   add Wigner U-functions for one neighbor to the total
------------------------------------------------------------------------- */

void SNA::add_uarraytot(double r, int jj)
{
  double sfac;
  int jelem;

  sfac = compute_sfac(r, rcutij[jj], sinnerij[jj], dinnerij[jj]);
  sfac *= wj[jj];
  sfac_ij[jj] = sfac;

  if (chem_flag) jelem = element[jj];
  else jelem = 0;

  const double* ulist_r = ulist_r_ij[jj];
  const double* ulist_i = ulist_i_ij[jj];
  double* utot_r = &ulisttot_r[jelem * idxu_max];
  double* utot_i = &ulisttot_i[jelem * idxu_max];

  for (int j = 0; j <= twojmax; j++) {
    int jju = idxu_block[j];
    const int nleft = (j / 2 + 1) * (j + 1);
    for (int idx = 0; idx < nleft; idx++) {
      utot_r[jju + idx] += sfac * ulist_r[jju + idx];
      utot_i[jju + idx] += sfac * ulist_i[jju + idx];
    }
  }
}

/* ----------------------------------------------------------------------
   compute Wigner U-functions for one neighbor
------------------------------------------------------------------------- */

void SNA::compute_uarray(double x, double y, double z,
                         double z0, int jj)
{
  double r0inv;
  double a_r, b_r, a_i, b_i;

  // compute Cayley-Klein parameters for unit quaternion

  r0inv = r0inv_ij[jj];
  a_r = r0inv * z0;
  a_i = -r0inv * z;
  b_r = r0inv * y;
  b_i = -r0inv * x;

  // VMK Section 4.8.2

  double* ulist_r = ulist_r_ij[jj];
  double* ulist_i = ulist_i_ij[jj];

  ulist_r[0] = 1.0;
  ulist_i[0] = 0.0;

  for (int j = 1; j <= twojmax; j++) {
    int jju = idxu_block[j];
    int jjup = idxu_block[j-1];

    // fill in left side of matrix layer from previous layer

    for (int mb = 0; 2*mb <= j; mb++) {
      const double *const rpq = rootpqarray[j - mb];
      double cur_r = 0.0;
      double cur_i = 0.0;

      for (int ma = 0; ma < j; ma++) {
        const double ur = ulist_r[jjup];
        const double ui = ulist_i[jjup];

        const double rpq1 = rpq[j - ma];
        ulist_r[jju] = cur_r + rpq1 * (a_r * ur + a_i * ui);
        ulist_i[jju] = cur_i + rpq1 * (a_r * ui - a_i * ur);

        const double rpq2 = rpq[ma + 1];
        cur_r = -rpq2 * (b_r * ur + b_i * ui);
        cur_i = -rpq2 * (b_r * ui - b_i * ur);
        jju++;
        jjup++;
      }
      ulist_r[jju] = cur_r;
      ulist_i[jju] = cur_i;
      jju++;
    }

    // Only odd j < twojmax need the single column mb = j/2 + 1 for level j+1.
    // Even j already have all columns needed by j+1 in the left half.
    if ((j & 1) && j < twojmax) {
      const int mb_src = j / 2;
      const int mb_dst = mb_src + 1;
      int jju_s = idxu_block[j] + (j + 1) * mb_src;
      int jju_d = idxu_block[j] + (j + 1) * mb_dst + j;
      int mapar = (mb_src & 1) ? -1 : 1;
      for (int ma = 0; ma <= j; ma++) {
        if (mapar == 1) {
          ulist_r[jju_d] = ulist_r[jju_s];
          ulist_i[jju_d] = -ulist_i[jju_s];
        } else {
          ulist_r[jju_d] = -ulist_r[jju_s];
          ulist_i[jju_d] = ulist_i[jju_s];
        }
        mapar = -mapar;
        jju_s++;
        jju_d--;
      }
    }
  }
}

/* ----------------------------------------------------------------------
   Compute derivatives of Wigner U-functions for one neighbor
   see comments in compute_uarray()
------------------------------------------------------------------------- */

void SNA::compute_duarray(double x, double y, double z,
                          double z0, double r, double dz0dr,
                          double wj, double rcut, int jj)
{
  double r0inv;
  double a_r, a_i, b_r, b_i;
  double da_r[4], da_i[4], db_r[4], db_i[4];
  double dz0[3], dr0inv[3], dr0invdr;

  double rinv = 1.0 / r;
  double ux = x * rinv;
  double uy = y * rinv;
  double uz = z * rinv;

  r0inv = r0inv_ij[jj];
  a_r = z0 * r0inv;
  a_i = -z * r0inv;
  b_r = y * r0inv;
  b_i = -x * r0inv;

  dr0invdr = -cube(r0inv) * (r + z0 * dz0dr);

  dr0inv[0] = dr0invdr * ux;
  dr0inv[1] = dr0invdr * uy;
  dr0inv[2] = dr0invdr * uz;

  dz0[0] = dz0dr * ux;
  dz0[1] = dz0dr * uy;
  dz0[2] = dz0dr * uz;

  for (int k = 0; k < 3; k++) {
    da_r[k] = dz0[k] * r0inv + z0 * dr0inv[k];
    da_i[k] = -z * dr0inv[k];
    db_r[k] = y * dr0inv[k];
    db_i[k] = -x * dr0inv[k];
  }
  da_r[3] = 0.0;
  da_i[3] = 0.0;
  db_r[3] = 0.0;
  db_i[3] = 0.0;

  da_i[2] += -r0inv;
  db_i[0] += -r0inv;
  db_r[1] += r0inv;

  const double *const ulist_r = ulist_r_ij[jj];
  const double *const ulist_i = ulist_i_ij[jj];
  double *const dur = dulist_r;
  double *const dui = dulist_i;

  for (int k = 0; k < 4; k++) {
    dur[k] = 0.0;
    dui[k] = 0.0;
  }

  for (int j = 1; j <= twojmax; j++) {
    int jju = idxu_block[j];
    int jjup = idxu_block[j-1];
    for (int mb = 0; 2*mb <= j; mb++) {
      const double *const rpq = rootpqarray[j - mb];
      double cur_r[4] = {0.0, 0.0, 0.0, 0.0};
      double cur_i[4] = {0.0, 0.0, 0.0, 0.0};

      for (int ma = 0; ma < j; ma++) {
        const double ur = ulist_r[jjup];
        const double ui = ulist_i[jjup];
        const double *const dur_p = &dur[4 * jjup];
        const double *const dui_p = &dui[4 * jjup];
        double *const dur_c = &dur[4 * jju];
        double *const dui_c = &dui[4 * jju];

        const double rpq1 = rpq[j - ma];
        const double rpq2 = -rpq[ma + 1];
        for (int k = 0; k < 4; k++) {
          const double drp = dur_p[k];
          const double dip = dui_p[k];
          dur_c[k] = cur_r[k] +
            rpq1 * (da_r[k] * ur + da_i[k] * ui + a_r * drp + a_i * dip);
          dui_c[k] = cur_i[k] +
            rpq1 * (da_r[k] * ui - da_i[k] * ur + a_r * dip - a_i * drp);
          cur_r[k] = rpq2 * (db_r[k] * ur + db_i[k] * ui + b_r * drp + b_i * dip);
          cur_i[k] = rpq2 * (db_r[k] * ui - db_i[k] * ur + b_r * dip - b_i * drp);
        }
        jju++;
        jjup++;
      }
      double *const dur_end = &dur[4 * jju];
      double *const dui_end = &dui[4 * jju];
      for (int k = 0; k < 4; k++) {
        dur_end[k] = cur_r[k];
        dui_end[k] = cur_i[k];
      }
      jju++;
    }

    // Only odd j < twojmax need the single column mb = j/2 + 1 for level j+1.
    if ((j & 1) && j < twojmax) {
      const int mb_src = j / 2;
      const int mb_dst = mb_src + 1;
      int jju_s = idxu_block[j] + (j + 1) * mb_src;
      int jju_d = idxu_block[j] + (j + 1) * mb_dst + j;
      int mapar = (mb_src & 1) ? -1 : 1;
      for (int ma = 0; ma <= j; ma++) {
        const double *const sr = &dur[4 * jju_s];
        const double *const si = &dui[4 * jju_s];
        double *const dr = &dur[4 * jju_d];
        double *const di = &dui[4 * jju_d];
        if (mapar == 1) {
          for (int k = 0; k < 4; k++) {
            dr[k] = sr[k];
            di[k] = -si[k];
          }
        } else {
          for (int k = 0; k < 4; k++) {
            dr[k] = -sr[k];
            di[k] = si[k];
          }
        }
        mapar = -mapar;
        jju_s++;
        jju_d--;
      }
    }
  }

  double sfac = compute_sfac(r, rcut, sinnerij[jj], dinnerij[jj]);
  double dsfac = compute_dsfac(r, rcut, sinnerij[jj], dinnerij[jj]);

  sfac *= wj;
  dsfac *= wj;
  const double dsfac_u[4] = {dsfac * ux, dsfac * uy, dsfac * uz, 0.0};
  for (int j = 0; j <= twojmax; j++) {
    int jju = idxu_block[j];
    const int nleft = (j / 2 + 1) * (j + 1);
    for (int idx = 0; idx < nleft; idx++) {
      const double ur = ulist_r[jju + idx];
      const double ui = ulist_i[jju + idx];
      double *const dr = &dur[4 * (jju + idx)];
      double *const di = &dui[4 * (jju + idx)];
      for (int k = 0; k < 4; k++) {
        dr[k] = dsfac_u[k] * ur + sfac * dr[k];
        di[k] = dsfac_u[k] * ui + sfac * di[k];
      }
    }
  }
}

/* ----------------------------------------------------------------------
   memory usage of arrays
------------------------------------------------------------------------- */

double SNA::memory_usage()
{
  int jdimpq = twojmax + 2;
  int jdim = twojmax + 1;
  double bytes;

  bytes = 0;

  bytes += (double)jdimpq*jdimpq * sizeof(double);               // pqarray
  bytes += (double)idxcg_max * sizeof(double);                   // cglist

  bytes += (double)nmax * idxu_max * sizeof(double) * 2;         // ulist_ij
  bytes += (double)idxu_max * nelements * sizeof(double) * 2;    // ulisttot
  bytes += (double)idxu_max * 4 * sizeof(double) * 2;            // dulist

  bytes += (double)idxz_max * ndoubles * sizeof(double) * 2;     // zlist
  bytes += (double)idxb_max * ntriples * sizeof(double);         // blist
  bytes += (double)idxb_max * ntriples * 3 * sizeof(double);     // dblist
  bytes += (double)idxu_max * nelements * sizeof(double) * 2;    // ylist
  bytes += (double)idxu_max * sizeof(double) * 2;                // adj
  bytes += (double)jdim * jdim * sizeof(double) * 2;             // yi_pr/pi
  bytes += (double)jdim * nelements * sizeof(double);            // yi_beta
  bytes += (double)idxcg_diag_max * sizeof(double);              // cg_diag
  bytes += (double)idxcg_diag_entries * sizeof(int);             // idxcg_diag
  bytes += (double)jdim * jdim * jdim * sizeof(int);             // idxcg_diag_block
  bytes += (double)nmax * 5 * sizeof(double);                    // cached neighbor scalars

  bytes += (double)jdim * jdim * jdim * sizeof(int);             // idxcg_block
  bytes += (double)jdim * sizeof(int);                           // idxu_block
  bytes += (double)jdim * jdim * jdim * sizeof(int);             // idxz_block
  bytes += (double)jdim * jdim * jdim * sizeof(int);             // idxb_block

  bytes += (double)idxz_max * sizeof(SNA_ZINDICES);              // idxz
  bytes += (double)idxb_max * sizeof(SNA_BINDICES);              // idxb

  if (bzero_flag)
  bytes += (double)jdim * sizeof(double);                        // bzero

  bytes += (double)nmax * 3 * sizeof(double);                    // rij
  bytes += (double)nmax * sizeof(int);                           // inside
  bytes += (double)nmax * sizeof(double);                        // wj
  bytes += (double)nmax * sizeof(double);                        // rcutij
  bytes += (double)nmax * sizeof(double);                      // sinnerij
  bytes += (double)nmax * sizeof(double);                      // dinnerij
  if (chem_flag) bytes += (double)nmax * sizeof(int);            // element

  return bytes;
}
/* ---------------------------------------------------------------------- */

void SNA::create_twojmax_arrays()
{
  int jdimpq = twojmax + 2;
  int jdim = twojmax + 1;
  memory->create(rootpqarray, jdimpq, jdimpq,
                 "sna:rootpqarray");
  memory->create(cglist, idxcg_max, "sna:cglist");
  memory->create(ulisttot_r, idxu_max*nelements, "sna:ulisttot");
  memory->create(ulisttot_i, idxu_max*nelements, "sna:ulisttot");
  memory->create(dulist_r, idxu_max * 4, "sna:dulist");
  memory->create(dulist_i, idxu_max * 4, "sna:dulist");
  memory->create(zlist_r, idxz_max*ndoubles, "sna:zlist");
  memory->create(zlist_i, idxz_max*ndoubles, "sna:zlist");
  memory->create(blist, idxb_max*ntriples, "sna:blist");
  memory->create(dblist, idxb_max*ntriples, 3, "sna:dblist");
  memory->create(ylist_r, idxu_max*nelements, "sna:ylist");
  memory->create(ylist_i, idxu_max*nelements, "sna:ylist");
  memory->create(adj_r, idxu_max, "sna:adj");
  memory->create(adj_i, idxu_max, "sna:adj");
  memory->create(yi_pr, jdim * jdim, "sna:yi_pr");
  memory->create(yi_pi, jdim * jdim, "sna:yi_pi");
  memory->create(yi_beta, jdim * nelements, "sna:yi_beta");
  memory->create(cg_diag, idxcg_diag_max, "sna:cg_diag");

  if (bzero_flag)
    memory->create(bzero, twojmax+1,"sna:bzero");
  else
    bzero = nullptr;

}

/* ---------------------------------------------------------------------- */

void SNA::destroy_twojmax_arrays()
{
  memory->destroy(rootpqarray);
  memory->destroy(cglist);
  memory->destroy(ulisttot_r);
  memory->destroy(ulisttot_i);
  memory->destroy(dulist_r);
  memory->destroy(dulist_i);
  memory->destroy(zlist_r);
  memory->destroy(zlist_i);
  memory->destroy(blist);
  memory->destroy(dblist);
  memory->destroy(ylist_r);
  memory->destroy(ylist_i);
  memory->destroy(adj_r);
  memory->destroy(adj_i);
  memory->destroy(yi_pr);
  memory->destroy(yi_pi);
  memory->destroy(yi_beta);
  memory->destroy(cg_diag);
  memory->destroy(idxcg_diag);
  memory->destroy(idxcg_diag_block);

  memory->destroy(idxcg_block);
  memory->destroy(idxu_block);
  memory->destroy(idxz_block);
  memory->destroy(idxb_block);

  if (bzero_flag)
    memory->destroy(bzero);

}

/* ----------------------------------------------------------------------
   the function delta given by VMK Eq. 8.2(1)
------------------------------------------------------------------------- */

double SNA::deltacg(int j1, int j2, int j)
{
  double sfaccg = factorial((j1 + j2 + j) / 2 + 1);
  return sqrt(factorial((j1 + j2 - j) / 2) *
              factorial((j1 - j2 + j) / 2) *
              factorial((-j1 + j2 + j) / 2) / sfaccg);
}

/* ----------------------------------------------------------------------
   assign Clebsch-Gordan coefficients using
   the quasi-binomial formula VMK 8.2.1(3)
------------------------------------------------------------------------- */

void SNA::init_clebsch_gordan()
{
  double sum,dcg,sfaccg;
  int m, aa2, bb2, cc2;
  int ifac;

  int idxcg_count = 0;
  for (int j1 = 0; j1 <= twojmax; j1++)
    for (int j2 = 0; j2 <= j1; j2++)
      for (int j = j1 - j2; j <= MIN(twojmax, j1 + j2); j += 2) {
        for (int m1 = 0; m1 <= j1; m1++) {
          aa2 = 2 * m1 - j1;

          for (int m2 = 0; m2 <= j2; m2++) {

            // -c <= cc <= c

            bb2 = 2 * m2 - j2;
            m = (aa2 + bb2 + j) / 2;

            if (m < 0 || m > j) {
              cglist[idxcg_count] = 0.0;
              idxcg_count++;
              continue;
            }

            sum = 0.0;

            for (int z = MAX(0, MAX(-(j - j2 + aa2)
                                    / 2, -(j - j1 - bb2) / 2));
                 z <= MIN((j1 + j2 - j) / 2,
                          MIN((j1 - aa2) / 2, (j2 + bb2) / 2));
                 z++) {
              ifac = z % 2 ? -1 : 1;
              sum += ifac /
                (factorial(z) *
                 factorial((j1 + j2 - j) / 2 - z) *
                 factorial((j1 - aa2) / 2 - z) *
                 factorial((j2 + bb2) / 2 - z) *
                 factorial((j - j2 + aa2) / 2 + z) *
                 factorial((j - j1 - bb2) / 2 + z));
            }

            cc2 = 2 * m - j;
            dcg = deltacg(j1, j2, j);
            sfaccg = sqrt(factorial((j1 + aa2) / 2) *
                          factorial((j1 - aa2) / 2) *
                          factorial((j2 + bb2) / 2) *
                          factorial((j2 - bb2) / 2) *
                          factorial((j  + cc2) / 2) *
                          factorial((j  - cc2) / 2) *
                          (j + 1));

            cglist[idxcg_count] = sum * dcg * sfaccg;
            idxcg_count++;
          }
        }
      }

  // Pack anti-diagonals of cglist contiguously for unit-stride contractions
  int diag_val = 0;
  for (int j1 = 0; j1 <= twojmax; j1++)
    for (int j2 = 0; j2 <= j1; j2++)
      for (int j = j1 - j2; j <= MIN(twojmax, j1 + j2); j += 2) {
        const double *cgblock = cglist + idxcg_block[j1][j2][j];
        const int off = (j1 + j2 - j) / 2;
        for (int m = 0; m <= j; m++) {
          const int M = m + off;
          const int m1_lo = MAX(0, M - j2);
          const int m1_hi = MIN(j1, M);
          int icg = m1_lo * (j2 + 1) + (M - m1_lo);
          for (int m1 = m1_lo; m1 <= m1_hi; m1++) {
            cg_diag[diag_val++] = cgblock[icg];
            icg += j2;
          }
        }
      }
}

/* ----------------------------------------------------------------------
   print out values of Clebsch-Gordan coefficients
   format and notation follows VMK Table 8.11
------------------------------------------------------------------------- */

void SNA::print_clebsch_gordan()
{
  if (comm->me) return;

  int aa2, bb2, cc2;
  for (int j = 0; j <= twojmax; j += 1) {
    printf("c = %g\n",j/2.0);
    printf("a alpha b beta C_{a alpha b beta}^{c alpha+beta}\n");
    for (int j1 = 0; j1 <= twojmax; j1++)
      for (int j2 = 0; j2 <= j1; j2++)
        if (j1-j2 <= j && j1+j2 >= j && (j1+j2+j)%2 == 0) {
          int idxcg_count = idxcg_block[j1][j2][j];
          for (int m1 = 0; m1 <= j1; m1++) {
            aa2 = 2*m1-j1;
            for (int m2 = 0; m2 <= j2; m2++) {
              bb2 = 2*m2-j2;
              double cgtmp = cglist[idxcg_count];
              cc2 = aa2+bb2;
              if (cc2 >= -j && cc2 <= j)
                if (j1 != j2 || (aa2 > bb2 && aa2 >= -bb2) || (aa2 == bb2 && aa2 >= 0))
                  printf("%4g %4g %4g %4g %10.6g\n",
                         j1/2.0,aa2/2.0,j2/2.0,bb2/2.0,cgtmp);
              idxcg_count++;
            }
          }
        }
  }
}

/* ----------------------------------------------------------------------
   pre-compute table of sqrt[p/m2], p, q = 1,twojmax
   the p = 0, q = 0 entries are allocated and skipped for convenience.
------------------------------------------------------------------------- */

void SNA::init_rootpqarray()
{
  for (int q = 1; q <= twojmax; q++)
    for (int p = 1; p <= twojmax; p++)
      rootpqarray[q][p] = sqrt(static_cast<double>(p)/q);
}

/* ---------------------------------------------------------------------- */

void SNA::compute_ncoeff()
{
  int ncount;

  ncount = 0;

  for (int j1 = 0; j1 <= twojmax; j1++)
    for (int j2 = 0; j2 <= j1; j2++)
      for (int j = j1 - j2;
           j <= MIN(twojmax, j1 + j2); j += 2)
        if (j >= j1) ncount++;

  ndoubles = nelements*nelements;
  ntriples = nelements*nelements*nelements;
  if (chem_flag)
    ncoeff = ncount*ntriples;
  else
    ncoeff = ncount;
}

/* ---------------------------------------------------------------------- */

double SNA::compute_sfac(double r, double rcut, double sinner, double dinner)
{
  double sfac;

  // calculate sfac = sfac_outer

  if (switch_flag == 0) sfac = 1.0;
  else if (r <= rmin0) sfac = 1.0;
  else if (r > rcut) sfac = 0.0;
  else {
    double rcutfac = MY_PI / (rcut - rmin0);
    sfac = 0.5 * (cos((r - rmin0) * rcutfac) + 1.0);
  }

  // calculate sfac *= sfac_inner, rarely visited

  if (switch_inner_flag == 1 && r < sinner + dinner) {
    if (r > sinner - dinner) {
      double rcutfac = MY_PI2 / dinner;
      sfac *= 0.5 * (1.0 - cos(MY_PI2 + (r - sinner) * rcutfac));
    } else sfac = 0.0;
  }

  return sfac;
}

/* ---------------------------------------------------------------------- */

double SNA::compute_dsfac(double r, double rcut, double sinner, double dinner)
{
  double dsfac, sfac_outer, dsfac_outer, sfac_inner, dsfac_inner;
  if (switch_flag == 0) dsfac_outer = 0.0;
  else if (r <= rmin0) dsfac_outer = 0.0;
  else if (r > rcut) dsfac_outer = 0.0;
  else {
    double rcutfac = MY_PI / (rcut - rmin0);
    dsfac_outer = -0.5 * sin((r - rmin0) * rcutfac) * rcutfac;
  }

  // some duplicated computation, but rarely visited

  if (switch_inner_flag == 1 && r < sinner + dinner) {
    if (r > sinner - dinner) {

      // calculate sfac_outer

      if (switch_flag == 0) sfac_outer = 1.0;
      else if (r <= rmin0) sfac_outer = 1.0;
      else if (r > rcut) sfac_outer = 0.0;
      else {
        double rcutfac = MY_PI / (rcut - rmin0);
        sfac_outer = 0.5 * (cos((r - rmin0) * rcutfac) + 1.0);
      }

      // calculate sfac_inner

      double rcutfac = MY_PI2 / dinner;
      sfac_inner = 0.5 * (1.0 - cos(MY_PI2 + (r - sinner) * rcutfac));
      dsfac_inner = 0.5 * rcutfac * sin(MY_PI2 + (r - sinner) * rcutfac);
      dsfac = dsfac_outer*sfac_inner + sfac_outer*dsfac_inner;
    } else dsfac = 0.0;
  } else dsfac = dsfac_outer;

  return dsfac;
}
