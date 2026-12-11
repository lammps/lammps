/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#ifndef LMP_QEQ_SPARSE_H
#define LMP_QEQ_SPARSE_H

namespace LAMMPS_NS {

/* ----------------------------------------------------------------------
   CSR sparse matrix type and serial symmetric sparse matrix-vector
   product shared by the charge equilibration fixes in QEQ and REAXFF.
------------------------------------------------------------------------- */

class QEqSparse {
 public:
  struct sparse_matrix {
    int n, m;
    int *firstnbr;
    int *numnbrs;
    int *jlist;
    double *val;
  };

 protected:
  // diag is per-atom when type is null, or indexed by type[i] otherwise

  static void sparse_matvec_serial(const sparse_matrix *A, int nrows, const int *ilist, int nlocal,
                                   int nall, const int *mask, int groupbit, const double *diag,
                                   const int *type, const double *x, double *b)
  {
    for (int ii = 0; ii < nrows; ++ii) {
      const int i = ilist ? ilist[ii] : ii;
      b[i] = (mask[i] & groupbit) ? (type ? diag[type[i]] : diag[i]) * x[i] : 0.0;
    }

    for (int i = nlocal; i < nall; ++i) b[i] = 0.0;

    // include rows of atoms outside the fix group for their fixed charges

    for (int ii = 0; ii < nrows; ++ii) {
      const int i = ilist ? ilist[ii] : ii;
      const double x_i = x[i];
      double bi = b[i];
      const int end_j = A->firstnbr[i] + A->numnbrs[i];
      for (int itr_j = A->firstnbr[i]; itr_j < end_j; ++itr_j) {
        const int j = A->jlist[itr_j];
        const double v = A->val[itr_j];
        bi += v * x[j];
        b[j] += v * x_i;
      }
      b[i] = bi;
    }
  }
};

}    // namespace LAMMPS_NS

#endif
