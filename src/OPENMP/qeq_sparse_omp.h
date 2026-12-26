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

#ifndef LMP_QEQ_SPARSE_OMP_H
#define LMP_QEQ_SPARSE_OMP_H

#include "memory.h"
#include "qeq_sparse.h"

#include <algorithm>

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace LAMMPS_NS {

/* ----------------------------------------------------------------------
   OpenMP symmetric sparse matrix-vector products and per-thread scatter
   buffer management shared by the QEQ and REAXFF OpenMP charge
   equilibration fixes.
------------------------------------------------------------------------- */

class QEqSparseOMP {
 protected:
  Memory *qeq_mem;
  double **b_temp;
  int nthreads_btmp;
  int nmax_btmp;

  explicit QEqSparseOMP(Memory *mem) : qeq_mem(mem), b_temp(nullptr), nthreads_btmp(0), nmax_btmp(0)
  {
  }

  ~QEqSparseOMP() { free_b_temp(); }

  QEqSparseOMP(const QEqSparseOMP &) = delete;
  QEqSparseOMP &operator=(const QEqSparseOMP &) = delete;

  void ensure_b_temp(int nthreads, int size, const char *name)
  {
    const int alloc_nthreads = std::max(nthreads, 1);
    const int alloc_size = std::max(size, 1);
    if ((alloc_nthreads != nthreads_btmp) || (alloc_size > nmax_btmp)) {
      free_b_temp();
      nthreads_btmp = alloc_nthreads;
      nmax_btmp = alloc_size;
      qeq_mem->create(b_temp, nthreads_btmp, nmax_btmp, name);
    }
  }

  void free_b_temp()
  {
    qeq_mem->destroy(b_temp);
    nthreads_btmp = 0;
    nmax_btmp = 0;
  }

  [[nodiscard]] double b_temp_bytes() const
  { return (double) nthreads_btmp * nmax_btmp * sizeof(double); }

  // diag is per-atom when type is null, or indexed by type[i] otherwise

  void sparse_matvec_omp(const QEqSparse::sparse_matrix *A, int nrows, const int *ilist, int nall,
                         int nthreads, const int *mask, int groupbit, const double *diag,
                         const int *type, const double *x, double *b)
  {
#if defined(_OPENMP)
#pragma omp parallel default(shared)
#endif
    {
      int tid = 0;
#if defined(_OPENMP)
      tid = omp_get_thread_num();
#endif

      double *const bt = b_temp[tid];
      for (int i = 0; i < nall; ++i) bt[i] = 0.0;

      // include rows of atoms outside the fix group for their fixed charges

#if defined(_OPENMP)
#pragma omp for schedule(dynamic, 50)
#endif
      for (int ii = 0; ii < nrows; ++ii) {
        const int i = ilist ? ilist[ii] : ii;
        const double x_i = x[i];
        double bi = (mask[i] & groupbit) ? (type ? diag[type[i]] : diag[i]) * x_i : 0.0;
        const int end_j = A->firstnbr[i] + A->numnbrs[i];
        for (int itr_j = A->firstnbr[i]; itr_j < end_j; ++itr_j) {
          const int j = A->jlist[itr_j];
          const double v = A->val[itr_j];
          bi += v * x[j];
          bt[j] += v * x_i;
        }
        bt[i] += bi;
      }

#if defined(_OPENMP)
#pragma omp for schedule(static)
#endif
      for (int i = 0; i < nall; ++i) {
        double sum = 0.0;
        for (int t = 0; t < nthreads; ++t) sum += b_temp[t][i];
        b[i] = sum;
      }
    }
  }

  template <bool INTERLEAVED>
  void dual_sparse_matvec_omp(const QEqSparse::sparse_matrix *A, int nrows, const int *ilist,
                              int nall, int nthreads, const int *mask, int groupbit,
                              const double *diag, const int *type, const double *x1,
                              const double *x2, double *b)
  {
#if defined(_OPENMP)
#pragma omp parallel default(shared)
#endif
    {
      int tid = 0;
#if defined(_OPENMP)
      tid = omp_get_thread_num();
#endif

      double *const bt = b_temp[tid];
      for (int i = 0; i < 2 * nall; ++i) bt[i] = 0.0;

      // include rows of atoms outside the fix group for their fixed charges

#if defined(_OPENMP)
#pragma omp for schedule(dynamic, 50)
#endif
      for (int ii = 0; ii < nrows; ++ii) {
        const int i = ilist ? ilist[ii] : ii;
        double x1_i, x2_i;
        if (INTERLEAVED) {
          x1_i = x1[2 * i];
          x2_i = x1[2 * i + 1];
        } else {
          x1_i = x1[i];
          x2_i = x2[i];
        }
        double b0 = 0.0, b1 = 0.0;
        if (mask[i] & groupbit) {
          const double diag_i = type ? diag[type[i]] : diag[i];
          b0 = diag_i * x1_i;
          b1 = diag_i * x2_i;
        }
        const int end_j = A->firstnbr[i] + A->numnbrs[i];
        for (int itr_j = A->firstnbr[i]; itr_j < end_j; ++itr_j) {
          const int j = A->jlist[itr_j];
          const double v = A->val[itr_j];
          if (INTERLEAVED) {
            b0 += v * x1[2 * j];
            b1 += v * x1[2 * j + 1];
          } else {
            b0 += v * x1[j];
            b1 += v * x2[j];
          }
          bt[2 * j] += v * x1_i;
          bt[2 * j + 1] += v * x2_i;
        }
        bt[2 * i] += b0;
        bt[2 * i + 1] += b1;
      }

#if defined(_OPENMP)
#pragma omp for schedule(static)
#endif
      for (int i = 0; i < 2 * nall; ++i) {
        double sum = 0.0;
        for (int t = 0; t < nthreads; ++t) sum += b_temp[t][i];
        b[i] = sum;
      }
    }
  }
};

}    // namespace LAMMPS_NS

#endif
