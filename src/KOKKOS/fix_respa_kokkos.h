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

#ifdef FIX_CLASS
// clang-format off
FixStyle(RESPA/kk,FixRespaKokkos);
// clang-format on
#else

// clang-format off
#ifndef LMP_FIX_RESPA_KOKKOS_H
#define LMP_FIX_RESPA_KOKKOS_H

#include "fix_respa.h"
#include "kokkos_base.h"
#include "kokkos_type.h"

namespace LAMMPS_NS {

// the per-level forces of run_style respa/kk, which works on the device
// copies of the atom data like run_style verlet/kk.  f_level of the base
// class points into the host side of k_f_level, so code that reads it on the
// host sees the usual layout once the host side is synced

class FixRespaKokkos : public FixRespa, public KokkosBase {
  friend class RespaKokkos;

 public:
  FixRespaKokkos(class LAMMPS *, int, char **);
  ~FixRespaKokkos() override;

  void grow_arrays(int) override;
  void copy_arrays(int, int, int) override;
  int pack_exchange(int, double *) override;
  int unpack_exchange(int, double *) override;

  int pack_exchange_kokkos(const int &nsend, DAT::tdual_double_2d_lr &k_buf,
                           DAT::tdual_int_1d k_sendlist,
                           DAT::tdual_int_1d k_copylist,
                           ExecutionSpace space) override;
  void unpack_exchange_kokkos(DAT::tdual_double_2d_lr &k_buf,
                              DAT::tdual_int_1d &k_indices, int nrecv,
                              int nrecv1, int nextrarecv1,
                              ExecutionSpace space) override;
  void sort_kokkos(Kokkos::BinSort<KeyViewType, BinOp> &Sorter) override;
  void sync_host_for_sort() override;
  void modified_host_for_sort() override;

 protected:
  DAT::tdual_double_3d_lr k_f_level;
};

}

#endif
#endif
