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

#ifdef PAIR_CLASS
// clang-format off
PairStyle(zero/kk,PairZeroKokkos<LMPDeviceType>);
PairStyle(zero/kk/device,PairZeroKokkos<LMPDeviceType>);
PairStyle(zero/kk/host,PairZeroKokkos<LMPHostType>);
// clang-format on
#else

// clang-format off
#ifndef LMP_PAIR_ZERO_KOKKOS_H
#define LMP_PAIR_ZERO_KOKKOS_H

#include "pair_kokkos.h"
#include "pair_zero.h"

namespace LAMMPS_NS {

template<class DeviceType>
class PairZeroKokkos : public PairZero {
 public:
  typedef DeviceType device_type;
  typedef ArrayTypes<DeviceType> AT;

  PairZeroKokkos(class LAMMPS *);

  void compute(int, int) override;
  void init_style() override;

 protected:
  typename AT::t_kkfloat_1d_3_lr x;
  typename AT::t_kkacc_1d_3 f;

  int neighflag;

  friend void pair_virial_fdotr_compute<PairZeroKokkos>(PairZeroKokkos*);
};

}

#endif
#endif

