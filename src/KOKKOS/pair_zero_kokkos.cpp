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

#include "pair_zero_kokkos.h"

#include "atom_kokkos.h"
#include "atom_masks.h"
#include "kokkos.h"
#include "neigh_request.h"
#include "neighbor.h"

using namespace LAMMPS_NS;

/* ----------------------------------------------------------------------
   pair style zero computes nothing, so the KOKKOS version only has to
   request a KOKKOS neighbor list and keep the data on the device:
   with the plain pair style a KOKKOS run copies the per-atom data to
   the host and back for it in every step
------------------------------------------------------------------------- */

template<class DeviceType>
PairZeroKokkos<DeviceType>::PairZeroKokkos(LAMMPS *lmp) : PairZero(lmp), neighflag(0)
{
  respa_enable = 0;

  kokkosable = 1;
  atomKK = (AtomKokkos *) atom;
  execution_space = ExecutionSpaceFromDevice<DeviceType>::space;

  // x and f are read only for the virial from f dot r, as in PairZero

  datamask_read = X_MASK | F_MASK;
  datamask_modify = EMPTY_MASK;
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairZeroKokkos<DeviceType>::compute(int eflag, int vflag)
{
  // energy and virial stay zero; the per-atom arrays, if requested, are
  // allocated and cleared on the host by ev_init(), which is all they need

  if (neighflag == FULL) no_virial_fdotr_compute = 1;

  ev_init(eflag,vflag);

  if (vflag_fdotr) {
    atomKK->sync(execution_space,datamask_read);
    x = atomKK->k_x.template view<DeviceType>();
    f = atomKK->k_f.template view<DeviceType>();
    pair_virial_fdotr_compute(this);
  }
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairZeroKokkos<DeviceType>::init_style()
{
  PairZero::init_style();

  // adjust neighbor list request for KOKKOS

  neighflag = lmp->kokkos->neighflag;
  auto request = neighbor->find_request(this);
  request->set_kokkos_host(std::is_same_v<DeviceType,LMPHostType> &&
                           !std::is_same_v<DeviceType,LMPDeviceType>);
  request->set_kokkos_device(std::is_same_v<DeviceType,LMPDeviceType>);
  if (neighflag == FULL) request->enable_full();
}

namespace LAMMPS_NS {
template class PairZeroKokkos<LMPDeviceType>;
#ifdef LMP_KOKKOS_GPU
template class PairZeroKokkos<LMPHostType>;
#endif
}

