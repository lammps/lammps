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

#include "fix_respa_kokkos.h"

#include "atom_kokkos.h"
#include "atom_masks.h"
#include "memory_kokkos.h"

using namespace LAMMPS_NS;

/* ---------------------------------------------------------------------- */

FixRespaKokkos::FixRespaKokkos(LAMMPS *lmp, int narg, char **arg) :
  FixRespa(lmp, narg, arg)
{
  kokkosable = 1;
  exchange_comm_device = sort_device = 1;
  atomKK = (AtomKokkos *) atom;
  execution_space = Device;
  datamask_read = EMPTY_MASK;
  datamask_modify = EMPTY_MASK;

  // replace the plain array of the base class by one that aliases the host
  // side of the dual view

  memory->destroy(f_level);
  f_level = nullptr;
  grow_arrays(atom->nmax);
}

/* ---------------------------------------------------------------------- */

FixRespaKokkos::~FixRespaKokkos()
{
  if (copymode) return;

  memoryKK->destroy_kokkos(k_f_level, f_level);
  f_level = nullptr;
}

/* ----------------------------------------------------------------------
   allocate local atom-based arrays
------------------------------------------------------------------------- */

void FixRespaKokkos::grow_arrays(int nmax)
{
  // DualView::resize() resizes the device view and marks it modified, so
  // grow on the device and then refresh the host view f_level aliases

  k_f_level.sync_device();
  k_f_level.modify_device();
  memoryKK->grow_kokkos(k_f_level, f_level, nmax, nlevels, 3, "respa:f_level");
  k_f_level.sync_host();
}

/* ----------------------------------------------------------------------
   copy values within local atom-based arrays
------------------------------------------------------------------------- */

void FixRespaKokkos::copy_arrays(int i, int j, int delflag)
{
  k_f_level.sync_host();
  FixRespa::copy_arrays(i, j, delflag);
  k_f_level.modify_host();
}

/* ----------------------------------------------------------------------
   pack values in local atom-based arrays for exchange with another proc
------------------------------------------------------------------------- */

int FixRespaKokkos::pack_exchange(int i, double *buf)
{
  // the base class only reads f_level, so no modify_host() here

  k_f_level.sync_host();
  return FixRespa::pack_exchange(i, buf);
}

/* ----------------------------------------------------------------------
   unpack values in local atom-based arrays from exchange with another proc
------------------------------------------------------------------------- */

int FixRespaKokkos::unpack_exchange(int nlocal, double *buf)
{
  k_f_level.sync_host();
  int m = FixRespa::unpack_exchange(nlocal, buf);
  k_f_level.modify_host();
  return m;
}

/* ----------------------------------------------------------------------
   pack the forces of each level of the atoms in the send list and refill
   the slots they leave from the copy list, as AtomVecKokkos does for x

   the first nsend entries of the buffer hold where the values of each
   atom start, the values follow
------------------------------------------------------------------------- */

int FixRespaKokkos::pack_exchange_kokkos(
  const int &nsend, DAT::tdual_double_2d_lr &k_buf,
  DAT::tdual_int_1d k_sendlist, DAT::tdual_int_1d k_copylist,
  ExecutionSpace space)
{
  k_buf.sync_device();
  k_sendlist.sync_device();
  k_copylist.sync_device();
  k_f_level.sync_device();

  auto d_buf = DAT::t_double_1d_um(k_buf.view_device().data(),
                                   k_buf.extent(0)*k_buf.extent(1));
  auto d_sendlist = k_sendlist.view_device();
  auto d_copylist = k_copylist.view_device();
  auto d_f_level = k_f_level.view_device();
  const int nlevel = nlevels;
  const int n = nsend;

  // the scan runs once to accumulate the offsets and once more with final
  // set to pack.  The buffer and the vacated slot are only written in the
  // final pass, since the first pass would otherwise overwrite the values
  // of atom i with those of atom j before they are packed

  int count = 0;
  Kokkos::parallel_scan(Kokkos::RangePolicy<LMPDeviceType>(0, n),
    LAMMPS_LAMBDA(const int &mysend, int &offset, const bool &final) {
      if (final) {
        const int i = d_sendlist(mysend);
        int m = n + offset;
        d_buf[mysend] = m;
        for (int k = 0; k < nlevel; k++)
          for (int d = 0; d < 3; d++)
            d_buf[m++] = d_f_level(i,k,d);
        const int j = d_copylist(mysend);
        if (j > -1)
          for (int k = 0; k < nlevel; k++)
            for (int d = 0; d < 3; d++)
              d_f_level(i,k,d) = d_f_level(j,k,d);
      }
      offset += 3*nlevel;
    }, count);

  k_buf.modify_device();
  if (space == Host) k_buf.sync_host();
  k_f_level.modify_device();

  return n + count;
}

/* ----------------------------------------------------------------------
   unpack the forces of each level of the atoms received in an exchange
------------------------------------------------------------------------- */

void FixRespaKokkos::unpack_exchange_kokkos(
  DAT::tdual_double_2d_lr &k_buf, DAT::tdual_int_1d &k_indices, int nrecv,
  int nrecv1, int nextrarecv1, ExecutionSpace /*space*/)
{
  k_buf.sync_device();
  k_indices.sync_device();
  k_f_level.sync_device();

  auto d_buf = DAT::t_double_1d_um(k_buf.view_device().data(),
                                   k_buf.extent(0)*k_buf.extent(1));
  auto d_indices = k_indices.view_device();
  auto d_f_level = k_f_level.view_device();
  const int nlevel = nlevels;

  Kokkos::parallel_for(Kokkos::RangePolicy<LMPDeviceType>(0, nrecv),
    LAMMPS_LAMBDA(const int &i) {
      const int index = d_indices(i);
      if (index > -1) {
        int m = d_buf[i];
        if (i >= nrecv1) m = nextrarecv1 + d_buf[nextrarecv1 + i - nrecv1];
        for (int k = 0; k < nlevel; k++)
          for (int d = 0; d < 3; d++)
            d_f_level(index,k,d) = d_buf[m++];
      }
    });

  k_f_level.modify_device();
}

/* ----------------------------------------------------------------------
   permute the forces of each level with the atoms, always on the device
------------------------------------------------------------------------- */

void FixRespaKokkos::sort_kokkos(Kokkos::BinSort<KeyViewType, BinOp> &Sorter)
{
  k_f_level.sync_device();
  Sorter.sort(LMPDeviceType(), k_f_level.view_device());
  k_f_level.modify_device();
}

/* ---------------------------------------------------------------------- */

void FixRespaKokkos::sync_host_for_sort()
{
  k_f_level.sync_host();
}

/* ---------------------------------------------------------------------- */

void FixRespaKokkos::modified_host_for_sort()
{
  k_f_level.modify_host();
}
