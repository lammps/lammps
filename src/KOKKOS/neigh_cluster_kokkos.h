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

/* ----------------------------------------------------------------------
   Cluster-pair neighbor list for 'package kokkos pair/compact cluster'.

   Atoms are binned into columns along z on a 2d grid in x and y, sorted
   by z within each column, and grouped into i-clusters of CI = 8 slots and
   j-clusters of CJ = 4 slots.  The slots of local atoms come first, each
   column padded to a multiple of CI, then the slots of ghost atoms, each
   column padded to a multiple of CJ.  i-clusters hold only local atoms.
   For each i-cluster the list stores tiles: a j-cluster, a periodic shift,
   and a 32-bit mask of its CI x CJ slot pairs within rc + skin.  Each pair
   is stored once, as in a half list with newton on:
     - local-local: by cluster and slot order
     - local-ghost: by the coordinates, as in the npair half/bin/newton
       styles, so that exactly one of two MPI ranks stores the pair
   With one MPI rank and a fully periodic orthogonal box, ghost atoms are
   not used: the list stores periodic images as shifts of local j-clusters
   (shift mode), which avoids the ghost slots.

   Tiles with special pairs carry 2-bit special codes per slot pair in a
   side array.  The list is built on the device, with one host readback
   to check its capacities.  It currently requires CUDA.

   Declared here, defined in neigh_cluster_kokkos_impl.h, which
   pair_compact_kokkos_impl.h includes.
------------------------------------------------------------------------- */

#ifndef LMP_NEIGH_CLUSTER_KOKKOS_H
#define LMP_NEIGH_CLUSTER_KOKKOS_H

#include "kokkos_type.h"
#include "pair_compact_kokkos.h"

namespace LAMMPS_NS {

class LAMMPS;
template <class DeviceType> class NeighListKokkos;

// one tile: j-cluster, slot-pair mask (bit kj*CI + ki), index into the
// special-code array (-1 = none), periodic shift (0..26, 13 = none)
struct alignas(16) NeighClusterTile {
  int cj;
  unsigned int mask;
  int sidx;
  int shift;
};

struct NeighClusterBox {
  float lo[3], hi[3];
};

template <class DeviceType> class NeighClusterKokkos {
 public:
  static constexpr int CI = 8;
  static constexpr int CJ = 4;
  static constexpr int ZERO_SHIFT = 13;

  // build the list for the current atoms at the list cutoff rlist.
  // Call after each reneighboring, before x of the ghost atoms changes.
  void build(LAMMPS *lmp, double rlist);

  // true if the list was built for the current neighbor list build
  bool current(LAMMPS *lmp) const;

  // copy x, q and type of the current step into the slots (build() does
  // this on the steps it runs)
  void gather(LAMMPS *lmp, const typename DeviceType::execution_space &space);

  // after gather(): if an atom moved more than delta/2 since the last
  // prune (or the list was rebuilt), copy the slot pairs within rin of the
  // outer list into the inner list.  The test runs on the device, without
  // host synchronization.
  void prune(const typename DeviceType::execution_space &space, double rin, double delta);

  // TEMPORARY development check: compare the pairs within sqrt(cutsq) of
  // the cluster list and of the half list, per local atom
  void check(LAMMPS *lmp, NeighListKokkos<DeviceType> *list, double cutsq);

  // slot data
  bool shift_mode = false;
  int nslot = 0;          // all slots, local and ghost
  int nslot_local = 0;    // slots of local atoms, a multiple of CI
  int nicl = 0;           // i-clusters = nslot_local / CI
  float prd[3] = {0.0f, 0.0f, 0.0f};    // current box lengths, for the shifts (shift mode)
  Kokkos::View<int *, DeviceType> d_atom;    // atom index of each slot, -1 = padding
  Kokkos::View<PairCompactXQ *, DeviceType> d_xq;
  Kokkos::View<unsigned char *, DeviceType> d_type8;
  // forces in slot order, added to f and zeroed again by the scatter kernel
  Kokkos::View<KK_ACC_FLOAT *[3], Kokkos::LayoutRight, DeviceType> d_fcl;

  // list data
  int maxout = 0, maxsc = 0;
  Kokkos::View<int *, DeviceType> d_nout;    // tiles per i-cluster
  Kokkos::View<NeighClusterTile **, Kokkos::LayoutRight, DeviceType> d_out;
  Kokkos::View<unsigned int *[2], Kokkos::LayoutRight, DeviceType> d_sc;
  Kokkos::View<int *, DeviceType> d_nin;    // inner list: tiles per i-cluster
  Kokkos::View<NeighClusterTile **, Kokkos::LayoutRight, DeviceType> d_in;

 private:
  bigint built_ncalls = -1;

  // grid of columns
  int ncx = 0, ncy = 0, ncol = 0;
  double glo[3] = {0.0, 0.0, 0.0}, gext[3] = {0.0, 0.0, 0.0}, colw[2] = {0.0, 0.0};

  Kokkos::View<uint64_t *, DeviceType> d_key;
  Kokkos::View<int *, DeviceType> d_perm;
  Kokkos::View<int *, DeviceType> d_cntl, d_cntg;     // local and ghost atoms per column
  Kokkos::View<int *, DeviceType> d_first;            // first sorted entry of each column
  Kokkos::View<int *, DeviceType> d_slotl, d_slotg;   // first local and ghost slot per column
  Kokkos::View<int *, DeviceType> d_icol;             // column of each i-cluster
  Kokkos::View<NeighClusterBox *, DeviceType> d_jbb;  // bounding box of each j-cluster
  Kokkos::View<int *, DeviceType> d_ctl;              // capacity flags, prune flag (4)
  Kokkos::View<float *[4], Kokkos::LayoutRight, DeviceType> d_xp;    // x at the last prune
};

}    // namespace LAMMPS_NS

#endif
