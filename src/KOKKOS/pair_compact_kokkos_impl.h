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
   Kernels and driver of PairCompactKokkos (see pair_compact_kokkos.h).
   Include only from the .cpp file of a pair style that opts in.
------------------------------------------------------------------------- */

#ifndef LMP_PAIR_COMPACT_KOKKOS_IMPL_H
#define LMP_PAIR_COMPACT_KOKKOS_IMPL_H

#include "pair_compact_kokkos.h"

#include "neigh_cluster_kokkos_impl.h"

#include "atom_kokkos.h"
#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "kokkos.h"
#include "neigh_list_kokkos.h"
#include "neighbor.h"
#include "tokenizer.h"
#include "update.h"
#include "pair_kokkos.h"
#include "utils.h"

#include <cstdlib>
#include <type_traits>

namespace LAMMPS_NS {

/* ----------------------------------------------------------------------
   per-step packed copy of (x,y,z,q) and a byte-wide type, for locals and
   ghosts, so that each j gather is one 16-byte load and one byte load
------------------------------------------------------------------------- */

template <class DeviceType> struct PairCompactPackFunctor {
  typedef DeviceType device_type;
  typedef ArrayTypes<DeviceType> AT;

  typename AT::t_kkfloat_1d_3_lr_randomread x;
  typename AT::t_kkfloat_1d_randomread q;
  typename AT::t_int_1d_randomread type;
  Kokkos::View<PairCompactXQ *, DeviceType> d_xq;
  Kokkos::View<unsigned char *, DeviceType> d_type8;

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(const int i) const
  {
    PairCompactXQ r;
    r.x = x(i, 0);
    r.y = x(i, 1);
    r.z = x(i, 2);
    r.q = q(i);
    d_xq(i) = r;
    d_type8(i) = static_cast<unsigned char>(type(i));
  }
};

/* ----------------------------------------------------------------------
   Warp-compacted force kernel, half list + newton on, CUDA only.

   One warp owns one atom i at a time and processes its neighbor row in
   two phases:
     1. test: the 32 lanes take 32 consecutive entries, gather the packed
        record and type of j and test the cutoff.  Pairs inside it are
        appended to a per-warp queue in shared memory (ballot + popc
        prefix, no atomics), together with q(j) and type(j).
     2. force: whenever the queue holds >= 32 pairs, all 32 lanes pop one
        each and evaluate the pair with the warp fully converged.  The
        remaining < 32 pairs are drained once per atom.
   With the usual skin only ~1/4 of the half-list entries are inside the
   cutoff, so without the queue the expensive pair math would run with
   most lanes idle.  All queued pairs belong to the same i, so the force
   on i stays in registers; the forces on j go to f with atomics.  Each
   warp walks ATOMS_PER_WARP consecutive entries of d_ilist.

   The kernel reads the transposed (LayoutRight) neighbor list of
   'package kokkos neigh/transpose on', so that the 32 lanes load 32
   consecutive entries of one row.  With the default LayoutLeft list they
   would read 32 different rows, and the kernel would be slower than the
   standard one.
------------------------------------------------------------------------- */

template <class DeviceType, class Physics> struct PairCompactFunctor {
  typedef DeviceType device_type;
  typedef ArrayTypes<DeviceType> AT;
  typedef Kokkos::TeamPolicy<DeviceType, Kokkos::IndexType<int>> policy_type;
  typedef typename policy_type::member_type member_type;

  static constexpr int QCAP = 64;    // max queue fill is 31 + 32 = 63
  static constexpr int ATOMS_PER_WARP = 8;
  static constexpr int WARPS_PER_TEAM = 4;

  Physics physics;
  typename AT::t_kkacc_1d_3 f;
  typename AT::t_int_1d d_ilist;
  typename AT::t_int_1d d_numneigh;
  typename AT::t_neighbors_2d_lr d_neighbors_t;
  Kokkos::View<const PairCompactXQ *, DeviceType> d_xq;
  Kokkos::View<const unsigned char *, DeviceType> d_type8;
  int inum;

  // per warp and queue slot: delx, dely, delz, q(j), jraw, type(j)
  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  static int shmem_bytes()
  {
    return WARPS_PER_TEAM * QCAP * (4 * sizeof(KK_FLOAT) + 2 * sizeof(int));
  }

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(const member_type &team) const
  {
#if defined(__CUDA_ARCH__)
    char *sh = static_cast<char *>(team.team_shmem().get_shmem(shmem_bytes()));
    const int w = team.team_rank();
    const int lane = threadIdx.x;
    KK_FLOAT *qx = reinterpret_cast<KK_FLOAT *>(sh) + w * 4 * QCAP;
    KK_FLOAT *qy = qx + QCAP;
    KK_FLOAT *qz = qy + QCAP;
    KK_FLOAT *qq = qz + QCAP;
    int *qj = reinterpret_cast<int *>(reinterpret_cast<KK_FLOAT *>(sh) + WARPS_PER_TEAM * 4 * QCAP);
    qj += w * 2 * QCAP;
    int *qt = qj + QCAP;

    const unsigned FULLMASK = 0xffffffffu;
    const unsigned lanelt = (1u << lane) - 1u;
    const int a0 = (team.league_rank() * WARPS_PER_TEAM + w) * ATOMS_PER_WARP;

    for (int a = 0; a < ATOMS_PER_WARP; a++) {
      const int ii = a0 + a;
      if (ii >= inum) break;    // warp-uniform
      const int i = d_ilist(ii);
      const PairCompactXQ i4 = d_xq(i);
      const int itype = static_cast<int>(d_type8(i));
      const int jnum = d_numneigh(i);

      KK_ACC_FLOAT fx = 0.0, fy = 0.0, fz = 0.0;
      int qn = 0;    // queue fill, warp-uniform

      // force phase for queue slot p.  A single call site serves both the
      // full pops and the tail: inlining the pair math twice costs ~15
      // registers.
      auto pair_force = [&](const int p) {
        const KK_FLOAT delx = qx[p], dely = qy[p], delz = qz[p];
        const int jraw = qj[p];
        const int j = jraw & NEIGHMASK;
        const int sb = (jraw >> SBBITS) & 3;
        const KK_FLOAT rsq = delx * delx + dely * dely + delz * delz;
        const KK_FLOAT fpair = physics.fpair(rsq, itype, qt[p], i4.q * qq[p], sb);
        fx += static_cast<KK_ACC_FLOAT>(delx * fpair);
        fy += static_cast<KK_ACC_FLOAT>(dely * fpair);
        fz += static_cast<KK_ACC_FLOAT>(delz * fpair);
        Kokkos::atomic_add(&f(j, 0), -static_cast<KK_ACC_FLOAT>(delx * fpair));
        Kokkos::atomic_add(&f(j, 1), -static_cast<KK_ACC_FLOAT>(dely * fpair));
        Kokkos::atomic_add(&f(j, 2), -static_cast<KK_ACC_FLOAT>(delz * fpair));
      };

      // after any pop qn <= 31, so on the final pass (base >= jnum) the
      // queue holds only the tail
      for (int base = 0;; base += 32) {
        const bool more = (base < jnum);    // warp-uniform
        if (more) {
          const int jj = base + lane;
          bool pass = false;
          KK_FLOAT delx = 0, dely = 0, delz = 0, qjj = 0;
          int jraw = 0, jtype = 0;
          if (jj < jnum) {
            jraw = d_neighbors_t(i, jj);
            const int j = jraw & NEIGHMASK;
            const PairCompactXQ j4 = d_xq(j);
            delx = i4.x - j4.x;
            dely = i4.y - j4.y;
            delz = i4.z - j4.z;
            qjj = j4.q;
            jtype = static_cast<int>(d_type8(j));
            const KK_FLOAT rsq = delx * delx + dely * dely + delz * delz;
            pass = (rsq < physics.cutsq(itype, jtype));
          }
          const unsigned b = __ballot_sync(FULLMASK, pass);
          if (pass) {
            const int p = qn + __popc(b & lanelt);
            qx[p] = delx;
            qy[p] = dely;
            qz[p] = delz;
            qq[p] = qjj;
            qj[p] = jraw;
            qt[p] = jtype;
          }
          qn += __popc(b);
        }
        if (qn >= 32 || (!more && qn > 0)) {
          __syncwarp();
          const int take = (qn >= 32) ? 32 : qn;
          if (lane < take) pair_force(qn - take + lane);    // pop the top `take` entries
          qn -= take;
          __syncwarp();    // pops done before the next pushes
        }
        if (!more) break;
      }

      for (int o = 16; o > 0; o >>= 1) {
        fx += __shfl_xor_sync(FULLMASK, fx, o);
        fy += __shfl_xor_sync(FULLMASK, fy, o);
        fz += __shfl_xor_sync(FULLMASK, fz, o);
      }
      if (lane == 0) {
        Kokkos::atomic_add(&f(i, 0), fx);
        Kokkos::atomic_add(&f(i, 1), fy);
        Kokkos::atomic_add(&f(i, 2), fz);
      }
    }
#else
    (void) team;
    Kokkos::abort("The compacted pair force kernel requires the KOKKOS CUDA backend");
#endif
  }
};

/* ----------------------------------------------------------------------
   Force kernel on the cluster-pair list (NeighClusterKokkos), CUDA only.

   One warp per i-cluster, lane = kj*CI + ki: each lane holds slot ki of the
   i-cluster and evaluates its pair with slot kj of the j-cluster of each
   tile.  The force on i stays in registers; the force on j is summed over
   the CI lanes that share kj and added with one atomic per j slot to the
   slot-ordered force array, which the scatter kernel adds to f.  The tile
   headers and special-code words of 32 tiles at a time are staged in
   shared memory by the 32 lanes.
------------------------------------------------------------------------- */

struct alignas(16) PairClusterHeader {
  int cj;
  unsigned int mask;
  float sx, sy, sz;
  unsigned int sc0, sc1;
  int pad;
};

// ATOM: per-atom energy/virial (compiled out otherwise, saves registers)
template <class DeviceType, class Physics, bool EV, bool UNICUT, bool ATOM>
struct PairClusterForceFunctor {
  typedef DeviceType device_type;
  typedef Kokkos::TeamPolicy<DeviceType, Kokkos::IndexType<int>> policy_type;
  typedef typename policy_type::member_type member_type;
  static constexpr int CI = NeighClusterKokkos<DeviceType>::CI;
  static constexpr int CJ = NeighClusterKokkos<DeviceType>::CJ;
  static constexpr int WARPS_PER_TEAM = 4;

  Physics physics;
  Kokkos::View<const int *, DeviceType> d_atom, d_ntile;
  Kokkos::View<const PairCompactXQ *, DeviceType> d_xq;
  Kokkos::View<const unsigned char *, DeviceType> d_type8;
  Kokkos::View<const NeighClusterTile **, Kokkos::LayoutRight, DeviceType> d_tile;
  Kokkos::View<const unsigned int *[2], Kokkos::LayoutRight, DeviceType> d_sc;
  Kokkos::View<KK_ACC_FLOAT *[3], Kokkos::LayoutRight, DeviceType> d_fcl;
  // EV: global sums (evdwl, ecoul, virial[6]) and slot-ordered per-atom arrays
  Kokkos::View<double *, DeviceType> d_ev;
  Kokkos::View<KK_ACC_FLOAT *, DeviceType> d_ecl;
  Kokkos::View<KK_ACC_FLOAT *[6], Kokkos::LayoutRight, DeviceType> d_vcl;
  int eflag_global = 0, eflag_atom = 0, vflag_global = 0, vflag_atom = 0;
  KK_FLOAT cutsq_max;    // largest cutoff squared; UNICUT: the same for all type pairs
  Kokkos::View<int *, DeviceType> d_counter;    // next i-cluster, with persist
  float prd[3];
  int nicl;
  int persist = 0;

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  static int shmem_bytes() { return WARPS_PER_TEAM * 32 * (int) sizeof(PairClusterHeader); }

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(const member_type &team) const
  {
#if defined(__CUDA_ARCH__)
    const int w = team.team_rank();
    PairClusterHeader *hdr =
        static_cast<PairClusterHeader *>(team.team_shmem().get_shmem(shmem_bytes())) + w * 32;
    const int lane = threadIdx.x;
    const unsigned FULLMASK = 0xffffffffu;
    const int ki = lane % CI, kj = lane / CI;
    // persistent mode: a grid that fits on the GPU beside other kernels,
    // and the warps fetch i-clusters from a counter
    auto next_cluster = [&]() {
      int c = 0;
      if (lane == 0) c = Kokkos::atomic_fetch_add(&d_counter(0), 1);
      return __shfl_sync(FULLMASK, c, 0);
    };
    int ci = persist ? next_cluster() : team.league_rank() * WARPS_PER_TEAM + w;
    while (ci < nicl) {    // warp-uniform
      const int islot = ci * CI + ki;
      const PairCompactXQ i4 = d_xq(islot);
      const int itype = static_cast<int>(d_type8(islot));
      const int sbshift = 2 * (lane & 15);
      const bool sbhigh = (lane >= 16);

      KK_ACC_FLOAT fix = 0, fiy = 0, fiz = 0;
      // per-lane sums over one i-cluster; summed in double across lanes below
      KK_ACC_FLOAT ev_vdwl = 0, ev_coul = 0, ev_v[6] = {0, 0, 0, 0, 0, 0};
      KK_ACC_FLOAT ei = 0, vi[6] = {0, 0, 0, 0, 0, 0};    // per-atom energy, virial of slot i
      const int n = d_ntile(ci);
      for (int t0 = 0; t0 < n; t0 += 32) {
        const int nt = (n - t0 < 32) ? (n - t0) : 32;
        __syncwarp();
        if (lane < nt) {
          const NeighClusterTile t = d_tile(ci, t0 + lane);
          PairClusterHeader h;
          h.cj = t.cj;
          h.mask = t.mask;
          neigh_cluster_shift(t.shift, prd, h.sx, h.sy, h.sz);
          h.sc0 = h.sc1 = 0u;
          if (t.sidx >= 0) {
            h.sc0 = d_sc(t.sidx, 0);
            h.sc1 = d_sc(t.sidx, 1);
          }
          h.pad = 0;
          hdr[lane] = h;
        }
        __syncwarp();
        for (int s = 0; s < nt; s++) {
          const PairClusterHeader h = hdr[s];
          const int jslot = h.cj * CJ + kj;
          const PairCompactXQ j4 = d_xq(jslot);
          const KK_FLOAT delx = i4.x - (j4.x + static_cast<KK_FLOAT>(h.sx));
          const KK_FLOAT dely = i4.y - (j4.y + static_cast<KK_FLOAT>(h.sy));
          const KK_FLOAT delz = i4.z - (j4.z + static_cast<KK_FLOAT>(h.sz));
          const KK_FLOAT rsq = delx * delx + dely * dely + delz * delz;
          // tiles without a pair inside the cutoff (about 1/3 of the inner
          // list) skip the reductions and atomics
          const bool m = ((h.mask >> lane) & 1u) && (rsq < cutsq_max);
          const unsigned bal = __ballot_sync(FULLMASK, m);
          if (!bal) continue;    // warp-uniform
          KK_ACC_FLOAT fx = 0, fy = 0, fz = 0;
          KK_ACC_FLOAT ep = 0, vp[6] = {0, 0, 0, 0, 0, 0};    // EV: half of the pair's share
          if (m) {
            const int jtype = static_cast<int>(d_type8(jslot));
            if (UNICUT || (rsq < physics.cutsq(itype, jtype))) {
              // tiles without special pairs (warp-uniform) use sb = 0, so that
              // the lanes do not read different special factors
              int sb = 0;
              if (h.sc0 | h.sc1) sb = ((sbhigh ? h.sc1 : h.sc0) >> sbshift) & 3;
              const KK_FLOAT qiqj = i4.q * j4.q;
              const KK_FLOAT fpair = physics.fpair(rsq, itype, jtype, qiqj, sb);
              fx = static_cast<KK_ACC_FLOAT>(delx * fpair);
              fy = static_cast<KK_ACC_FLOAT>(dely * fpair);
              fz = static_cast<KK_ACC_FLOAT>(delz * fpair);
              if (EV) {
                if (eflag_global || eflag_atom) {
                  KK_FLOAT evdwl = 0, ecoul = 0;
                  physics.energy(rsq, itype, jtype, qiqj, sb, evdwl, ecoul);
                  ev_vdwl += static_cast<KK_ACC_FLOAT>(evdwl);
                  ev_coul += static_cast<KK_ACC_FLOAT>(ecoul);
                  if (ATOM) ep = static_cast<KK_ACC_FLOAT>(0.5 * (evdwl + ecoul));
                }
                if (vflag_global || vflag_atom) {
                  const KK_FLOAT v[6] = {delx * delx * fpair, dely * dely * fpair,
                                         delz * delz * fpair, delx * dely * fpair,
                                         delx * delz * fpair, dely * delz * fpair};
                  for (int k = 0; k < 6; k++) {
                    ev_v[k] += static_cast<KK_ACC_FLOAT>(v[k]);
                    if (ATOM) vp[k] = static_cast<KK_ACC_FLOAT>(0.5 * v[k]);
                  }
                }
              }
            }
          }
          if (EV && ATOM && eflag_atom) {
            ei += ep;
            for (int o = 1; o < CI; o <<= 1) ep += __shfl_xor_sync(FULLMASK, ep, o);
            if ((ki == 0) && ((bal >> (kj * CI)) & 0xffu)) Kokkos::atomic_add(&d_ecl(jslot), ep);
          }
          if (EV && ATOM && vflag_atom) {
            for (int k = 0; k < 6; k++) {
              vi[k] += vp[k];
              for (int o = 1; o < CI; o <<= 1) vp[k] += __shfl_xor_sync(FULLMASK, vp[k], o);
            }
            if ((ki == 0) && ((bal >> (kj * CI)) & 0xffu))
              for (int k = 0; k < 6; k++) Kokkos::atomic_add(&d_vcl(jslot, k), vp[k]);
          }
          fix += fx;
          fiy += fy;
          fiz += fz;
          // force on j: sum over the CI = 8 lanes that share kj, transposed so
          // that lanes ki = 0, 1, 2 end with the x, y, z sums (4 shuffles
          // instead of 9, and one atomic per lane)
          static_assert(CI == 8, "the transposed reduction assumes CI = 8");
          {
            const bool b0 = (ki & 1), b1 = (ki & 2);
            KK_ACC_FLOAT v = b0 ? fy : fx;
            v += __shfl_xor_sync(FULLMASK, b0 ? fx : fy, 1);    // pairs: even x, odd y
            fz += __shfl_xor_sync(FULLMASK, fz, 1);
            const KK_ACC_FLOAT send = b1 ? v : fz;
            v = b1 ? fz : v;
            v += __shfl_xor_sync(FULLMASK, send, 2);    // ki & 3 = 0, 1, 2, 3: x, y, z, z
            v += __shfl_xor_sync(FULLMASK, v, 4);
            if ((ki < 3) && ((bal >> (kj * CI)) & 0xffu)) Kokkos::atomic_add(&d_fcl(jslot, ki), -v);
          }
        }
      }
      // force on i: sum over the CJ lanes that share ki
      for (int o = CI; o < 32; o <<= 1) {
        fix += __shfl_xor_sync(FULLMASK, fix, o);
        fiy += __shfl_xor_sync(FULLMASK, fiy, o);
        fiz += __shfl_xor_sync(FULLMASK, fiz, o);
      }
      if ((lane < CI) && (d_atom(islot) >= 0)) {
        Kokkos::atomic_add(&d_fcl(islot, 0), fix);
        Kokkos::atomic_add(&d_fcl(islot, 1), fiy);
        Kokkos::atomic_add(&d_fcl(islot, 2), fiz);
      }
      if (EV) {
        if (ATOM && eflag_atom) {
          for (int o = CI; o < 32; o <<= 1) ei += __shfl_xor_sync(FULLMASK, ei, o);
          if ((lane < CI) && (d_atom(islot) >= 0)) Kokkos::atomic_add(&d_ecl(islot), ei);
        }
        if (ATOM && vflag_atom) {
          for (int k = 0; k < 6; k++) {
            for (int o = CI; o < 32; o <<= 1) vi[k] += __shfl_xor_sync(FULLMASK, vi[k], o);
            if ((lane < CI) && (d_atom(islot) >= 0)) Kokkos::atomic_add(&d_vcl(islot, k), vi[k]);
          }
        }
        if (eflag_global || vflag_global) {
          double acc[8] = {ev_vdwl, ev_coul, ev_v[0], ev_v[1], ev_v[2], ev_v[3], ev_v[4], ev_v[5]};
          for (int k = 0; k < 8; k++) {
            for (int o = 16; o > 0; o >>= 1) acc[k] += __shfl_xor_sync(FULLMASK, acc[k], o);
            if (lane == 0) Kokkos::atomic_add(&d_ev(k), acc[k]);
          }
        }
      }
      if (!persist) break;
      ci = next_cluster();
    }
#else
    (void) team;
    Kokkos::abort("The cluster-pair force kernel requires the KOKKOS CUDA backend");
#endif
  }
};

// add the slot-ordered forces to f (each atom has one slot) and zero them
template <class DeviceType> struct PairClusterScatterFunctor {
  typedef DeviceType device_type;
  typename ArrayTypes<DeviceType>::t_kkacc_1d_3 f;
  Kokkos::View<const int *, DeviceType> d_atom;
  Kokkos::View<KK_ACC_FLOAT *[3], Kokkos::LayoutRight, DeviceType> d_fcl;

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(const int s) const
  {
    const int a = d_atom(s);
    if (a >= 0) {
      f(a, 0) += d_fcl(s, 0);
      f(a, 1) += d_fcl(s, 1);
      f(a, 2) += d_fcl(s, 2);
    }
    d_fcl(s, 0) = 0;
    d_fcl(s, 1) = 0;
    d_fcl(s, 2) = 0;
  }
};

// add the slot-ordered per-atom energies and virials and zero them
template <class DeviceType> struct PairClusterScatterEVFunctor {
  typedef DeviceType device_type;
  Kokkos::View<const int *, DeviceType> d_atom;
  Kokkos::View<KK_ACC_FLOAT *, DeviceType> d_ecl;
  Kokkos::View<KK_ACC_FLOAT *[6], Kokkos::LayoutRight, DeviceType> d_vcl;
  typename ArrayTypes<DeviceType>::t_kkacc_1d d_eatom;
  typename ArrayTypes<DeviceType>::t_kkacc_1d_6 d_vatom;
  int eflag_atom, vflag_atom;

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(const int s) const
  {
    const int a = d_atom(s);
    if (eflag_atom) {
      if (a >= 0) d_eatom(a) += d_ecl(s);
      d_ecl(s) = 0;
    }
    if (vflag_atom) {
      for (int k = 0; k < 6; k++) {
        if (a >= 0) d_vatom(a, k) += d_vcl(s, k);
        d_vcl(s, k) = 0;
      }
    }
  }
};

/* ---------------------------------------------------------------------- */

template <class DeviceType>
bool PairCompactKokkos<DeviceType>::cluster_on(LAMMPS *lmp, int neighflag,
                                               std::string *missing) const
{
  if (lmp->kokkos->pair_compact != 2) return false;
  std::string m;
  bool cuda = false;
#if defined(KOKKOS_ENABLE_CUDA)
  cuda = std::is_same_v<typename DeviceType::execution_space, Kokkos::Cuda>;
#endif
  if (!cuda) m += ", an NVIDIA GPU";
  if ((neighflag != HALF) && (neighflag != HALFTHREAD)) m += ", neigh half";
  if (!lmp->force->newton_pair) m += ", newton on";
  if (lmp->atom->ntypes > 255) m += ", at most 255 atom types";
  if (lmp->neighbor->includegroup) m += ", no neigh_modify include";
  if (lmp->neighbor->nex_type || lmp->neighbor->nex_group || lmp->neighbor->nex_mol)
    m += ", no neigh_modify exclude";
  if (lmp->domain->triclinic) m += ", an orthogonal box";
  if (lmp->atom->molecular == Atom::TEMPLATE) m += ", no atom_style template";
  if (utils::strmatch(lmp->force->pair_style, "^hybrid")) m += ", no pair_style hybrid";
  if (missing) *missing = m.empty() ? m : m.substr(2);
  return m.empty();
}

/* ---------------------------------------------------------------------- */

template <class DeviceType>
bool PairCompactKokkos<DeviceType>::supported(LAMMPS *lmp, int neighflag,
                                              std::string *missing) const
{
  if (!lmp->kokkos->pair_compact) return false;
  std::string m;
  bool cuda = false;
#if defined(KOKKOS_ENABLE_CUDA)
  cuda = std::is_same_v<typename DeviceType::execution_space, Kokkos::Cuda>;
#endif
  if (!cuda) m += ", an NVIDIA GPU";
  if ((neighflag != HALF) && (neighflag != HALFTHREAD)) m += ", neigh half";
  if (!lmp->force->newton_pair) m += ", newton on";
  if (!lmp->kokkos->neigh_transpose) m += ", neigh/transpose on";
  if (lmp->atom->ntypes > 255) m += ", at most 255 atom types";
  if (lmp->neighbor->includegroup) m += ", no neigh_modify include";
  if (missing) *missing = m.empty() ? m : m.substr(2);
  return m.empty();
}

/* ----------------------------------------------------------------------
   one warning per pair style if a pair/compact or pair/async setting
   cannot be used.  pair/compact cluster falls back to pair/compact on;
   if that is not possible either, both requirements go into one warning.
------------------------------------------------------------------------- */

template <class DeviceType>
void PairCompactKokkos<DeviceType>::init(LAMMPS *lmp, int neighflag, const char *style)
{
  if (warned || !lmp->kokkos->pair_compact) {
    if (lmp->kokkos->pair_async && !lmp->kokkos->pair_compact && !warned) {
      if (lmp->comm->me == 0)
        lmp->error->warning(FLERR,
                            "Package kokkos pair/async on has no effect without pair/compact on");
      warned = true;
    }
    return;
  }

  std::string missing;
  const bool compact_ok = supported(lmp, neighflag, &missing);
  if (lmp->kokkos->pair_compact == 2) {
    std::string cmissing;
    if (cluster_on(lmp, neighflag, &cmissing)) return;
    if (lmp->comm->me == 0) {
      if (compact_ok) {
        lmp->error->warning(FLERR,
                            "Package kokkos pair/compact cluster is not available for pair style "
                            "{}: it requires {}; using pair/compact on instead",
                            style, cmissing);
      } else {
        // list only the settings that the fallback needs in addition
        std::string extra;
        for (const auto &item : Tokenizer(missing, ",").as_vector()) {
          const auto word = utils::trim(item);
          if (cmissing.find(word) == std::string::npos) extra += ", " + word;
        }
        if (extra.empty())
          lmp->error->warning(FLERR,
                              "Package kokkos pair/compact cluster and its fallback "
                              "pair/compact on have no effect for pair style {}: they require {}",
                              style, cmissing);
        else
          lmp->error->warning(FLERR,
                              "Package kokkos pair/compact cluster has no effect for pair style "
                              "{}: it requires {}, and its fallback pair/compact on also "
                              "requires {}",
                              style, cmissing, extra.substr(2));
      }
    }
    warned = true;
    return;
  }

  if (compact_ok) return;
  if (lmp->comm->me == 0)
    lmp->error->warning(FLERR,
                        "Package kokkos pair/compact on has no effect for pair style {}: it "
                        "requires {}",
                        style, missing);
  warned = true;
}

/* ---------------------------------------------------------------------- */

template <class DeviceType>
bool PairCompactKokkos<DeviceType>::active(LAMMPS *lmp, int neighflag, int eflag, int vflag,
                                           int no_fdotr)
{
  use_cluster = cluster_on(lmp, neighflag);
  if (use_cluster) {
    if (!cluster) cluster = std::make_shared<NeighClusterKokkos<DeviceType>>();
    // also on each setup: Verlet and Min reset Neighbor::ncalls to 0 after
    // the setup build, and the setup sorts the atoms
    if (!cluster->current(lmp) || lmp->update->setupflag) {
      cluster->build(lmp, lmp->force->pair->cutforce + lmp->neighbor->skin);
    }
    return true;    // on all steps: the pair style's own list is not built
  }
  if (eflag) return false;
  if ((vflag != 0) && ((vflag != VIRIAL_FDOTR) || no_fdotr)) return false;
  return supported(lmp, neighflag);
}

/* ----------------------------------------------------------------------
   second device stream for 'package kokkos pair/async on', created on first
   use and shared by the copies of the pair style.  ev_in orders the kernel
   after the work queued on the default stream, ev_out the join after it.
------------------------------------------------------------------------- */

struct PairCompactAsyncState {
#if defined(KOKKOS_ENABLE_CUDA)
  cudaStream_t stream = nullptr;
  cudaEvent_t ev_in = nullptr, ev_out = nullptr;
  Kokkos::Cuda space;

  PairCompactAsyncState()
  {
    // non-blocking: no implicit order with synchronous copies on the legacy stream
    cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking);
    cudaEventCreateWithFlags(&ev_in, cudaEventDisableTiming);
    cudaEventCreateWithFlags(&ev_out, cudaEventDisableTiming);
    space = Kokkos::Cuda(stream);
  }
  ~PairCompactAsyncState()
  {
    space = Kokkos::Cuda();    // release the instance before its stream
    cudaStreamSynchronize(stream);
    cudaEventDestroy(ev_in);
    cudaEventDestroy(ev_out);
    cudaStreamDestroy(stream);
  }
  PairCompactAsyncState(const PairCompactAsyncState &) = delete;
  PairCompactAsyncState &operator=(const PairCompactAsyncState &) = delete;
#endif
};

/* ---------------------------------------------------------------------- */

template <class DeviceType>
template <template <class, bool> class Physics, class Fill>
void PairCompactKokkos<DeviceType>::compute(LAMMPS *lmp, NeighListKokkos<DeviceType> *list,
                                            const Fill &fill, double *virial,
                                            PairCompactEV<DeviceType> *ev)
{
  if (lmp->atom->ntypes <= MAX_TYPES_STACKPARAMS) {
    Physics<DeviceType, true> physics{};
    fill(physics);
    launch(lmp, list, physics, virial, ev);
  } else {
    Physics<DeviceType, false> physics{};
    fill(physics);
    launch(lmp, list, physics, virial, ev);
  }
}

/* ----------------------------------------------------------------------
   add the global virial from f dot r of the pair forces f, as
   pair_virial_fdotr_compute() of pair_kokkos.h
------------------------------------------------------------------------- */

template <class DeviceType>
void PairCompactKokkos<DeviceType>::virial_fdotr(
    LAMMPS *lmp, const typename ArrayTypes<DeviceType>::t_kkacc_1d_3 &f, double *virial) const
{
  const int nall = lmp->atom->nlocal + lmp->atom->nghost;
  EV_FLOAT ev;
  Kokkos::parallel_reduce(
      "PairCompactKokkos::virial", Kokkos::RangePolicy<DeviceType>(0, nall),
      PairVirialFDotRCompute<DeviceType>(lmp->atomKK->k_x.template view<DeviceType>(), f, 0), ev);
  for (int n = 0; n < 6; n++) virial[n] += static_cast<double>(ev.v[n]);
}

/* ----------------------------------------------------------------------
   complete an asynchronous step: called through KokkosLMP::pair_async_join
------------------------------------------------------------------------- */

template <class DeviceType>
void PairCompactKokkos<DeviceType>::join(LAMMPS *lmp, double *virial)
{
#if defined(KOKKOS_ENABLE_CUDA)
  if constexpr (std::is_same_v<typename DeviceType::execution_space, Kokkos::Cuda>) {
    cudaStreamWaitEvent(Kokkos::Cuda().cuda_stream(), async_state->ev_out, 0);
    if (virial) virial_fdotr(lmp, d_fasync, virial);
    auto f = lmp->atomKK->k_f.template view<DeviceType>();
    auto fa = d_fasync;
    const int nall = lmp->atom->nlocal + lmp->atom->nghost;
    Kokkos::parallel_for(
        "PairCompactKokkos::add_forces", Kokkos::RangePolicy<DeviceType>(0, nall),
        KOKKOS_LAMBDA(const int i) {
          f(i, 0) += fa(i, 0);
          f(i, 1) += fa(i, 1);
          f(i, 2) += fa(i, 2);
        });
  }
#endif
  (void) lmp;
  (void) virial;
}

/* ----------------------------------------------------------------------
   force kernel and scatter on the cluster-pair list
------------------------------------------------------------------------- */

template <class DeviceType>
template <class Physics, bool EV>
void PairCompactKokkos<DeviceType>::launch_cluster(LAMMPS *lmp, const Physics &physics,
                                                   PairCompactEV<DeviceType> *ev,
                                                   const typename DeviceType::execution_space &space,
                                                   bool async)
{
  // largest cutoff, and whether all type pairs share it
  const int ntypes = lmp->atom->ntypes;
  double **cutsq = lmp->force->pair->cutsq;
  double cmax = 0.0;
  bool unicut = true;
  for (int i = 1; i <= ntypes; i++)
    for (int j = 1; j <= ntypes; j++) {
      cmax = MAX(cmax, cutsq[i][j]);
      if (cutsq[i][j] != cutsq[1][1]) unicut = false;
    }
  // the energy/virial kernel without per-atom data runs on every step of
  // constant-pressure runs.  Launch bounds of 8 teams per SM trim it from
  // 63-64 to 60-62 registers: on in.rhodo (256K atoms, fix npt, A100)
  // 37.5 -> 38.9 ns/day.  The force-only and per-atom variants keep the
  // registers the compiler picks.
  const bool atom = EV && ev && (ev->eflag_atom || ev->vflag_atom);
  auto go = [&](auto unicut_c) {
    constexpr bool U = decltype(unicut_c)::value;
    if constexpr (!EV) {
      this->template launch_cluster_kernel<Physics, false, U, false, 0>(lmp, physics, ev, cmax,
                                                                       space, async);
    } else {
      if (atom)
        this->template launch_cluster_kernel<Physics, true, U, true, 0>(lmp, physics, ev, cmax,
                                                                       space, async);
      else
        this->template launch_cluster_kernel<Physics, true, U, false, 8>(lmp, physics, ev, cmax,
                                                                        space, async);
    }
  };
  if (unicut)
    go(std::true_type{});
  else
    go(std::false_type{});
}

template <class DeviceType>
template <class Physics, bool EV, bool UNICUT, bool ATOM, int LB>
void PairCompactKokkos<DeviceType>::launch_cluster_kernel(LAMMPS *lmp, const Physics &physics,
                                                          PairCompactEV<DeviceType> *ev,
                                                          double cutsq_max,
                                                          const typename DeviceType::execution_space &space,
                                                          bool async)
{
#if defined(KOKKOS_ENABLE_CUDA)
  if constexpr (std::is_same_v<typename DeviceType::execution_space, Kokkos::Cuda>) {
    NeighClusterKokkos<DeviceType> &cl = *cluster;
    using FunctorT = PairClusterForceFunctor<DeviceType, Physics, EV, UNICUT, ATOM>;
    using PolicyT = std::conditional_t<
        (LB > 0),
        Kokkos::TeamPolicy<DeviceType, Kokkos::IndexType<int>,
                           Kokkos::LaunchBounds<32 * FunctorT::WARPS_PER_TEAM, (LB > 0 ? LB : 1)>>,
        Kokkos::TeamPolicy<DeviceType, Kokkos::IndexType<int>>>;
    FunctorT ff;
    ff.cutsq_max = static_cast<KK_FLOAT>(cutsq_max);
    ff.physics = physics;
    ff.d_atom = cl.d_atom;
    ff.d_ntile = cl.d_nin;
    ff.d_xq = cl.d_xq;
    ff.d_type8 = cl.d_type8;
    ff.d_tile = cl.d_in;
    ff.d_sc = cl.d_sc;
    ff.d_fcl = cl.d_fcl;
    for (int d = 0; d < 3; d++) ff.prd[d] = cl.prd[d];
    ff.nicl = cl.nicl;
    if constexpr (EV) {
      const int cap = cl.d_atom.extent(0);
      if (d_ev.extent(0) == 0) d_ev = Kokkos::View<double *, DeviceType>("pair:cluster_ev", 8);
      Kokkos::deep_copy(space, d_ev, 0.0);
      if (ev->eflag_atom && ((int) d_ecl.extent(0) < cap)) {
        d_ecl = decltype(d_ecl)();
        d_ecl = decltype(d_ecl)("pair:cluster_eatom", cap);
      }
      if (ev->vflag_atom && ((int) d_vcl.extent(0) < cap)) {
        d_vcl = decltype(d_vcl)();
        d_vcl = decltype(d_vcl)("pair:cluster_vatom", cap);
      }
      ff.d_ev = d_ev;
      ff.d_ecl = d_ecl;
      ff.d_vcl = d_vcl;
      ff.eflag_global = ev->eflag_global;
      ff.eflag_atom = ev->eflag_atom;
      ff.vflag_global = ev->vflag_global;
      ff.vflag_atom = ev->vflag_atom;
    }
    int nteams = (cl.nicl + FunctorT::WARPS_PER_TEAM - 1) / FunctorT::WARPS_PER_TEAM;
    // overlapped with other kernels: a persistent grid of 7 teams per SM.
    // Registers limit the kernel to ~9 teams per SM (64K registers per SM),
    // and with all teams queued the kernels of the default stream would run
    // only in its tail.  On in.melt2 (A100): 7 teams 50.3 ns/day, 8: 46.6,
    // 6: 47.9, all teams: 43.2, synchronous: 41.4.
    if (async && (nsm == 0)) {
      int dev = 0;
      cudaGetDevice(&dev);
      cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, dev);
      persist_per_sm = 7;
    }
    int per_sm = persist_per_sm;
    if constexpr (EV) {
      // energy/virial variants: set up once per kernel.  Never more teams per
      // SM than fit at once (a queued tail delays the kernels of the other
      // streams), and at most 6, which leaves room for the PPPM and bonded
      // kernels.  On A100 a preferred shared memory carveout of 52% for the
      // kernel without per-atom data lets them overlap better.  in.rhodo
      // (256K atoms, fix npt): 7 teams 38.7 ns/day, 6: 38.8, 6 with the
      // carveout 42.1 (PPPM 25.4 -> 15.9 s), 5 with the carveout 39.1.
      static int per_sm_ev = -1;
      if (async && (per_sm_ev < 0)) {
        using DriverT = Kokkos::Impl::ParallelFor<FunctorT, PolicyT>;
        using LBT = typename PolicyT::launch_bounds;
        const auto func = Kokkos::Impl::CudaParallelLaunchKernelFunc<
            DriverT, LBT, Kokkos::Impl::CudaLaunchMechanism::LocalMemory>::get_kernel_func();
        int dev = 0, major = 0, minor = 0;
        cudaGetDevice(&dev);
        cudaDeviceGetAttribute(&major, cudaDevAttrComputeCapabilityMajor, dev);
        cudaDeviceGetAttribute(&minor, cudaDevAttrComputeCapabilityMinor, dev);
        int carveout = -1;
        if (!ATOM && (major == 8) && (minor == 0)) {
          carveout = 52;
          if (cudaFuncSetAttribute(func, cudaFuncAttributePreferredSharedMemoryCarveout,
                                   carveout) != cudaSuccess)
            carveout = -1;
        }
        // Kokkos adds (team size + 2) doubles of shared memory to the team scratch
        const size_t shmem =
            FunctorT::shmem_bytes() + sizeof(double) * (FunctorT::WARPS_PER_TEAM + 2);
        int fit = 0;
        if (cudaOccupancyMaxActiveBlocksPerMultiprocessor(&fit, func, 32 * FunctorT::WARPS_PER_TEAM,
                                                          shmem) != cudaSuccess)
          fit = 0;
        per_sm_ev = (fit > 0) ? MIN(fit, 6) : 6;
        cudaGetLastError();    // clear a failed query or attribute call
        if (lmp->comm->me == 0)
          utils::logmesg(lmp, "Cluster pair kernel with {}energy/virial: {} teams per SM "
                         "({} fit), shared memory carveout {}\n", ATOM ? "per-atom " : "",
                         per_sm_ev, fit, carveout < 0 ? std::string("default")
                                                       : std::to_string(carveout) + "%");
      }
      if (per_sm_ev > 0) per_sm = per_sm_ev;
    }
    if (async && (per_sm > 0) && (per_sm * nsm < nteams)) {
      if (d_counter.extent(0) == 0)
        d_counter = Kokkos::View<int *, DeviceType>("pair:cluster_counter", 1);
      Kokkos::deep_copy(space, d_counter, 0);
      ff.d_counter = d_counter;
      ff.persist = 1;
      nteams = per_sm * nsm;
    }
    if (nteams > 0) {
      PolicyT policy(space, nteams, FunctorT::WARPS_PER_TEAM, 32);
      policy.set_scratch_size(0, Kokkos::PerTeam(FunctorT::shmem_bytes()));
      Kokkos::parallel_for(EV ? "PairCompactKokkos::cluster_force_ev"
                              : "PairCompactKokkos::cluster_force",
                           policy, ff);
    }
    if (async) return;    // join_cluster() scatters the forces
    PairClusterScatterFunctor<DeviceType> fs;
    fs.f = lmp->atomKK->k_f.template view<DeviceType>();
    fs.d_atom = cl.d_atom;
    fs.d_fcl = cl.d_fcl;
    Kokkos::parallel_for("PairCompactKokkos::cluster_scatter",
                         Kokkos::RangePolicy<DeviceType>(0, cl.nslot), fs);
    if constexpr (EV) {
      if (ev->eflag_atom || ev->vflag_atom) {
        PairClusterScatterEVFunctor<DeviceType> fe;
        fe.d_atom = cl.d_atom;
        fe.d_ecl = d_ecl;
        fe.d_vcl = d_vcl;
        fe.d_eatom = ev->d_eatom;
        fe.d_vatom = ev->d_vatom;
        fe.eflag_atom = ev->eflag_atom;
        fe.vflag_atom = ev->vflag_atom;
        Kokkos::parallel_for("PairCompactKokkos::cluster_scatter_ev",
                             Kokkos::RangePolicy<DeviceType>(0, cl.nslot), fe);
      }
      if (ev->eflag_global || ev->vflag_global) {
        // copy on the stream of the kernel and wait for that stream only:
        // a copy without an execution space fences the whole device
        if (h_ev.extent(0) == 0)
          h_ev = Kokkos::View<double *, LMPPinnedHostType>("pair:cluster_ev_host", 8);
        Kokkos::deep_copy(space, h_ev, d_ev);
        space.fence("PairCompactKokkos::cluster_ev");
        if (ev->eflag_global) {
          ev->eng_vdwl += h_ev(0);
          ev->eng_coul += h_ev(1);
        }
        if (ev->vflag_global)
          for (int k = 0; k < 6; k++) ev->virial[k] += h_ev(2 + k);
      }
    }
  }
#endif
  (void) lmp;
  (void) physics;
  (void) ev;
  (void) cutsq_max;
  (void) space;
  (void) async;
}

/* ----------------------------------------------------------------------
   complete an asynchronous step on the cluster-pair list: called through
   KokkosLMP::pair_async_join
------------------------------------------------------------------------- */

template <class DeviceType> void PairCompactKokkos<DeviceType>::join_cluster(LAMMPS *lmp)
{
#if defined(KOKKOS_ENABLE_CUDA)
  if constexpr (std::is_same_v<typename DeviceType::execution_space, Kokkos::Cuda>) {
    cudaStreamWaitEvent(Kokkos::Cuda().cuda_stream(), async_state->ev_out, 0);
    PairClusterScatterFunctor<DeviceType> fs;
    fs.f = lmp->atomKK->k_f.template view<DeviceType>();
    fs.d_atom = cluster->d_atom;
    fs.d_fcl = cluster->d_fcl;
    Kokkos::parallel_for("PairCompactKokkos::cluster_scatter",
                         Kokkos::RangePolicy<DeviceType>(0, cluster->nslot), fs);
    // global energies and virial of the step, ordered after the kernel by
    // the event wait above
    if (join_eflag || join_vflag) {
      Kokkos::Cuda space;    // default instance
      if (h_ev.extent(0) == 0)
        h_ev = Kokkos::View<double *, LMPPinnedHostType>("pair:cluster_ev_host", 8);
      Kokkos::deep_copy(space, h_ev, d_ev);
      space.fence("PairCompactKokkos::join_cluster");
      if (join_eflag) {
        *join_eng_vdwl += h_ev(0);
        *join_eng_coul += h_ev(1);
      }
      if (join_vflag)
        for (int k = 0; k < 6; k++) join_virial[k] += h_ev(2 + k);
      join_eflag = join_vflag = 0;
    }
  }
#endif
  (void) lmp;
}

/* ---------------------------------------------------------------------- */

template <class DeviceType>
template <class Physics>
void PairCompactKokkos<DeviceType>::launch(LAMMPS *lmp, NeighListKokkos<DeviceType> *list,
                                           const Physics &physics, double *virial,
                                           PairCompactEV<DeviceType> *ev)
{
#if defined(KOKKOS_ENABLE_CUDA)
  if constexpr (std::is_same_v<typename DeviceType::execution_space, Kokkos::Cuda>) {
    AtomKokkos *atomKK = lmp->atomKK;
    const int nall = atomKK->nlocal + atomKK->nghost;

    // cluster-pair list
    if (use_cluster) {
      const bool evflag =
          ev && (ev->eflag_global || ev->eflag_atom || ev->vflag_global || ev->vflag_atom);
      // with pair/async, steps of a verlet/kk run go to the second stream:
      // force-only steps, and steps with global energies or virial if the
      // style says where the join adds them (not with per-atom ones)
      const bool ev_join = evflag && !ev->eflag_atom && !ev->vflag_atom && ev->eng_vdwl_join &&
          ev->eng_coul_join && ev->virial_join;
      const bool async = (!evflag || ev_join) && lmp->kokkos->pair_async &&
          lmp->kokkos->pair_async_allowed;
      Kokkos::Cuda space;    // default instance
      if (async) {
        if (!async_state) async_state = std::make_shared<PairCompactAsyncState>();
        cudaEventRecord(async_state->ev_in, Kokkos::Cuda().cuda_stream());
        cudaStreamWaitEvent(async_state->stream, async_state->ev_in, 0);
        space = async_state->space;
      }
      cluster->gather(lmp, space);
      // cluster/delta, by default one third of the neighbor skin
      const double delta = (lmp->kokkos->cluster_delta > 0.0) ? lmp->kokkos->cluster_delta
                                                              : lmp->neighbor->skin / 3.0;
      cluster->prune(space, lmp->force->pair->cutforce + delta, delta);
      if (evflag)
        launch_cluster<Physics, true>(lmp, physics, ev, space, async);
      else
        launch_cluster<Physics, false>(lmp, physics, nullptr, space, async);
      if (async) {
        join_eflag = evflag ? ev->eflag_global : 0;
        join_vflag = evflag ? ev->vflag_global : 0;
        if (evflag) {
          join_eng_vdwl = ev->eng_vdwl_join;
          join_eng_coul = ev->eng_coul_join;
          join_virial = ev->virial_join;
        }
        cudaEventRecord(async_state->ev_out, async_state->stream);
        lmp->kokkos->pair_async_join = [this, lmp]() { join_cluster(lmp); };
      }
      return;
    }

    // not as a sub-style of pair hybrid, which uses the forces right away
    const bool async = lmp->kokkos->pair_async && lmp->kokkos->pair_async_allowed &&
        !utils::strmatch(lmp->force->pair_style, "^hybrid");

    (void) ev;
    if ((int) d_xq.extent(0) < nall) {
      const int cap = nall + nall / 10 + 8;
      d_xq = Kokkos::View<PairCompactXQ *, DeviceType>();    // free before reallocating
      d_type8 = Kokkos::View<unsigned char *, DeviceType>();
      d_xq = Kokkos::View<PairCompactXQ *, DeviceType>(
          Kokkos::view_alloc("pair:compact_xq", Kokkos::WithoutInitializing), cap);
      d_type8 = Kokkos::View<unsigned char *, DeviceType>(
          Kokkos::view_alloc("pair:compact_type8", Kokkos::WithoutInitializing), cap);
    }

    Kokkos::Cuda space;    // default instance
    if (async) {
      if (!async_state) async_state = std::make_shared<PairCompactAsyncState>();
      if ((int) d_fasync.extent(0) < nall) {
        d_fasync = typename ArrayTypes<DeviceType>::t_kkacc_1d_3();
        d_fasync = typename ArrayTypes<DeviceType>::t_kkacc_1d_3(
            Kokkos::view_alloc("pair:compact_fasync", Kokkos::WithoutInitializing),
            d_xq.extent(0));
      }
      // the kernel reads data written by the work queued so far on the default stream
      cudaEventRecord(async_state->ev_in, Kokkos::Cuda().cuda_stream());
      cudaStreamWaitEvent(async_state->stream, async_state->ev_in, 0);
      space = async_state->space;
      Kokkos::deep_copy(space, d_fasync, 0);
    }

    PairCompactPackFunctor<DeviceType> fp;
    fp.x = atomKK->k_x.template view<DeviceType>();
    fp.q = atomKK->k_q.template view<DeviceType>();
    fp.type = atomKK->k_type.template view<DeviceType>();
    fp.d_xq = d_xq;
    fp.d_type8 = d_type8;
    Kokkos::parallel_for("PairCompactKokkos::pack", Kokkos::RangePolicy<DeviceType>(space, 0, nall),
                         fp);

    using FunctorT = PairCompactFunctor<DeviceType, Physics>;
    FunctorT ff;
    ff.physics = physics;
    ff.f = async ? d_fasync : atomKK->k_f.template view<DeviceType>();
    ff.d_ilist = list->d_ilist;
    ff.d_numneigh = list->d_numneigh;
    ff.d_neighbors_t = list->d_neighbors_transpose;
    ff.d_xq = d_xq;
    ff.d_type8 = d_type8;
    ff.inum = list->inum;

    constexpr int atoms_per_team = FunctorT::WARPS_PER_TEAM * FunctorT::ATOMS_PER_WARP;
    const int nteams = (list->inum + atoms_per_team - 1) / atoms_per_team;
    Kokkos::TeamPolicy<DeviceType, Kokkos::IndexType<int>> policy(
        space, nteams > 0 ? nteams : 1, FunctorT::WARPS_PER_TEAM, 32);
    policy.set_scratch_size(0, Kokkos::PerTeam(FunctorT::shmem_bytes()));
    Kokkos::parallel_for("PairCompactKokkos::force", policy, ff);

    if (async) {
      cudaEventRecord(async_state->ev_out, async_state->stream);
      lmp->kokkos->pair_async_join = [this, lmp, virial]() { join(lmp, virial); };
    } else if (virial) {
      virial_fdotr(lmp, atomKK->k_f.template view<DeviceType>(), virial);
    }
    return;
  }
#endif
  (void) lmp;
  (void) list;
  (void) physics;
  (void) virial;
}

}    // namespace LAMMPS_NS

#endif
