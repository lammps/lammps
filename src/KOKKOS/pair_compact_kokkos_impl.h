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

#include "atom_kokkos.h"
#include "comm.h"
#include "error.h"
#include "force.h"
#include "kokkos.h"
#include "neigh_list_kokkos.h"
#include "neighbor.h"
#include "pair_kokkos.h"
#include "utils.h"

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

/* ---------------------------------------------------------------------- */

template <class DeviceType>
void PairCompactKokkos<DeviceType>::init(LAMMPS *lmp, int neighflag, const char *style)
{
  if (lmp->kokkos->pair_async && !lmp->kokkos->pair_compact && !warned) {
    if (lmp->comm->me == 0)
      lmp->error->warning(FLERR,
                          "Package kokkos pair/async on has no effect without pair/compact on");
    warned = true;
  }
  std::string missing;
  if (!lmp->kokkos->pair_compact || warned || supported(lmp, neighflag, &missing)) return;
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
                                           int no_fdotr) const
{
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
                                            const Fill &fill, double *virial)
{
  if (lmp->atom->ntypes <= MAX_TYPES_STACKPARAMS) {
    Physics<DeviceType, true> physics{};
    fill(physics);
    launch(lmp, list, physics, virial);
  } else {
    Physics<DeviceType, false> physics{};
    fill(physics);
    launch(lmp, list, physics, virial);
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

/* ---------------------------------------------------------------------- */

template <class DeviceType>
template <class Physics>
void PairCompactKokkos<DeviceType>::launch(LAMMPS *lmp, NeighListKokkos<DeviceType> *list,
                                           const Physics &physics, double *virial)
{
#if defined(KOKKOS_ENABLE_CUDA)
  if constexpr (std::is_same_v<typename DeviceType::execution_space, Kokkos::Cuda>) {
    AtomKokkos *atomKK = lmp->atomKK;
    const int nall = atomKK->nlocal + atomKK->nghost;
    // not as a sub-style of pair hybrid, which uses the forces right away
    const bool async = lmp->kokkos->pair_async && lmp->kokkos->pair_async_allowed &&
        !utils::strmatch(lmp->force->pair_style, "^hybrid");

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
