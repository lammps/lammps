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
   Compacted force kernel for pairwise styles, selected with
   'package kokkos pair/compact on'.

   On steps without energies, with a half neighbor list and newton on, a pair
   style can hand its per-pair physics to PairCompactKokkos instead of
   running the generic pair_compute() kernel of pair_kokkos.h.  The kernel
   (see pair_compact_kokkos_impl.h) runs one warp per atom i and keeps the
   pair math on fully occupied warps.  It currently requires CUDA.

   A style opts in by
     - holding a PairCompactKokkos<DeviceType> member,
     - defining a "physics" class template Physics<DeviceType, STACKPARAMS>
       (device-copyable) with the members
         KK_FLOAT cutsq(int itype, int jtype) const;
           largest cutoff squared of the type pair
         KK_FLOAT fpair(KK_FLOAT rsq, int itype, int jtype,
                        KK_FLOAT qiqj, int sb) const;
           force divided by r of one pair with rsq < cutsq(itype,jtype),
           qiqj = q(i)*q(j), sb = special-bond index 0..3
         void energy(KK_FLOAT rsq, int itype, int jtype, KK_FLOAT qiqj,
                     int sb, KK_FLOAT &evdwl, KK_FLOAT &ecoul) const;
           van der Waals and Coulomb energy of the same pair (used with
           pair/compact cluster, which also runs on steps with energies)
       where PairCompactTable below holds the per-type-pair coefficients
       and CoulLongRealKokkos supplies the real-space Ewald term,
     - calling active() at the start of compute() and, if it returns
       true, compute<Physics>() of this class with a function that fills
       the physics struct.
------------------------------------------------------------------------- */

#ifndef LMP_PAIR_COMPACT_KOKKOS_H
#define LMP_PAIR_COMPACT_KOKKOS_H

#include "kokkos_type.h"

#include "ewald_const.h"

#include <memory>
#include <string>

namespace LAMMPS_NS {

class LAMMPS;
template <class DeviceType> class NeighListKokkos;

/* ----------------------------------------------------------------------
   Rational-polynomial fit of the real-space Ewald force, single precision.
   The coefficients are those of pmecorrF() in the nbnxm kernels of
   GROMACS (https://www.gromacs.org, LGPL 2.1 or later).  With
   z2 = (g_ewald r)^2:

     F/r = qqrd2e qi qj [ 1/r^3 + g_ewald^3 P(z2) ]
     P(z2) = -( erf(z)/z^3 - 2 exp(-z2)/(sqrt(pi) z^2) ) ~ N(z2)/D(z2)

   a 6th/4th-order rational fit, without exp() or erfc().  Max force error
   in fp32 per unit qi qj over r in [1,12] at g_ewald = 0.1678: 2.5e-7, vs
   5.4e-7 for the Abramowitz-Stegun form of the standard kernel.
------------------------------------------------------------------------- */

// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
float coul_long_pmecorrF(const float z2)
{
  const float z4 = z2 * z2;
  float d0 = 0.0011193462567257629232f * z4 + 0.11583842382862377919f;
  const float d1 = 0.014866955030185295499f * z4 + 0.50736591960530292870f;
  d0 = d0 * z4 + 1.0f;
  d0 = d1 * z2 + d0;
  float n0 = -1.7357322914161492954e-8f * z4 - 0.000053401640219807709149f;
  float n1 = 1.4703624142580877519e-6f * z4 + 0.0010054721316683106153f;
  n0 = n0 * z4 - 0.019278317264888380590f;
  n1 = n1 * z4 + 0.069670166153766424023f;
  n0 = n0 * z4 - 0.75225204789749321333f;
  n0 = n1 * z2 + n0;
#if defined(__CUDA_ARCH__)
  return __fdividef(n0, d0);    // d0 >= 1 and modest: 2 ulp, no slow path
#else
  return n0 / d0;
#endif
}

/* ----------------------------------------------------------------------
   real-space Ewald force divided by r for one pair, without tables.
   qiqj includes any per-type-pair scale factor, factor_coul is the
   special-bond factor.  Single precision uses the fit above, double
   precision the Abramowitz-Stegun erfc() of the standard kernel.
------------------------------------------------------------------------- */

struct CoulLongRealKokkos {
  KK_FLOAT g_ewald, qqrd2e;

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT fpair(const KK_FLOAT rsq, const KK_FLOAT rinv, const KK_FLOAT r2inv,
                 const KK_FLOAT qiqj, const KK_FLOAT factor_coul) const
  {
    if constexpr (sizeof(KK_FLOAT) == sizeof(float)) {
      // the special-bond correction -(1-factor_coul) qq/r^3 folds into the 1/r^3 term
      const KK_FLOAT g2 = g_ewald * g_ewald;
      const KK_FLOAT pc = static_cast<KK_FLOAT>(coul_long_pmecorrF(static_cast<float>(g2 * rsq)));
      return qqrd2e * qiqj * (factor_coul * rinv * r2inv + g2 * g_ewald * pc);
    } else {
      using namespace EwaldConst;
      const KK_FLOAT r = rsq * rinv;
      const KK_FLOAT grij = g_ewald * r;
      const KK_FLOAT expm2 = Kokkos::exp(-grij * grij);
      const KK_FLOAT t = static_cast<KK_FLOAT>(1.0) /
          (static_cast<KK_FLOAT>(1.0) + static_cast<KK_FLOAT>(EWALD_P) * grij);
      const KK_FLOAT erfc = t *
          (static_cast<KK_FLOAT>(A1) +
           t * (static_cast<KK_FLOAT>(A2) +
                t * (static_cast<KK_FLOAT>(A3) +
                     t * (static_cast<KK_FLOAT>(A4) + t * static_cast<KK_FLOAT>(A5))))) *
          expm2;
      const KK_FLOAT prefactor = qqrd2e * qiqj * rinv;
      KK_FLOAT forcecoul = prefactor * (erfc + static_cast<KK_FLOAT>(EWALD_F) * grij * expm2);
      if (factor_coul < static_cast<KK_FLOAT>(1.0))
        forcecoul -= (static_cast<KK_FLOAT>(1.0) - factor_coul) * prefactor;
      return forcecoul * r2inv;
    }
  }

  // real-space Ewald energy of one pair, with the Abramowitz-Stegun erfc()
  // of the standard kernel in either precision
  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT energy(const KK_FLOAT rsq, const KK_FLOAT rinv, const KK_FLOAT qiqj,
                  const KK_FLOAT factor_coul) const
  {
    using namespace EwaldConst;
    const KK_FLOAT r = rsq * rinv;
    const KK_FLOAT grij = g_ewald * r;
    const KK_FLOAT expm2 = Kokkos::exp(-grij * grij);
    const KK_FLOAT t = static_cast<KK_FLOAT>(1.0) /
        (static_cast<KK_FLOAT>(1.0) + static_cast<KK_FLOAT>(EWALD_P) * grij);
    const KK_FLOAT erfc = t *
        (static_cast<KK_FLOAT>(A1) +
         t * (static_cast<KK_FLOAT>(A2) +
              t * (static_cast<KK_FLOAT>(A3) +
                   t * (static_cast<KK_FLOAT>(A4) + t * static_cast<KK_FLOAT>(A5))))) *
        expm2;
    const KK_FLOAT prefactor = qqrd2e * qiqj * rinv;
    KK_FLOAT ecoul = prefactor * erfc;
    if (factor_coul < static_cast<KK_FLOAT>(1.0))
      ecoul -= (static_cast<KK_FLOAT>(1.0) - factor_coul) * prefactor;
    return ecoul;
  }
};

/* ----------------------------------------------------------------------
   per-type-pair coefficients of a physics struct.  With STACKPARAMS (at
   most MAX_TYPES_STACKPARAMS atom types) a copy of the style's stack array
   travels with the kernel arguments, otherwise the kernel reads the
   style's device view, as the standard kernels of pair_kokkos.h do.
------------------------------------------------------------------------- */

template <class T, class ViewType, bool STACKPARAMS> struct PairCompactTable;

template <class T, class ViewType> struct PairCompactTable<T, ViewType, true> {
  static constexpr int NT = MAX_TYPES_STACKPARAMS + 1;
  T m[NT][NT];

  void set(const T (&stack)[NT][NT], const ViewType & /*view*/, const int ntypes)
  {
    for (int i = 1; i <= ntypes; i++)
      for (int j = 1; j <= ntypes; j++) m[i][j] = stack[i][j];
  }

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  T operator()(const int i, const int j) const { return m[i][j]; }
};

template <class T, class ViewType> struct PairCompactTable<T, ViewType, false> {
  static constexpr int NT = MAX_TYPES_STACKPARAMS + 1;
  ViewType v;

  void set(const T (& /*stack*/)[NT][NT], const ViewType &view, const int /*ntypes*/) { v = view; }

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  T operator()(const int i, const int j) const { return v(i, j); }
};

// packed position and charge of one atom: each j gather is one 16-byte load
struct alignas(16) PairCompactXQ {
  KK_FLOAT x, y, z, q;
};

// energies and virial of a step: flags and per-atom arrays set by the
// caller, sums returned (pair/compact cluster only)
template <class DeviceType> struct PairCompactEV {
  int eflag_global = 0, eflag_atom = 0, vflag_global = 0, vflag_atom = 0;
  double eng_vdwl = 0.0, eng_coul = 0.0;
  double virial[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  typename ArrayTypes<DeviceType>::t_kkacc_1d d_eatom;
  typename ArrayTypes<DeviceType>::t_kkacc_1d_6 d_vatom;
  // with pair/async: the style's eng_vdwl, eng_coul and virial, to which
  // the join adds the global sums of a step that ran asynchronously (the
  // sums above then stay 0).  If not set, a step with energies or virial
  // runs synchronously.
  double *eng_vdwl_join = nullptr, *eng_coul_join = nullptr, *virial_join = nullptr;
};

struct PairCompactAsyncState;    // second device stream, see pair_compact_kokkos_impl.h
template <class DeviceType> class NeighClusterKokkos;

template <class DeviceType> class PairCompactKokkos {
 public:
  // call from init_style() of the style once neighflag is set: prints a
  // warning (once) if pair/compact or pair/async cannot be used as set
  void init(LAMMPS *lmp, int neighflag, const char *style);

  // true if the compact kernel computes this step: the settings of
  // supported() hold, no energy is needed, and at most the global virial
  // from f dot r (no_fdotr = the style's no_virial_fdotr_compute).  The
  // caller computes the virial after the kernel.  With pair/compact
  // cluster, also builds the cluster-pair list after each reneighboring,
  // also on steps that do not use it.
  bool active(LAMMPS *lmp, int neighflag, int eflag, int vflag, int no_fdotr);

  // true if the cluster-pair list replaces the pair style's neighbor list
  // (pair/compact cluster and its settings hold).  The style then makes
  // its neighbor list request occasional in init_style(), and active()
  // returns true on all steps, with energies and virial from compute().
  // If missing is given, it receives the settings that are not met.
  bool cluster_on(LAMMPS *lmp, int neighflag, std::string *missing = nullptr) const;

  // run the kernel with Physics<DeviceType, STACKPARAMS>, STACKPARAMS set
  // for at most MAX_TYPES_STACKPARAMS atom types.  fill(physics) sets the
  // coefficients; write it as a generic lambda, [&](auto &c) { ... }.  If
  // virial is given (the style's virial array on steps with vflag_fdotr), the
  // global virial from f dot r of the pair forces is added to it.  The caller
  // has synced x, f, q, type and its coefficient views to the device and
  // initialized the per-step flags (ev_init()).  Defined in
  // pair_compact_kokkos_impl.h, which the style's .cpp file includes.
  //
  // With 'package kokkos pair/async on', during a verlet/kk run the kernel
  // runs on a second device stream instead and writes its forces to a
  // separate array, so that it overlaps the bonded and kspace computations.
  // compute() then returns at once and registers KokkosLMP::pair_async_join,
  // which VerletKokkos calls before the forces are used: it waits for the
  // kernel, adds the virial, and adds the pair forces to f.
  //
  // With the cluster list, ev (if given) selects the energies and virial
  // to compute and receives their sums; the virial argument is not used.
  // With pair/async, a step with global energies or virial (no per-atom
  // ones) also runs on the second stream if ev gives the *_join targets:
  // the join then adds the sums to them instead.
  template <template <class, bool> class Physics, class Fill>
  void compute(LAMMPS *lmp, NeighListKokkos<DeviceType> *list, const Fill &fill,
               double *virial = nullptr, PairCompactEV<DeviceType> *ev = nullptr);

  // complete an asynchronous step (registered as KokkosLMP::pair_async_join).
  // Public because it launches a KOKKOS_LAMBDA, which CUDA does not allow
  // in a private or protected member function.
  void join(LAMMPS *lmp, double *virial);
  void join_cluster(LAMMPS *lmp);    // the same with the cluster-pair list

 private:
  Kokkos::View<PairCompactXQ *, DeviceType> d_xq;
  Kokkos::View<unsigned char *, DeviceType> d_type8;
  typename ArrayTypes<DeviceType>::t_kkacc_1d_3 d_fasync;
  std::shared_ptr<PairCompactAsyncState> async_state;    // shared by copies of the style
  std::shared_ptr<NeighClusterKokkos<DeviceType>> cluster;    // pair/compact cluster
  bool warned = false;
  bool use_cluster = false;      // set by active() for compute()
  int nsm = 0;                   // number of SMs of the GPU
  int persist_per_sm = 0;        // teams per SM of the overlapped cluster kernel
  Kokkos::View<int *, DeviceType> d_counter;    // work counter of the persistent kernel
  Kokkos::View<double *, DeviceType> d_ev;                                    // cluster: sums
  Kokkos::View<double *, LMPPinnedHostType> h_ev;                             // cluster: on host
  // cluster, asynchronous step: which sums join_cluster() adds, and where
  int join_eflag = 0, join_vflag = 0;
  double *join_eng_vdwl = nullptr, *join_eng_coul = nullptr, *join_virial = nullptr;
  Kokkos::View<KK_ACC_FLOAT *, DeviceType> d_ecl;                             // cluster: eatom
  Kokkos::View<KK_ACC_FLOAT *[6], Kokkos::LayoutRight, DeviceType> d_vcl;     // cluster: vatom

  void virial_fdotr(LAMMPS *lmp, const typename ArrayTypes<DeviceType>::t_kkacc_1d_3 &f,
                    double *virial) const;

  // pair/compact on, CUDA device, half list with newton on and
  // transposed, and at most 255 atom types (stored as one byte).  If
  // missing is given, it receives the settings that are not met.
  bool supported(LAMMPS *lmp, int neighflag, std::string *missing = nullptr) const;

  template <class Physics>
  void launch(LAMMPS *lmp, NeighListKokkos<DeviceType> *list, const Physics &physics,
              double *virial, PairCompactEV<DeviceType> *ev);
  template <class Physics, bool EV>
  void launch_cluster(LAMMPS *lmp, const Physics &physics, PairCompactEV<DeviceType> *ev,
                      const typename DeviceType::execution_space &space, bool async);
  // ATOM: per-atom energy/virial; LB: launch bounds, minimum teams per SM (0 = none)
  template <class Physics, bool EV, bool UNICUT, bool ATOM, int LB>
  void launch_cluster_kernel(LAMMPS *lmp, const Physics &physics, PairCompactEV<DeviceType> *ev,
                             double cutsq_max, const typename DeviceType::execution_space &space,
                             bool async);
};

}    // namespace LAMMPS_NS

#endif
