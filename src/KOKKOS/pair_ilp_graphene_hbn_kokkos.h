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
PairStyle(ilp/graphene/hbn/kk,PairILPGrapheneHBNKokkos<LMPDeviceType>);
PairStyle(ilp/graphene/hbn/kk/device,PairILPGrapheneHBNKokkos<LMPDeviceType>);
PairStyle(ilp/graphene/hbn/kk/host,PairILPGrapheneHBNKokkos<LMPHostType>);
// clang-format on
#else

// clang-format off
#ifndef LMP_PAIR_ILP_GRAPHENE_HBN_KOKKOS_H
#define LMP_PAIR_ILP_GRAPHENE_HBN_KOKKOS_H

#include "pair_ilp_graphene_hbn.h"
#include "pair_kokkos.h"
#include "neigh_list_kokkos.h"

namespace LAMMPS_NS {

struct ParamILPKokkos {
  KK_FLOAT z0, alpha, epsilon, C, delta, d, sR, reff, C6, S;
  KK_FLOAT delta2inv, seff, lambda, rcut;
  int ielement, jelement;
};

struct TagILPNormal {};

template<int EVFLAG>
struct TagILPFvdW {};

template<int EVFLAG>
struct TagILPFRep {};

template<class DeviceType>
class PairILPGrapheneHBNKokkos : public PairILPGrapheneHBN {
 public:
  enum {EnabledNeighFlags = FULL};
  enum {COUL_FLAG = 0};
  typedef DeviceType device_type;
  typedef ArrayTypes<DeviceType> AT;
  typedef EV_FLOAT value_type;

  PairILPGrapheneHBNKokkos(class LAMMPS *);
  ~PairILPGrapheneHBNKokkos() override;

  void compute(int, int) override;
  void coeff(int, char **) override;
  void init_style() override;
  double init_one(int, int) override;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(TagILPNormal, const int &, int &) const;

  template<int EVFLAG>
// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(TagILPFvdW<EVFLAG>, const int &, EV_FLOAT &) const;

  template<int EVFLAG>
// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(TagILPFvdW<EVFLAG>, const int &) const;

  template<int EVFLAG>
// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(TagILPFRep<EVFLAG>, const int &, EV_FLOAT &) const;

  template<int EVFLAG>
// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(TagILPFRep<EVFLAG>, const int &) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT calc_Tap(KK_FLOAT r_ij, KK_FLOAT Rcut) const
  {
    const KK_FLOAT r = r_ij / Rcut;
    if (r >= static_cast<KK_FLOAT>(1.0)) return static_cast<KK_FLOAT>(0.0);
    KK_FLOAT Tap = static_cast<KK_FLOAT>(20.0) * r - static_cast<KK_FLOAT>(70.0);
    Tap = Tap * r + static_cast<KK_FLOAT>(84.0);
    Tap = Tap * r - static_cast<KK_FLOAT>(35.0);
    Tap = Tap * r;
    Tap = Tap * r;
    Tap = Tap * r;
    Tap = Tap * r + static_cast<KK_FLOAT>(1.0);
    return Tap;
  }

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT calc_dTap(KK_FLOAT r_ij, KK_FLOAT Rcut) const
  {
    const KK_FLOAT r = r_ij / Rcut;
    if (r >= static_cast<KK_FLOAT>(1.0)) return static_cast<KK_FLOAT>(0.0);
    KK_FLOAT dTap = static_cast<KK_FLOAT>(140.0) * r - static_cast<KK_FLOAT>(420.0);
    dTap = dTap * r + static_cast<KK_FLOAT>(420.0);
    dTap = dTap * r - static_cast<KK_FLOAT>(140.0);
    dTap = dTap * r;
    dTap = dTap * r;
    dTap = dTap * r;
    return dTap / Rcut;
  }

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void ev_tally_xyz(EV_FLOAT &ev, const int &i, const int &j,
                    const KK_FLOAT &epair,
                    const KK_FLOAT &fx, const KK_FLOAT &fy, const KK_FLOAT &fz,
                    const KK_FLOAT &delx, const KK_FLOAT &dely, const KK_FLOAT &delz) const;

 protected:
  typedef Kokkos::DualView<ParamILPKokkos*, DeviceType> tdual_param_1d;
  typedef typename tdual_param_1d::t_dev_const t_param_1d_const;
  tdual_param_1d k_params;
  t_param_1d_const d_params;

  typename AT::t_int_2d d_elem2param;
  typename AT::t_kkfloat_2d d_cutILPsq;
  typename AT::t_kkfloat_2d d_cutsq;
  typename AT::t_int_1d d_map;

  typename AT::t_kkfloat_1d_3_lr_randomread x;
  typename AT::t_kkacc_1d_3 f;
  typename AT::t_int_1d_randomread type;
  typename AT::t_tagint_1d_randomread tag;
  typename AT::t_tagint_1d_randomread molecule;

  DAT::ttransform_kkacc_1d k_eatom;
  DAT::ttransform_kkacc_1d_6 k_vatom;
  typename AT::t_kkacc_1d d_eatom;
  typename AT::t_kkacc_1d_6 d_vatom;

  typename AT::t_int_1d d_numneigh;
  typename AT::t_neighbors_2d d_neighbors;
  typename AT::t_int_1d d_ilist;

  // per-atom intralayer neighbor list (at most 3 neighbors) and normal derivatives
  int kk_nmax;
  Kokkos::View<int*, DeviceType> d_ilp_numneigh;
  Kokkos::View<int*[3], DeviceType> d_ilp_neigh;
  Kokkos::View<KK_FLOAT*[3], DeviceType> d_normal;
  Kokkos::View<KK_FLOAT*[3][3], DeviceType> d_dnormdri;
  Kokkos::View<KK_FLOAT*[3][3][3], DeviceType> d_dnormal;

  int need_dup;
  int nlocal, eflag, vflag;
  int kk_tap_flag;

  using KKDeviceType = typename KKDevice<DeviceType>::value;

  template<typename DataType, typename Layout>
  using DupScatterView = KKScatterView<DataType, Layout, KKDeviceType, KKScatterSum, KKScatterDuplicated>;

  template<typename DataType, typename Layout>
  using NonDupScatterView = KKScatterView<DataType, Layout, KKDeviceType, KKScatterSum, KKScatterNonDuplicated>;

  DupScatterView<KK_ACC_FLOAT*[3], typename DAT::t_kkacc_1d_3::array_layout> dup_f;
  DupScatterView<KK_ACC_FLOAT*, typename DAT::t_kkacc_1d::array_layout> dup_eatom;
  DupScatterView<KK_ACC_FLOAT*[6], typename DAT::t_kkacc_1d_6::array_layout> dup_vatom;

  NonDupScatterView<KK_ACC_FLOAT*[3], typename DAT::t_kkacc_1d_3::array_layout> ndup_f;
  NonDupScatterView<KK_ACC_FLOAT*, typename DAT::t_kkacc_1d::array_layout> ndup_eatom;
  NonDupScatterView<KK_ACC_FLOAT*[6], typename DAT::t_kkacc_1d_6::array_layout> ndup_vatom;

  void sync_params_to_device();
  void sync_cutsq_to_device();
};

}    // namespace LAMMPS_NS

#endif
#endif
