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
PairStyle(extep/kk,PairExTePKokkos<LMPDeviceType>);
PairStyle(extep/kk/device,PairExTePKokkos<LMPDeviceType>);
PairStyle(extep/kk/host,PairExTePKokkos<LMPHostType>);
// clang-format on
#else

// clang-format off
#ifndef LMP_PAIR_EXTEP_KOKKOS_H
#define LMP_PAIR_EXTEP_KOKKOS_H

#include "pair_kokkos.h"
#include "pair_extep.h"
#include "neigh_list_kokkos.h"

namespace LAMMPS_NS {

struct FCorrParamKokkos {
  KK_FLOAT f_00, f_01, f_10, f_11;
  KK_FLOAT f_x_00, f_x_01, f_x_10, f_x_11;
  KK_FLOAT f_y_00, f_y_01, f_y_10, f_y_11;
};

struct ParamExTePKokkos {
  KK_FLOAT lam1, lam2, lam3;
  KK_FLOAT c, d, h;
  KK_FLOAT gamma, powerm;
  KK_FLOAT powern, beta;
  KK_FLOAT biga, bigb, bigd, bigr;
  KK_FLOAT cut, cutsq;
  KK_FLOAT c1, c2, c3, c4;
  int ielement, jelement, kelement;
  int powermint;
  KK_FLOAT Z_i, Z_j;
  KK_FLOAT ZBLcut, ZBLexpscale;
  KK_FLOAT c5, ca1, ca4;
  KK_FLOAT powern_del;


};

template<int NEIGHFLAG, int EVFLAG>
struct TagPairExTePCompute{};

struct TagPairExTePComputeShortNeigh{};

template<class DeviceType>
class PairExTePKokkos : public PairExTeP {
 public:
  enum {EnabledNeighFlags=HALF|HALFTHREAD};
  enum {COUL_FLAG=0};
  typedef DeviceType device_type;
  typedef ArrayTypes<DeviceType> AT;
  typedef EV_FLOAT value_type;

  PairExTePKokkos(class LAMMPS *);
  ~PairExTePKokkos() override;
  void compute(int, int) override;
  void coeff(int, char **) override;
  void init_style() override;

  template<int NEIGHFLAG, int EVFLAG>
// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(TagPairExTePCompute<NEIGHFLAG,EVFLAG>, const int&, EV_FLOAT&) const;

  template<int NEIGHFLAG, int EVFLAG>
// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(TagPairExTePCompute<NEIGHFLAG,EVFLAG>, const int&) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(TagPairExTePComputeShortNeigh, const int&) const;

  template<int NEIGHFLAG, int EVFLAG>
// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void extep_compute(const int&, EV_FLOAT&) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT ters_fc_k(const ParamExTePKokkos& param, const KK_FLOAT &r) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT ters_fc_d_k(const ParamExTePKokkos& param, const KK_FLOAT &r) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT ters_fa_k(const ParamExTePKokkos& param, const KK_FLOAT &r) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT ters_fa_d_k(const ParamExTePKokkos& param, const KK_FLOAT &r) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT ters_bij_k(const ParamExTePKokkos& param, const KK_FLOAT &zeta) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT ters_bij_d_k(const ParamExTePKokkos& param, const KK_FLOAT &zeta) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT ters_gijk_k(const ParamExTePKokkos& param, const KK_FLOAT &costheta) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT ters_gijk_d_k(const ParamExTePKokkos& param, const KK_FLOAT &costheta) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void repulsive_k(const ParamExTePKokkos& param, const KK_FLOAT &rsq,
                   KK_FLOAT &fforce, const int &eflag, KK_FLOAT &eng) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT zeta_k(const ParamExTePKokkos& param, const KK_FLOAT &rij, const KK_FLOAT &rik,
                  const KK_FLOAT *delr1, const KK_FLOAT *delr2) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void force_zeta_k(const ParamExTePKokkos& param, const KK_FLOAT &r, const KK_FLOAT &zeta_ij,
                    KK_FLOAT &fforce, KK_FLOAT &prefactor, const int &eflag, KK_FLOAT &eng) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void attractive_k(const ParamExTePKokkos& param, const KK_FLOAT &prefactor,
                    const KK_FLOAT &rsq1, const KK_FLOAT &rsq2,
                    const KK_FLOAT *delr1, const KK_FLOAT *delr2,
                    KK_FLOAT *fi, KK_FLOAT *fj, KK_FLOAT *fk) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void ters_zetaterm_d_k(const KK_FLOAT &prefactor, const KK_FLOAT *rij_hat, const KK_FLOAT &rij,
                         const KK_FLOAT *rik_hat, const KK_FLOAT &rik,
                         KK_FLOAT *dri, KK_FLOAT *drj, KK_FLOAT *drk,
                         const ParamExTePKokkos& param) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void costheta_d_k(const KK_FLOAT *rij_hat, const KK_FLOAT &rij,
                    const KK_FLOAT *rik_hat, const KK_FLOAT &rik,
                    KK_FLOAT *dri, KK_FLOAT *drj, KK_FLOAT *drk) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT envelop_function_k(const KK_FLOAT &x, const KK_FLOAT &y, KK_FLOAT &func_der) const;

// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  KK_FLOAT F_corr_k(const int &iel, const int &jel, const KK_FLOAT &Ndij, const KK_FLOAT &Ndji,
                    KK_FLOAT &dFN_x, KK_FLOAT &dFN_y) const;

  template<int NEIGHFLAG>
// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void ev_tally(EV_FLOAT &ev, const int &i, const int &j,
      const KK_FLOAT &epair, const KK_FLOAT &fpair, const KK_FLOAT &delx,
                const KK_FLOAT &dely, const KK_FLOAT &delz) const;

  template<int NEIGHFLAG>
// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void v_tally3(EV_FLOAT &ev, const int &i, const int &j, const int &k,
                KK_ACC_FLOAT *fj, KK_ACC_FLOAT *fk, KK_FLOAT *drij, KK_FLOAT *drik) const;

 protected:
  typedef Kokkos::DualView<int***,DeviceType> tdual_int_3d;
  typedef typename tdual_int_3d::t_dev_const_randomread t_int_3d_randomread;
  typedef typename tdual_int_3d::t_host t_host_int_3d;

  t_int_3d_randomread d_elem3param;
  typename AT::t_int_1d_randomread d_map;

  typedef Kokkos::DualView<ParamExTePKokkos*,DeviceType> tdual_param_1d;
  typedef typename tdual_param_1d::t_dev t_param_1d;
  typedef typename tdual_param_1d::t_host t_host_param_1d;

  t_param_1d d_params;

  typedef Kokkos::DualView<FCorrParamKokkos[MAXTYPES][MAXTYPES][NSPLINE][NSPLINE],DeviceType> tdual_fcorr_4d;
  typedef typename tdual_fcorr_4d::t_dev t_fcorr_4d;
  t_fcorr_4d d_F_corr_param;

  int inum, nlocal, nall, newton_pair;
  int neighflag;
  int eflag, vflag;

  typename AT::t_kkfloat_1d_3_lr_randomread x;
  typename AT::t_kkacc_1d_3 f;
  typename AT::t_int_1d_randomread type;
  typename AT::t_tagint_1d_randomread tag;

  DAT::ttransform_kkacc_1d k_eatom;
  DAT::ttransform_kkacc_1d_6 k_vatom;
  typename AT::t_kkacc_1d d_eatom;
  typename AT::t_kkacc_1d_6 d_vatom;

  typename AT::t_int_1d d_ilist;
  typename AT::t_int_1d d_numneigh;
  typename AT::t_neighbors_2d d_neighbors;

  typename AT::t_int_1d d_numneigh_short;
  typename AT::t_neighbors_2d d_neighbors_short;

  typename AT::t_kkfloat_1d d_Nt;
  typename AT::t_kkfloat_1d d_Nd;

  Kokkos::DualView<int,DeviceType> k_resize;
  typename Kokkos::DualView<int,DeviceType>::t_dev d_resize;

  KK_FLOAT cutmaxsq;

  int need_dup;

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

  friend void pair_virial_fdotr_compute<PairExTePKokkos>(PairExTePKokkos*);
};

}    // namespace LAMMPS_NS

#endif
#endif
