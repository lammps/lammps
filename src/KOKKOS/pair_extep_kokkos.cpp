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

/* ----------------------------------------------------------------------
   Contributing author: Mehmet Goktug Karoglu (Istanbul Technical University)
   Based on PairExTeP (Jan Los) and PairTersoffKokkos (Ray Shan, Christian Trott)
------------------------------------------------------------------------- */

#include "pair_extep_kokkos.h"

#include "atom_kokkos.h"
#include "atom_masks.h"
#include "comm.h"
#include "error.h"
#include "force.h"
#include "kokkos.h"
#include "math_const.h"
#include "memory_kokkos.h"
#include "neigh_list_kokkos.h"
#include "neigh_request.h"
#include "neighbor.h"
#include "suffix.h"

#include <cmath>

using namespace LAMMPS_NS;
using namespace MathConst;

/* ---------------------------------------------------------------------- */

template<class DeviceType>
PairExTePKokkos<DeviceType>::PairExTePKokkos(LAMMPS *lmp) : PairExTeP(lmp)
{
  respa_enable = 0;
  suffix_flag |= Suffix::KOKKOS;

  kokkosable = 1;
  atomKK = (AtomKokkos *) atom;
  execution_space = ExecutionSpaceFromDevice<DeviceType>::space;
  datamask_read = X_MASK | F_MASK | TAG_MASK | TYPE_MASK | ENERGY_MASK | VIRIAL_MASK;
  datamask_modify = F_MASK | ENERGY_MASK | VIRIAL_MASK;

  k_resize = Kokkos::DualView<int,DeviceType>("PairExTePKokkos::resize");
  d_resize = k_resize.template view<DeviceType>();
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
PairExTePKokkos<DeviceType>::~PairExTePKokkos()
{
  if (!copymode) {
    memoryKK->destroy_kokkos(k_eatom,eatom);
    memoryKK->destroy_kokkos(k_vatom,vatom);
  }
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairExTePKokkos<DeviceType>::coeff(int narg, char **arg)
{
  PairExTeP::coeff(narg,arg);

  // sync map
  int n = atom->ntypes;
  DAT::tdual_int_1d k_map = DAT::tdual_int_1d("pair:map",n+1);
  HAT::t_int_1d h_map = k_map.view_host();
  for (int i = 1; i <= n; i++)
    h_map[i] = map[i];
  k_map.modify_host();
  k_map.template sync<DeviceType>();
  d_map = k_map.template view<DeviceType>();

  // sync elem3param
  tdual_int_3d k_elem3param = tdual_int_3d("pair:elem3param",nelements,nelements,nelements);
  t_host_int_3d h_elem3param = k_elem3param.view_host();
  for (int i = 0; i < nelements; i++)
    for (int j = 0; j < nelements; j++)
      for (int k = 0; k < nelements; k++)
        h_elem3param(i,j,k) = elem3param[i][j][k];
  k_elem3param.modify_host();
  k_elem3param.template sync<DeviceType>();
  d_elem3param = k_elem3param.template view<DeviceType>();

  // sync params
  tdual_param_1d k_params = tdual_param_1d("pair:params",nparams);
  t_host_param_1d h_params = k_params.view_host();
  for (int i = 0; i < nparams; i++) {
    auto &dst = h_params(i);
    const auto &src = params[i];
    dst.lam1 = static_cast<KK_FLOAT>(src.lam1);
    dst.lam2 = static_cast<KK_FLOAT>(src.lam2);
    dst.lam3 = static_cast<KK_FLOAT>(src.lam3);
    dst.c = static_cast<KK_FLOAT>(src.c);
    dst.d = static_cast<KK_FLOAT>(src.d);
    dst.h = static_cast<KK_FLOAT>(src.h);
    dst.gamma = static_cast<KK_FLOAT>(src.gamma);
    dst.powerm = static_cast<KK_FLOAT>(src.powerm);
    dst.powern = static_cast<KK_FLOAT>(src.powern);
    dst.beta = static_cast<KK_FLOAT>(src.beta);
    dst.biga = static_cast<KK_FLOAT>(src.biga);
    dst.bigb = static_cast<KK_FLOAT>(src.bigb);
    dst.bigd = static_cast<KK_FLOAT>(src.bigd);
    dst.bigr = static_cast<KK_FLOAT>(src.bigr);
    dst.cut = static_cast<KK_FLOAT>(src.cut);
    dst.cutsq = static_cast<KK_FLOAT>(src.cutsq);
    dst.c1 = static_cast<KK_FLOAT>(src.c1);
    dst.c2 = static_cast<KK_FLOAT>(src.c2);
    dst.c3 = static_cast<KK_FLOAT>(src.c3);
    dst.c4 = static_cast<KK_FLOAT>(src.c4);
    dst.ielement = src.ielement;
    dst.jelement = src.jelement;
    dst.kelement = src.kelement;
    dst.powermint = src.powermint;
    dst.Z_i = static_cast<KK_FLOAT>(src.Z_i);
    dst.Z_j = static_cast<KK_FLOAT>(src.Z_j);
    dst.ZBLcut = static_cast<KK_FLOAT>(src.ZBLcut);
    dst.ZBLexpscale = static_cast<KK_FLOAT>(src.ZBLexpscale);
    dst.c5 = static_cast<KK_FLOAT>(src.c5);
    dst.ca1 = static_cast<KK_FLOAT>(src.ca1);
    dst.ca4 = static_cast<KK_FLOAT>(src.ca4);
    dst.powern_del = static_cast<KK_FLOAT>(src.powern_del);
  }
  k_params.modify_host();
  k_params.template sync<DeviceType>();
  d_params = k_params.template view<DeviceType>();

  // sync F_corr_param spline table
  tdual_fcorr_4d k_fcorr = tdual_fcorr_4d("pair:F_corr_param");
  auto h_fcorr = k_fcorr.view_host();
  for (int a = 0; a < MAXTYPES; a++)
    for (int b = 0; b < MAXTYPES; b++)
      for (int c = 0; c < NSPLINE; c++)
        for (int d = 0; d < NSPLINE; d++)
          {
            auto &dst = h_fcorr(a,b,c,d);
            const auto &src = F_corr_param[a][b][c][d];
            dst.f_00 = static_cast<KK_FLOAT>(src.f_00);
            dst.f_01 = static_cast<KK_FLOAT>(src.f_01);
            dst.f_10 = static_cast<KK_FLOAT>(src.f_10);
            dst.f_11 = static_cast<KK_FLOAT>(src.f_11);
            dst.f_x_00 = static_cast<KK_FLOAT>(src.f_x_00);
            dst.f_x_01 = static_cast<KK_FLOAT>(src.f_x_01);
            dst.f_x_10 = static_cast<KK_FLOAT>(src.f_x_10);
            dst.f_x_11 = static_cast<KK_FLOAT>(src.f_x_11);
            dst.f_y_00 = static_cast<KK_FLOAT>(src.f_y_00);
            dst.f_y_01 = static_cast<KK_FLOAT>(src.f_y_01);
            dst.f_y_10 = static_cast<KK_FLOAT>(src.f_y_10);
            dst.f_y_11 = static_cast<KK_FLOAT>(src.f_y_11);
          }
  k_fcorr.modify_host();
  k_fcorr.template sync<DeviceType>();
  d_F_corr_param = k_fcorr.template view<DeviceType>();

  cutmaxsq = static_cast<KK_FLOAT>(cutmax * cutmax);
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairExTePKokkos<DeviceType>::init_style()
{
  PairExTeP::init_style();

  neighflag = lmp->kokkos->neighflag;
  auto request = neighbor->find_request(this);
  request->set_kokkos_host(std::is_same_v<DeviceType,LMPHostType> &&
                           !std::is_same_v<DeviceType,LMPDeviceType>);
  request->set_kokkos_device(std::is_same_v<DeviceType,LMPDeviceType>);
  if (neighflag == FULL)
    error->all(FLERR,"Must use half neighbor list style with pair extep/kk");
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairExTePKokkos<DeviceType>::compute(int eflag_in, int vflag_in)
{
  eflag = eflag_in;
  vflag = vflag_in;

  ev_init(eflag,vflag,0);

  if (eflag_atom) {
    memoryKK->destroy_kokkos(k_eatom,eatom);
    memoryKK->create_kokkos(k_eatom,eatom,maxeatom,"pair:eatom");
    d_eatom = k_eatom.view<DeviceType>();
  }
  if (vflag_either) {
    memoryKK->destroy_kokkos(k_vatom,vatom);
    memoryKK->create_kokkos(k_vatom,vatom,maxvatom,"pair:vatom");
    d_vatom = k_vatom.view<DeviceType>();
  }

  atomKK->sync(execution_space,datamask_read);
  if (eflag || vflag) atomKK->modified(execution_space,datamask_modify);
  else atomKK->modified(execution_space,F_MASK);

  x = atomKK->k_x.view<DeviceType>();
  f = atomKK->k_f.view<DeviceType>();
  type = atomKK->k_type.view<DeviceType>();
  tag = atomKK->k_tag.view<DeviceType>();
  nlocal = atom->nlocal;
  nall = atom->nlocal + atom->nghost;
  newton_pair = force->newton_pair;

  inum = list->inum;
  const int ignum = inum + list->gnum;
  NeighListKokkos<DeviceType>* k_list = static_cast<NeighListKokkos<DeviceType>*>(list);
  d_numneigh = k_list->d_numneigh;
  d_neighbors = k_list->d_neighbors;
  d_ilist = k_list->d_ilist;

  // Allocate Nt and Nd for all owned + ghost atoms
  if ((int)d_Nt.extent(0) < nall) {
    d_Nt = typename AT::t_kkfloat_1d("PairExTePKokkos::Nt",nall);
    d_Nd = typename AT::t_kkfloat_1d("PairExTePKokkos::Nd",nall);
  }

  // Build short neighbor list + Nt/Nd for owned and ghost atoms (0..ignum)
  int max_neighs = d_neighbors_short.extent(1);
  if (max_neighs < 16) max_neighs = 16;

  if ((int)d_numneigh_short.extent(0) < ignum || (int)d_neighbors_short.extent(0) < ignum) {
    d_numneigh_short = typename AT::t_int_1d("PairExTePKokkos::numneigh_short",ignum);
    d_neighbors_short = typename AT::t_neighbors_2d("PairExTePKokkos::neighbors_short",ignum,max_neighs);
  }

  int resize = 1;
  while (resize) {
    k_resize.view_host()() = 0;
    k_resize.modify_host();
    k_resize.template sync<DeviceType>();

    copymode = 1;
    Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagPairExTePComputeShortNeigh>(0,ignum),*this);
    copymode = 0;

    k_resize.template modify<DeviceType>();
    k_resize.sync_host();
    resize = k_resize.view_host()();
    if (resize) {
      max_neighs *= 2;
      d_neighbors_short = typename AT::t_neighbors_2d("PairExTePKokkos::neighbors_short",ignum,max_neighs);
    }
  }

  // Set up ScatterViews for thread-safe accumulation
  need_dup = lmp->kokkos->need_dup<DeviceType>();
  if (need_dup) {
    dup_f     = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, Kokkos::Experimental::ScatterDuplicated>(f);
    dup_eatom = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, Kokkos::Experimental::ScatterDuplicated>(d_eatom);
    dup_vatom = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, Kokkos::Experimental::ScatterDuplicated>(d_vatom);
  } else {
    ndup_f     = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, Kokkos::Experimental::ScatterNonDuplicated>(f);
    ndup_eatom = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, Kokkos::Experimental::ScatterNonDuplicated>(d_eatom);
    ndup_vatom = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, Kokkos::Experimental::ScatterNonDuplicated>(d_vatom);
  }

  EV_FLOAT ev;

  copymode = 1;
  if (evflag) {
    if (neighflag == HALF)
      Kokkos::parallel_reduce(Kokkos::RangePolicy<DeviceType, TagPairExTePCompute<HALF,1>>(0,inum),*this,ev);
    else
      Kokkos::parallel_reduce(Kokkos::RangePolicy<DeviceType, TagPairExTePCompute<HALFTHREAD,1>>(0,inum),*this,ev);
  } else {
    if (neighflag == HALF)
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagPairExTePCompute<HALF,0>>(0,inum),*this);
    else
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagPairExTePCompute<HALFTHREAD,0>>(0,inum),*this);
  }
  copymode = 0;

  if (need_dup) {
    Kokkos::Experimental::contribute(f, dup_f);
    if (eflag_atom) Kokkos::Experimental::contribute(d_eatom, dup_eatom);
    if (vflag_atom) Kokkos::Experimental::contribute(d_vatom, dup_vatom);
    dup_f = {};
    dup_eatom = {};
    dup_vatom = {};
  }

  if (eflag_global) eng_vdwl += static_cast<double>(ev.evdwl);
  if (vflag_global) {
    virial[0] += static_cast<double>(ev.v[0]);
    virial[1] += static_cast<double>(ev.v[1]);
    virial[2] += static_cast<double>(ev.v[2]);
    virial[3] += static_cast<double>(ev.v[3]);
    virial[4] += static_cast<double>(ev.v[4]);
    virial[5] += static_cast<double>(ev.v[5]);
  }

  if (eflag_atom) {
    k_eatom.template modify<DeviceType>();
    k_eatom.sync_host();
  }
  if (vflag_atom) {
    k_vatom.template modify<DeviceType>();
    k_vatom.sync_host();
  }

  if (vflag_fdotr) pair_virial_fdotr_compute(this);
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairExTePKokkos<DeviceType>::operator()(TagPairExTePComputeShortNeigh, const int& ii) const
{
  const int i = d_ilist(ii);
  const int itype = d_map(type(i));
  const KK_FLOAT xtmp = x(i,0);
  const KK_FLOAT ytmp = x(i,1);
  const KK_FLOAT ztmp = x(i,2);

  const int jnum = d_numneigh(i);
  const int max_short = d_neighbors_short.extent(1);

  KK_FLOAT nt_i = static_cast<KK_FLOAT>(0.0);
  KK_FLOAT nd_i = static_cast<KK_FLOAT>(0.0);
  int n = 0;

  for (int jj = 0; jj < jnum; jj++) {
    int j = d_neighbors(i,jj);
    j &= NEIGHMASK;
    const KK_FLOAT delx = xtmp - x(j,0);
    const KK_FLOAT dely = ytmp - x(j,1);
    const KK_FLOAT delz = ztmp - x(j,2);
    const KK_FLOAT rsq = delx*delx + dely*dely + delz*delz;

    const int jtype = d_map(type(j));
    const int iparam_ij = d_elem3param(itype,jtype,jtype);

    if (rsq < d_params(iparam_ij).cutsq) {
      if (n < max_short) {
        d_neighbors_short(ii,n) = j;
      } else {
        Kokkos::atomic_max(&d_resize(), 1);
      }
      n++;
      const KK_FLOAT tmp_fc = ters_fc_k(d_params(iparam_ij), Kokkos::sqrt(rsq));
      nt_i += tmp_fc;
      if (itype != jtype) nd_i += tmp_fc;
    }
  }

  d_numneigh_short(ii) = n;
  d_Nt(i) = nt_i;
  d_Nd(i) = nd_i;
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
template<int NEIGHFLAG, int EVFLAG>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairExTePKokkos<DeviceType>::operator()(TagPairExTePCompute<NEIGHFLAG,EVFLAG>, const int& ii, EV_FLOAT& ev) const
{
  this->template extep_compute<NEIGHFLAG,EVFLAG>(ii, ev);
}

template<class DeviceType>
template<int NEIGHFLAG, int EVFLAG>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairExTePKokkos<DeviceType>::operator()(TagPairExTePCompute<NEIGHFLAG,EVFLAG>, const int& ii) const
{
  EV_FLOAT ev;
  this->template extep_compute<NEIGHFLAG,EVFLAG>(ii, ev);
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
template<int NEIGHFLAG, int EVFLAG>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairExTePKokkos<DeviceType>::extep_compute(const int& ii, EV_FLOAT& ev) const
{
  auto v_f = ScatterViewHelper<NeedDup_v<NEIGHFLAG,DeviceType>,decltype(dup_f),decltype(ndup_f)>::get(dup_f,ndup_f);
  auto a_f = v_f.template access<AtomicDup_v<NEIGHFLAG,DeviceType>>();

  const int i = d_ilist(ii);
  const tagint itag = tag(i);
  const int itype = d_map(type(i));
  const KK_FLOAT xtmp = x(i,0);
  const KK_FLOAT ytmp = x(i,1);
  const KK_FLOAT ztmp = x(i,2);

  const int jnum = d_numneigh_short(ii);

  KK_ACC_FLOAT f_x = static_cast<KK_ACC_FLOAT>(0.0);
  KK_ACC_FLOAT f_y = static_cast<KK_ACC_FLOAT>(0.0);
  KK_ACC_FLOAT f_z = static_cast<KK_ACC_FLOAT>(0.0);

  // Two-body repulsive interactions
  for (int jj = 0; jj < jnum; jj++) {
    const int j = d_neighbors_short(ii,jj);
    const tagint jtag = tag(j);

    if (itag > jtag) {
      if ((itag+jtag) % 2 == 0) continue;
    } else if (itag < jtag) {
      if ((itag+jtag) % 2 == 1) continue;
    } else {
      if (x(j,2) < ztmp) continue;
      if (x(j,2) == ztmp && x(j,1) < ytmp) continue;
      if (x(j,2) == ztmp && x(j,1) == ytmp && x(j,0) < xtmp) continue;
    }

    const int jtype = d_map(type(j));
    const KK_FLOAT delx = xtmp - x(j,0);
    const KK_FLOAT dely = ytmp - x(j,1);
    const KK_FLOAT delz = ztmp - x(j,2);
    const KK_FLOAT rsq = delx*delx + dely*dely + delz*delz;

    const int iparam_ij = d_elem3param(itype,jtype,jtype);
    if (rsq > d_params(iparam_ij).cutsq) continue;

    KK_FLOAT fpair = static_cast<KK_FLOAT>(0.0);
    KK_FLOAT evdwl = static_cast<KK_FLOAT>(0.0);
    repulsive_k(d_params(iparam_ij), rsq, fpair, eflag, evdwl);

    f_x += static_cast<KK_ACC_FLOAT>(delx*fpair);
    f_y += static_cast<KK_ACC_FLOAT>(dely*fpair);
    f_z += static_cast<KK_ACC_FLOAT>(delz*fpair);
    a_f(j,0) -= static_cast<KK_ACC_FLOAT>(delx*fpair);
    a_f(j,1) -= static_cast<KK_ACC_FLOAT>(dely*fpair);
    a_f(j,2) -= static_cast<KK_ACC_FLOAT>(delz*fpair);

    if (EVFLAG) {
      if (eflag) ev.evdwl += static_cast<KK_ACC_FLOAT>(evdwl);
      if (vflag_either || eflag_atom)
        this->template ev_tally<NEIGHFLAG>(ev,i,j,evdwl,fpair,delx,dely,delz);
    }
  }

  // Three-body interactions: -(bij + Fcorrection) * fA
  for (int jj = 0; jj < jnum; jj++) {
    const int j = d_neighbors_short(ii,jj);
    const int jtype = d_map(type(j));
    const int iparam_ij = d_elem3param(itype,jtype,jtype);

    KK_FLOAT delr1[3];
    delr1[0] = x(j,0) - xtmp;
    delr1[1] = x(j,1) - ytmp;
    delr1[2] = x(j,2) - ztmp;
    const KK_FLOAT rsq1 = delr1[0]*delr1[0] + delr1[1]*delr1[1] + delr1[2]*delr1[2];
    if (rsq1 > d_params(iparam_ij).cutsq) continue;

    const KK_FLOAT r = Kokkos::sqrt(rsq1);
    const KK_FLOAT fc_ij = ters_fc_k(d_params(iparam_ij), r);

    // F_IJ (1): bond-order correction F_corr * envelop_function
    KK_FLOAT Ntij = d_Nt(i) - fc_ij;
    KK_FLOAT Ndij = d_Nd(i);
    KK_FLOAT Ntji = d_Nt(j) - fc_ij;
    KK_FLOAT Ndji = d_Nd(j);
    if (jtype != itype) {
      Ndij -= fc_ij;
      Ndji -= fc_ij;
    }
    if (Ntij < static_cast<KK_FLOAT>(0.0)) Ntij = static_cast<KK_FLOAT>(0.0);
    if (Ndij < static_cast<KK_FLOAT>(0.0)) Ndij = static_cast<KK_FLOAT>(0.0);
    if (Ntji < static_cast<KK_FLOAT>(0.0)) Ntji = static_cast<KK_FLOAT>(0.0);
    if (Ndji < static_cast<KK_FLOAT>(0.0)) Ndji = static_cast<KK_FLOAT>(0.0);

    KK_FLOAT dFXY_dNdij = static_cast<KK_FLOAT>(0.0);
    KK_FLOAT dFXY_dNdji = static_cast<KK_FLOAT>(0.0);
    const KK_FLOAT FXY = F_corr_k(itype, jtype, Ndij, Ndji, dFXY_dNdij, dFXY_dNdji);

    KK_FLOAT dfenv_ij = static_cast<KK_FLOAT>(0.0);
    const KK_FLOAT fenv = envelop_function_k(Ntij, Ntji, dfenv_ij);

    const KK_FLOAT Fc = fenv * FXY;
    const KK_FLOAT dFc_dNtij = dfenv_ij * FXY;
    const KK_FLOAT dFc_dNdij = fenv * dFXY_dNdij;

    const KK_FLOAT fa = ters_fa_k(d_params(iparam_ij), r);
    const KK_FLOAT fa_d = ters_fa_d_k(d_params(iparam_ij), r);
    const KK_FLOAT deng = static_cast<KK_FLOAT>(0.5) * fa * Fc;
    KK_FLOAT fpair = static_cast<KK_FLOAT>(0.5) * fa_d * Fc / r;

    f_x += static_cast<KK_ACC_FLOAT>(delr1[0]*fpair);
    f_y += static_cast<KK_ACC_FLOAT>(delr1[1]*fpair);
    f_z += static_cast<KK_ACC_FLOAT>(delr1[2]*fpair);
    KK_ACC_FLOAT fj_x = -static_cast<KK_ACC_FLOAT>(delr1[0]*fpair);
    KK_ACC_FLOAT fj_y = -static_cast<KK_ACC_FLOAT>(delr1[1]*fpair);
    KK_ACC_FLOAT fj_z = -static_cast<KK_ACC_FLOAT>(delr1[2]*fpair);

    if (EVFLAG) {
      if (eflag) ev.evdwl += static_cast<KK_ACC_FLOAT>(deng);
      if (vflag_either || eflag_atom)
        this->template ev_tally<NEIGHFLAG>(ev,i,j,deng,-fpair,-delr1[0],-delr1[1],-delr1[2]);
    }

    // Accumulate zeta_ij and apply F_IJ (2) spline derivative forces
    KK_FLOAT zeta_ij = static_cast<KK_FLOAT>(0.0);
    for (int kk = 0; kk < jnum; kk++) {
      if (jj == kk) continue;
      const int k = d_neighbors_short(ii,kk);
      const int ktype = d_map(type(k));
      const int iparam_ijk = d_elem3param(itype,jtype,ktype);

      KK_FLOAT delr2[3];
      delr2[0] = x(k,0) - xtmp;
      delr2[1] = x(k,1) - ytmp;
      delr2[2] = x(k,2) - ztmp;
      const KK_FLOAT rsq2 = delr2[0]*delr2[0] + delr2[1]*delr2[1] + delr2[2]*delr2[2];
      if (rsq2 > d_params(iparam_ijk).cutsq) continue;

      const KK_FLOAT r2 = Kokkos::sqrt(rsq2);
      zeta_ij += zeta_k(d_params(iparam_ijk), r, r2, delr1, delr2);

      // F_IJ (2)
      const int iparam_ik = d_elem3param(itype,ktype,0);
      const KK_FLOAT fc_ik_d = ters_fc_d_k(d_params(iparam_ik), r2);
      const KK_FLOAT fc_prefac_ik_0 = fc_ik_d * fa / r2;
      KK_FLOAT fc_prefac_ik = dFc_dNtij * fc_prefac_ik_0;
      if (itype != ktype) {
        fc_prefac_ik += dFc_dNdij * fc_prefac_ik_0;
      }
      if (fc_prefac_ik != static_cast<KK_FLOAT>(0.0)) {
        f_x += static_cast<KK_ACC_FLOAT>(fc_prefac_ik * delr2[0]);
        f_y += static_cast<KK_ACC_FLOAT>(fc_prefac_ik * delr2[1]);
        f_z += static_cast<KK_ACC_FLOAT>(fc_prefac_ik * delr2[2]);
        a_f(k,0) -= static_cast<KK_ACC_FLOAT>(fc_prefac_ik * delr2[0]);
        a_f(k,1) -= static_cast<KK_ACC_FLOAT>(fc_prefac_ik * delr2[1]);
        a_f(k,2) -= static_cast<KK_ACC_FLOAT>(fc_prefac_ik * delr2[2]);
        if (EVFLAG && vflag_either)
          this->template ev_tally<NEIGHFLAG>(ev,i,k,static_cast<KK_FLOAT>(0.0),-fc_prefac_ik,delr2[0],delr2[1],delr2[2]);
      }
    }

    // Pairwise force due to zeta
    KK_FLOAT prefactor = static_cast<KK_FLOAT>(0.0);
    KK_FLOAT evdwl = static_cast<KK_FLOAT>(0.0);
    force_zeta_k(d_params(iparam_ij), r, zeta_ij, fpair, prefactor, eflag, evdwl);

    f_x += static_cast<KK_ACC_FLOAT>(delr1[0]*fpair);
    f_y += static_cast<KK_ACC_FLOAT>(delr1[1]*fpair);
    f_z += static_cast<KK_ACC_FLOAT>(delr1[2]*fpair);
    fj_x -= static_cast<KK_ACC_FLOAT>(delr1[0]*fpair);
    fj_y -= static_cast<KK_ACC_FLOAT>(delr1[1]*fpair);
    fj_z -= static_cast<KK_ACC_FLOAT>(delr1[2]*fpair);

    if (EVFLAG) {
      if (eflag) ev.evdwl += static_cast<KK_ACC_FLOAT>(evdwl);
      if (vflag_either || eflag_atom)
        this->template ev_tally<NEIGHFLAG>(ev,i,j,evdwl,-fpair,-delr1[0],-delr1[1],-delr1[2]);
    }

    // Attractive three-body term via loop over k
    for (int kk = 0; kk < jnum; kk++) {
      if (jj == kk) continue;
      const int k = d_neighbors_short(ii,kk);
      const int ktype = d_map(type(k));
      const int iparam_ijk = d_elem3param(itype,jtype,ktype);

      KK_FLOAT delr2[3];
      delr2[0] = x(k,0) - xtmp;
      delr2[1] = x(k,1) - ytmp;
      delr2[2] = x(k,2) - ztmp;
      const KK_FLOAT rsq2 = delr2[0]*delr2[0] + delr2[1]*delr2[1] + delr2[2]*delr2[2];
      if (rsq2 > d_params(iparam_ijk).cutsq) continue;

      KK_FLOAT fi_k[3], fj_k[3], fk_k[3];
      attractive_k(d_params(iparam_ijk), prefactor, rsq1, rsq2, delr1, delr2, fi_k, fj_k, fk_k);

      f_x += static_cast<KK_ACC_FLOAT>(fi_k[0]);
      f_y += static_cast<KK_ACC_FLOAT>(fi_k[1]);
      f_z += static_cast<KK_ACC_FLOAT>(fi_k[2]);
      fj_x += static_cast<KK_ACC_FLOAT>(fj_k[0]);
      fj_y += static_cast<KK_ACC_FLOAT>(fj_k[1]);
      fj_z += static_cast<KK_ACC_FLOAT>(fj_k[2]);
      a_f(k,0) += static_cast<KK_ACC_FLOAT>(fk_k[0]);
      a_f(k,1) += static_cast<KK_ACC_FLOAT>(fk_k[1]);
      a_f(k,2) += static_cast<KK_ACC_FLOAT>(fk_k[2]);

      if (EVFLAG && vflag_either) {
        KK_ACC_FLOAT fj_acc[3] = {static_cast<KK_ACC_FLOAT>(fj_k[0]), static_cast<KK_ACC_FLOAT>(fj_k[1]), static_cast<KK_ACC_FLOAT>(fj_k[2])};
        KK_ACC_FLOAT fk_acc[3] = {static_cast<KK_ACC_FLOAT>(fk_k[0]), static_cast<KK_ACC_FLOAT>(fk_k[1]), static_cast<KK_ACC_FLOAT>(fk_k[2])};
        this->template v_tally3<NEIGHFLAG>(ev,i,j,k,fj_acc,fk_acc,delr1,delr2);
      }
    }

    a_f(j,0) += fj_x;
    a_f(j,1) += fj_y;
    a_f(j,2) += fj_z;
  }

  a_f(i,0) += f_x;
  a_f(i,1) += f_y;
  a_f(i,2) += f_z;
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
KK_FLOAT PairExTePKokkos<DeviceType>::ters_fc_k(const ParamExTePKokkos& param, const KK_FLOAT &r) const
{
  const KK_FLOAT ters_R = param.bigr;
  const KK_FLOAT ters_D = param.bigd;
  if (r < ters_R - ters_D) return static_cast<KK_FLOAT>(1.0);
  if (r > ters_R + ters_D) return static_cast<KK_FLOAT>(0.0);
  return static_cast<KK_FLOAT>(0.5) * (static_cast<KK_FLOAT>(1.0) - Kokkos::sin(static_cast<KK_FLOAT>(MY_PI2) * (r - ters_R) / ters_D));
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
KK_FLOAT PairExTePKokkos<DeviceType>::ters_fc_d_k(const ParamExTePKokkos& param, const KK_FLOAT &r) const
{
  const KK_FLOAT ters_R = param.bigr;
  const KK_FLOAT ters_D = param.bigd;
  if (r < ters_R - ters_D) return static_cast<KK_FLOAT>(0.0);
  if (r > ters_R + ters_D) return static_cast<KK_FLOAT>(0.0);
  return -(static_cast<KK_FLOAT>(MY_PI4) / ters_D) * Kokkos::cos(static_cast<KK_FLOAT>(MY_PI2) * (r - ters_R) / ters_D);
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
KK_FLOAT PairExTePKokkos<DeviceType>::ters_fa_k(const ParamExTePKokkos& param, const KK_FLOAT &r) const
{
  if (r > param.bigr + param.bigd) return static_cast<KK_FLOAT>(0.0);
  return -param.bigb * Kokkos::exp(-param.lam2 * r) * ters_fc_k(param, r);
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
KK_FLOAT PairExTePKokkos<DeviceType>::ters_fa_d_k(const ParamExTePKokkos& param, const KK_FLOAT &r) const
{
  if (r > param.bigr + param.bigd) return static_cast<KK_FLOAT>(0.0);
  return param.bigb * Kokkos::exp(-param.lam2 * r) *
    (param.lam2 * ters_fc_k(param, r) - ters_fc_d_k(param, r));
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
KK_FLOAT PairExTePKokkos<DeviceType>::ters_bij_k(const ParamExTePKokkos& param, const KK_FLOAT &zeta) const
{
  const KK_FLOAT tmp = param.beta * zeta;
  if (tmp > param.c1) return static_cast<KK_FLOAT>(1.0) / Kokkos::sqrt(tmp);
  if (tmp > param.c2)
    return (static_cast<KK_FLOAT>(1.0) - Kokkos::pow(tmp, -param.powern) / (static_cast<KK_FLOAT>(2.0) * param.powern)) / Kokkos::sqrt(tmp);
  if (tmp < param.c4) return static_cast<KK_FLOAT>(1.0);
  if (tmp < param.c3)
    return static_cast<KK_FLOAT>(1.0) - Kokkos::pow(tmp, param.powern) / (static_cast<KK_FLOAT>(2.0) * param.powern);
  return Kokkos::pow(static_cast<KK_FLOAT>(1.0) + Kokkos::pow(tmp, param.powern), -static_cast<KK_FLOAT>(1.0) / (static_cast<KK_FLOAT>(2.0) * param.powern));
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
KK_FLOAT PairExTePKokkos<DeviceType>::ters_bij_d_k(const ParamExTePKokkos& param, const KK_FLOAT &zeta) const
{
  const KK_FLOAT tmp = param.beta * zeta;
  if (tmp > param.c1) return param.beta * static_cast<KK_FLOAT>(-0.5) * Kokkos::pow(tmp, static_cast<KK_FLOAT>(-1.5));
  if (tmp > param.c2)
    return param.beta * (static_cast<KK_FLOAT>(-0.5) * Kokkos::pow(tmp, static_cast<KK_FLOAT>(-1.5)) *
                         (static_cast<KK_FLOAT>(1.0) - (static_cast<KK_FLOAT>(1.0) + static_cast<KK_FLOAT>(1.0) / (static_cast<KK_FLOAT>(2.0) * param.powern)) *
                          Kokkos::pow(tmp, -param.powern)));
  if (tmp < param.c4) return static_cast<KK_FLOAT>(0.0);
  if (tmp < param.c3)
    return static_cast<KK_FLOAT>(-0.5) * param.beta * Kokkos::pow(tmp, param.powern - static_cast<KK_FLOAT>(1.0));
  const KK_FLOAT tmp_n = Kokkos::pow(tmp, param.powern);
  return static_cast<KK_FLOAT>(-0.5) * Kokkos::pow(static_cast<KK_FLOAT>(1.0) + tmp_n, -static_cast<KK_FLOAT>(1.0) - (static_cast<KK_FLOAT>(1.0) / (static_cast<KK_FLOAT>(2.0) * param.powern))) * tmp_n / zeta;
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
KK_FLOAT PairExTePKokkos<DeviceType>::ters_gijk_k(const ParamExTePKokkos& param, const KK_FLOAT &costheta) const
{
  const KK_FLOAT ters_c = param.c * param.c;
  const KK_FLOAT ters_d = param.d * param.d;
  const KK_FLOAT hcth = param.h - costheta;
  return param.gamma * (static_cast<KK_FLOAT>(1.0) + ters_c / ters_d - ters_c / (ters_d + hcth * hcth));
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
KK_FLOAT PairExTePKokkos<DeviceType>::ters_gijk_d_k(const ParamExTePKokkos& param, const KK_FLOAT &costheta) const
{
  const KK_FLOAT ters_c = param.c * param.c;
  const KK_FLOAT ters_d = param.d * param.d;
  const KK_FLOAT hcth = param.h - costheta;
  const KK_FLOAT numerator = static_cast<KK_FLOAT>(-2.0) * ters_c * hcth;
  const KK_FLOAT denominator = static_cast<KK_FLOAT>(1.0) / (ters_d + hcth * hcth);
  return param.gamma * numerator * denominator * denominator;
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairExTePKokkos<DeviceType>::repulsive_k(const ParamExTePKokkos& param, const KK_FLOAT &rsq,
                                              KK_FLOAT &fforce, const int &eflag_in, KK_FLOAT &eng) const
{
  const KK_FLOAT r = Kokkos::sqrt(rsq);
  const KK_FLOAT tmp_fc = ters_fc_k(param, r);
  const KK_FLOAT tmp_fc_d = ters_fc_d_k(param, r);
  const KK_FLOAT tmp_exp = Kokkos::exp(-param.lam1 * r);
  fforce = -param.biga * tmp_exp * (tmp_fc_d - tmp_fc * param.lam1) / r;
  if (eflag_in) eng = tmp_fc * param.biga * tmp_exp;
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
KK_FLOAT PairExTePKokkos<DeviceType>::zeta_k(const ParamExTePKokkos& param, const KK_FLOAT &rij, const KK_FLOAT &rik,
                                             const KK_FLOAT *delr1, const KK_FLOAT *delr2) const
{
  const KK_FLOAT costheta = (delr1[0]*delr2[0] + delr1[1]*delr2[1] + delr1[2]*delr2[2]) / (rij * rik);
  const KK_FLOAT x = param.lam3 * (rij - rik);
  const KK_FLOAT arg = (param.powermint == 3) ? (x * x * x) : x;

  KK_FLOAT ex_delr;
  if (arg > static_cast<KK_FLOAT>(69.0776)) ex_delr = static_cast<KK_FLOAT>(1.e30);
  else if (arg < static_cast<KK_FLOAT>(-69.0776)) ex_delr = static_cast<KK_FLOAT>(0.0);
  else ex_delr = Kokkos::exp(arg);

  return ters_fc_k(param, rik) * ters_gijk_k(param, costheta) * ex_delr;
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairExTePKokkos<DeviceType>::force_zeta_k(const ParamExTePKokkos& param, const KK_FLOAT &r, const KK_FLOAT &zeta_ij,
                                               KK_FLOAT &fforce, KK_FLOAT &prefactor, const int &eflag_in, KK_FLOAT &eng) const
{
  const KK_FLOAT fa = ters_fa_k(param, r);
  const KK_FLOAT fa_d = ters_fa_d_k(param, r);
  const KK_FLOAT bij = ters_bij_k(param, zeta_ij);
  fforce = static_cast<KK_FLOAT>(0.5) * bij * fa_d / r;
  prefactor = static_cast<KK_FLOAT>(-0.5) * fa * ters_bij_d_k(param, zeta_ij);
  if (eflag_in) eng = static_cast<KK_FLOAT>(0.5) * bij * fa;
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairExTePKokkos<DeviceType>::attractive_k(const ParamExTePKokkos& param, const KK_FLOAT &prefactor,
                                               const KK_FLOAT &rsq1, const KK_FLOAT &rsq2,
                                               const KK_FLOAT *delr1, const KK_FLOAT *delr2,
                                               KK_FLOAT *fi, KK_FLOAT *fj, KK_FLOAT *fk) const
{
  const KK_FLOAT rij = Kokkos::sqrt(rsq1);
  const KK_FLOAT rijinv = static_cast<KK_FLOAT>(1.0) / rij;
  const KK_FLOAT rij_hat[3] = {delr1[0]*rijinv, delr1[1]*rijinv, delr1[2]*rijinv};

  const KK_FLOAT rik = Kokkos::sqrt(rsq2);
  const KK_FLOAT rikinv = static_cast<KK_FLOAT>(1.0) / rik;
  const KK_FLOAT rik_hat[3] = {delr2[0]*rikinv, delr2[1]*rikinv, delr2[2]*rikinv};

  ters_zetaterm_d_k(prefactor, rij_hat, rij, rik_hat, rik, fi, fj, fk, param);
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairExTePKokkos<DeviceType>::ters_zetaterm_d_k(const KK_FLOAT &prefactor,
                                                    const KK_FLOAT *rij_hat, const KK_FLOAT &rij,
                                                    const KK_FLOAT *rik_hat, const KK_FLOAT &rik,
                                                    KK_FLOAT *dri, KK_FLOAT *drj, KK_FLOAT *drk,
                                                    const ParamExTePKokkos& param) const
{
  const KK_FLOAT fc = ters_fc_k(param, rik);
  const KK_FLOAT dfc = ters_fc_d_k(param, rik);
  const KK_FLOAT d = rij - rik;
  const KK_FLOAT x = param.lam3 * d;
  const KK_FLOAT tmp = (param.powermint == 3) ? (x * x * x) : x;

  KK_FLOAT ex_delr;
  if (tmp > static_cast<KK_FLOAT>(69.0776)) ex_delr = static_cast<KK_FLOAT>(1.e30);
  else if (tmp < static_cast<KK_FLOAT>(-69.0776)) ex_delr = static_cast<KK_FLOAT>(0.0);
  else ex_delr = Kokkos::exp(tmp);

  const KK_FLOAT ex_delr_d = (param.powermint == 3)
      ? (static_cast<KK_FLOAT>(3.0) * param.lam3 * param.lam3 * param.lam3 * d * d * ex_delr)
      : (param.lam3 * ex_delr);

  const KK_FLOAT cos_theta = rij_hat[0]*rik_hat[0] + rij_hat[1]*rik_hat[1] + rij_hat[2]*rik_hat[2];
  const KK_FLOAT gijk = ters_gijk_k(param, cos_theta);
  const KK_FLOAT gijk_d = ters_gijk_d_k(param, cos_theta);

  KK_FLOAT dcosdri[3], dcosdrj[3], dcosdrk[3];
  costheta_d_k(rij_hat, rij, rik_hat, rik, dcosdri, dcosdrj, dcosdrk);

  const KK_FLOAT c1 = -dfc * gijk * ex_delr;
  const KK_FLOAT c2 = fc * gijk_d * ex_delr;
  const KK_FLOAT c3 = fc * gijk * ex_delr_d;

  for (int m = 0; m < 3; m++) {
    dri[m] = prefactor * (c1 * rik_hat[m] + c2 * dcosdri[m] + c3 * (rik_hat[m] - rij_hat[m]));
    drj[m] = prefactor * (c2 * dcosdrj[m] + c3 * rij_hat[m]);
    drk[m] = prefactor * (-c1 * rik_hat[m] + c2 * dcosdrk[m] - c3 * rik_hat[m]);
  }
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairExTePKokkos<DeviceType>::costheta_d_k(const KK_FLOAT *rij_hat, const KK_FLOAT &rij,
                                               const KK_FLOAT *rik_hat, const KK_FLOAT &rik,
                                               KK_FLOAT *dri, KK_FLOAT *drj, KK_FLOAT *drk) const
{
  const KK_FLOAT cos_theta = rij_hat[0]*rik_hat[0] + rij_hat[1]*rik_hat[1] + rij_hat[2]*rik_hat[2];
  const KK_FLOAT inv_rij = static_cast<KK_FLOAT>(1.0) / rij;
  const KK_FLOAT inv_rik = static_cast<KK_FLOAT>(1.0) / rik;
  for (int m = 0; m < 3; m++) {
    drj[m] = (rik_hat[m] - cos_theta * rij_hat[m]) * inv_rij;
    drk[m] = (rij_hat[m] - cos_theta * rik_hat[m]) * inv_rik;
    dri[m] = -(drj[m] + drk[m]);
  }
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
KK_FLOAT PairExTePKokkos<DeviceType>::envelop_function_k(const KK_FLOAT &x, const KK_FLOAT &y, KK_FLOAT &func_der) const
{
  KK_FLOAT fx, fy, fxy, dfx, dfxydx;
  fxy = static_cast<KK_FLOAT>(1.0);
  dfxydx = static_cast<KK_FLOAT>(0.0);

  if (x <= static_cast<KK_FLOAT>(3.0)) {
    fx = static_cast<KK_FLOAT>(1.0);
    dfx = static_cast<KK_FLOAT>(0.0);
    if (x < static_cast<KK_FLOAT>(1.0) && y < static_cast<KK_FLOAT>(1.0)) {
      const KK_FLOAT gx = static_cast<KK_FLOAT>(1.0) - x;
      const KK_FLOAT gy = static_cast<KK_FLOAT>(1.0) - y;
      const KK_FLOAT gxsq = gx * gx;
      const KK_FLOAT gysq = gy * gy;
      fxy = static_cast<KK_FLOAT>(1.0) - gxsq * gysq;
      dfxydx = static_cast<KK_FLOAT>(2.0) * gx * gysq;
    }
  } else if (x < static_cast<KK_FLOAT>(4.0)) {
    const KK_FLOAT del = static_cast<KK_FLOAT>(4.0) - x;
    const KK_FLOAT delsq = del * del;
    fx = (static_cast<KK_FLOAT>(3.0) - static_cast<KK_FLOAT>(2.0) * del) * delsq;
    dfx = static_cast<KK_FLOAT>(-6.0) * del * (static_cast<KK_FLOAT>(1.0) - del);
  } else {
    fx = static_cast<KK_FLOAT>(0.0);
    dfx = static_cast<KK_FLOAT>(0.0);
  }

  if (y <= static_cast<KK_FLOAT>(3.0)) {
    fy = static_cast<KK_FLOAT>(1.0);
  } else if (y < static_cast<KK_FLOAT>(4.0)) {
    const KK_FLOAT del = static_cast<KK_FLOAT>(4.0) - y;
    const KK_FLOAT delsq = del * del;
    fy = (static_cast<KK_FLOAT>(3.0) - static_cast<KK_FLOAT>(2.0) * del) * delsq;
  } else {
    fy = static_cast<KK_FLOAT>(0.0);
  }

  func_der = dfxydx * fx * fy + fxy * dfx * fy;
  return fxy * fx * fy;
}

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
KK_FLOAT PairExTePKokkos<DeviceType>::F_corr_k(const int &iel, const int &jel, const KK_FLOAT &Ndij, const KK_FLOAT &Ndji,
                                               KK_FLOAT &dFN_x, KK_FLOAT &dFN_y) const
{
  const int Ndij_int = static_cast<int>(Kokkos::floor(Ndij));
  const int Ndji_int = static_cast<int>(Kokkos::floor(Ndji));
  KK_FLOAT F = static_cast<KK_FLOAT>(0.0);
  KK_FLOAT dF_dx = static_cast<KK_FLOAT>(0.0);
  KK_FLOAT dF_dy = static_cast<KK_FLOAT>(0.0);

  if (Ndij_int >= 0 && Ndij_int < 4 && Ndji_int >= 0 && Ndji_int < 4) {
    const KK_FLOAT x = Ndij - static_cast<KK_FLOAT>(Ndij_int);
    const KK_FLOAT y = Ndji - static_cast<KK_FLOAT>(Ndji_int);
    const KK_FLOAT omx = static_cast<KK_FLOAT>(1.0) - x;
    const KK_FLOAT omy = static_cast<KK_FLOAT>(1.0) - y;
    const FCorrParamKokkos &fp = d_F_corr_param(iel, jel, Ndij_int, Ndji_int);

    KK_FLOAT l = omy * omx;
    KK_FLOAT r = static_cast<KK_FLOAT>(fp.f_00) + x*x*static_cast<KK_FLOAT>(fp.f_x_10) + y*y*static_cast<KK_FLOAT>(fp.f_y_01);
    F += l * r;
    dF_dx += -omy * r + l * static_cast<KK_FLOAT>(2.0) * x * static_cast<KK_FLOAT>(fp.f_x_10);
    dF_dy += -omx * r + l * static_cast<KK_FLOAT>(2.0) * y * static_cast<KK_FLOAT>(fp.f_y_01);

    l = omy * x;
    r = static_cast<KK_FLOAT>(fp.f_10) + omx*omx*static_cast<KK_FLOAT>(fp.f_x_00) + y*y*static_cast<KK_FLOAT>(fp.f_y_11);
    F += l * r;
    dF_dx += omy * r - l * static_cast<KK_FLOAT>(2.0) * omx * static_cast<KK_FLOAT>(fp.f_x_00);
    dF_dy += -x * r + l * static_cast<KK_FLOAT>(2.0) * y * static_cast<KK_FLOAT>(fp.f_y_11);

    l = y * omx;
    r = static_cast<KK_FLOAT>(fp.f_01) + x*x*static_cast<KK_FLOAT>(fp.f_x_11) + omy*omy*static_cast<KK_FLOAT>(fp.f_y_00);
    F += l * r;
    dF_dx += -y * r + l * static_cast<KK_FLOAT>(2.0) * x * static_cast<KK_FLOAT>(fp.f_x_11);
    dF_dy += omx * r - l * static_cast<KK_FLOAT>(2.0) * omy * static_cast<KK_FLOAT>(fp.f_y_00);

    l = y * x;
    r = static_cast<KK_FLOAT>(fp.f_11) + omx*omx*static_cast<KK_FLOAT>(fp.f_x_01) + omy*omy*static_cast<KK_FLOAT>(fp.f_y_10);
    F += l * r;
    dF_dx += y * r - l * static_cast<KK_FLOAT>(2.0) * omx * static_cast<KK_FLOAT>(fp.f_x_01);
    dF_dy += x * r - l * static_cast<KK_FLOAT>(2.0) * omy * static_cast<KK_FLOAT>(fp.f_y_10);
  }

  dFN_x = dF_dx;
  dFN_y = dF_dy;
  return F;
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
template<int NEIGHFLAG>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairExTePKokkos<DeviceType>::ev_tally(EV_FLOAT &ev, const int &i, const int &j,
      const KK_FLOAT &epair, const KK_FLOAT &fpair, const KK_FLOAT &delx,
                const KK_FLOAT &dely, const KK_FLOAT &delz) const
{
  auto v_eatom = ScatterViewHelper<NeedDup_v<NEIGHFLAG,DeviceType>,decltype(dup_eatom),decltype(ndup_eatom)>::get(dup_eatom,ndup_eatom);
  auto a_eatom = v_eatom.template access<AtomicDup_v<NEIGHFLAG,DeviceType>>();

  auto v_vatom = ScatterViewHelper<NeedDup_v<NEIGHFLAG,DeviceType>,decltype(dup_vatom),decltype(ndup_vatom)>::get(dup_vatom,ndup_vatom);
  auto a_vatom = v_vatom.template access<AtomicDup_v<NEIGHFLAG,DeviceType>>();

  if (eflag_atom) {
    const KK_ACC_FLOAT epairhalf = static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * epair);
    a_eatom[i] += epairhalf;
    a_eatom[j] += epairhalf;
  }

  if (vflag_either) {
    const KK_FLOAT v0 = delx*delx*fpair;
    const KK_FLOAT v1 = dely*dely*fpair;
    const KK_FLOAT v2 = delz*delz*fpair;
    const KK_FLOAT v3 = delx*dely*fpair;
    const KK_FLOAT v4 = delx*delz*fpair;
    const KK_FLOAT v5 = dely*delz*fpair;

    if (vflag_global) {
      ev.v[0] += static_cast<KK_ACC_FLOAT>(v0);
      ev.v[1] += static_cast<KK_ACC_FLOAT>(v1);
      ev.v[2] += static_cast<KK_ACC_FLOAT>(v2);
      ev.v[3] += static_cast<KK_ACC_FLOAT>(v3);
      ev.v[4] += static_cast<KK_ACC_FLOAT>(v4);
      ev.v[5] += static_cast<KK_ACC_FLOAT>(v5);
    }

    if (vflag_atom) {
      a_vatom(i,0) += static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * v0);
      a_vatom(i,1) += static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * v1);
      a_vatom(i,2) += static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * v2);
      a_vatom(i,3) += static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * v3);
      a_vatom(i,4) += static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * v4);
      a_vatom(i,5) += static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * v5);

      a_vatom(j,0) += static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * v0);
      a_vatom(j,1) += static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * v1);
      a_vatom(j,2) += static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * v2);
      a_vatom(j,3) += static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * v3);
      a_vatom(j,4) += static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * v4);
      a_vatom(j,5) += static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * v5);
    }
  }
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
template<int NEIGHFLAG>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairExTePKokkos<DeviceType>::v_tally3(EV_FLOAT &ev,
        const int &i, const int &j, const int &k,
        KK_ACC_FLOAT *fj, KK_ACC_FLOAT *fk, KK_FLOAT *drij, KK_FLOAT *drik) const
{
  auto v_vatom = ScatterViewHelper<NeedDup_v<NEIGHFLAG,DeviceType>,decltype(dup_vatom),decltype(ndup_vatom)>::get(dup_vatom,ndup_vatom);
  auto a_vatom = v_vatom.template access<AtomicDup_v<NEIGHFLAG,DeviceType>>();

  KK_ACC_FLOAT v[6];
  v[0] = (static_cast<KK_ACC_FLOAT>(drij[0])*fj[0] + static_cast<KK_ACC_FLOAT>(drik[0])*fk[0]);
  v[1] = (static_cast<KK_ACC_FLOAT>(drij[1])*fj[1] + static_cast<KK_ACC_FLOAT>(drik[1])*fk[1]);
  v[2] = (static_cast<KK_ACC_FLOAT>(drij[2])*fj[2] + static_cast<KK_ACC_FLOAT>(drik[2])*fk[2]);
  v[3] = (static_cast<KK_ACC_FLOAT>(drij[0])*fj[1] + static_cast<KK_ACC_FLOAT>(drik[0])*fk[1]);
  v[4] = (static_cast<KK_ACC_FLOAT>(drij[0])*fj[2] + static_cast<KK_ACC_FLOAT>(drik[0])*fk[2]);
  v[5] = (static_cast<KK_ACC_FLOAT>(drij[1])*fj[2] + static_cast<KK_ACC_FLOAT>(drik[1])*fk[2]);

  if (vflag_global) {
    for (int n = 0; n < 6; n++)
      ev.v[n] += v[n];
  }

  if (vflag_atom) {
    for (int n = 0; n < 6; n++)
      v[n] *= static_cast<KK_ACC_FLOAT>(THIRD);

    for (int n = 0; n < 6; n++) {
      a_vatom(i,n) += v[n];
      a_vatom(j,n) += v[n];
      a_vatom(k,n) += v[n];
    }
  }
}

/* ---------------------------------------------------------------------- */

namespace LAMMPS_NS {
template class PairExTePKokkos<LMPDeviceType>;
#ifdef LMP_KOKKOS_GPU
template class PairExTePKokkos<LMPHostType>;
#endif
}
