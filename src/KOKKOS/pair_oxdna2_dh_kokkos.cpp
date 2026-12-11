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

#include "pair_oxdna2_dh_kokkos.h"

#include "atom_kokkos.h"
#include "atom_masks.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "kokkos.h"
#include "math_const.h"
#include "memory_kokkos.h"
#include "modify.h"
#include "neigh_list_kokkos.h"
#include "neigh_request.h"
#include "neighbor.h"

#include "fix_oxdna_lrf_kokkos.h"
#include "mf_oxdna_kokkos.h"

using namespace LAMMPS_NS;
using namespace MFOxdnaKokkos;
using MathConst::MY_PI;

/* ---------------------------------------------------------------------- */

template<class DeviceType>
PairOxdna2DhKokkos<DeviceType>::PairOxdna2DhKokkos(LAMMPS *lmp) : PairOxdna2Dh(lmp)
{
  kokkosable = 1;
  atomKK = (AtomKokkos *) atom;
  execution_space = ExecutionSpaceFromDevice<DeviceType>::space;
  // Internal FixOxdnaLRFKokkos already syncs all read masks that do not
  // change between pair/bond styles.
  datamask_read = F_MASK | TORQUE_MASK | ENERGY_MASK | VIRIAL_MASK;
  datamask_modify = F_MASK | TORQUE_MASK | ENERGY_MASK | VIRIAL_MASK;

  oxdnaflag = EnabledOXDNAFlag::OXDNA2;
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
PairOxdna2DhKokkos<DeviceType>::~PairOxdna2DhKokkos()
{
  if (copymode) return;

  if (allocated) {
    memoryKK->destroy_kokkos(k_eatom,eatom);
    memoryKK->destroy_kokkos(k_vatom,vatom);
  }
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairOxdna2DhKokkos<DeviceType>::compute(int eflag_in, int vflag_in)
{
  eflag = eflag_in;
  vflag = vflag_in;

  if (neighflag == FULL) no_virial_fdotr_compute = 1;

  ev_init(eflag,vflag,0);

  // reallocate per-atom arrays if necessary

  if (eflag_atom) {
    memoryKK->destroy_kokkos(k_eatom,eatom);
    memoryKK->create_kokkos(k_eatom,eatom,maxeatom,"pair:eatom");
    d_eatom = k_eatom.template view<DeviceType>();
  }
  if (vflag_atom) {
    memoryKK->destroy_kokkos(k_vatom,vatom);
    memoryKK->create_kokkos(k_vatom,vatom,maxvatom,"pair:vatom");
    d_vatom = k_vatom.template view<DeviceType>();
  }

  atomKK->sync(execution_space,datamask_read);

  if (eflag || vflag) atomKK->modified(execution_space,datamask_modify);
  else atomKK->modified(execution_space,F_MASK | TORQUE_MASK);

  x = fix_oxdna_lrfKK->packed_x();
  xn_type = fix_oxdna_lrfKK->packed_type();
  xn_qeff = fix_oxdna_lrfKK->packed_qeff();
  xn = fix_oxdna_lrfKK->packed();
  f = atomKK->k_f.template view<DeviceType>();
  torque = atomKK->k_torque.template view<DeviceType>();
  type = atomKK->k_type.template view<DeviceType>();
  qeff = atomKK->k_qeff.template view<DeviceType>();

  nlocal = atom->nlocal;
  newton_pair = force->newton_pair;
  special_lj[0] = force->special_lj[0];
  special_lj[1] = force->special_lj[1];
  special_lj[2] = force->special_lj[2];
  special_lj[3] = force->special_lj[3];

  // get the neighbor list and neighbors used in operator()

  NeighListKokkos<DeviceType>* k_list = static_cast<NeighListKokkos<DeviceType>*>(list);
  d_neighbors = k_list->d_neighbors;
  anum = list->inum;
  d_alist = k_list->d_ilist;
  d_numneigh = k_list->d_numneigh;

  // split the neighbors of an atom over several threads on GPUs when there
  // are too few atoms to fill a quarter of the device
  // (only with atomic updates of atom a, i.e. a half list with HALFTHREAD)
  nsplit = 1;
  if ((execution_space != HostKK) && (neighflag == HALFTHREAD || neighflag == FULL)) {
    const int target = DeviceType().concurrency() / 4;
    while ((nsplit < 4) && (anum * nsplit < target)) nsplit *= 2;
  }

  int need_dup = lmp->kokkos->need_dup<DeviceType>();
  if (need_dup) {
    dup_f = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, \
    Kokkos::Experimental::ScatterDuplicated>(f);
    dup_torque = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, \
    Kokkos::Experimental::ScatterDuplicated>(torque);
  } else {
    ndup_f = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, \
    Kokkos::Experimental::ScatterNonDuplicated>(f);
    ndup_torque = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, \
    Kokkos::Experimental::ScatterNonDuplicated>(torque);
  }
  if (eflag_atom) {
    if (need_dup)
      dup_eatom = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum,
        Kokkos::Experimental::ScatterDuplicated>(d_eatom);
    else
      ndup_eatom = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum,
        Kokkos::Experimental::ScatterNonDuplicated>(d_eatom);
  }
  if (vflag_atom) {
    if (need_dup)
      dup_vatom = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum,
        Kokkos::Experimental::ScatterDuplicated>(d_vatom);
    else
      ndup_vatom = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum,
        Kokkos::Experimental::ScatterNonDuplicated>(d_vatom);
  }

  copymode = 1;

  // d_n(x/y/z)_xtrct = extracted local unit vectors in lab frame from fix_oxdna_lrf_kokkos.
  d_nx_xtrct = fix_oxdna_lrfKK->packed_nx();
  d_ny_xtrct = fix_oxdna_lrfKK->packed_ny();
  d_nz_xtrct = fix_oxdna_lrfKK->packed_nz();

  // loop over neighbors of my atoms for compute functors

  EV_FLOAT ev;

  if (evflag) {
    if (neighflag == HALF) {
      if (newton_pair) {
        if (oxdnaflag==OXDNA2) {
          Kokkos::parallel_reduce(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXDNA2,HALF,1,1> >(0,anum*nsplit),*this,ev);
        } else {
          Kokkos::parallel_reduce(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXRNA2,HALF,1,1> >(0,anum*nsplit),*this,ev);
        }
      } else {
        if (oxdnaflag==OXDNA2) {
          Kokkos::parallel_reduce(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXDNA2,HALF,0,1> >(0,anum*nsplit),*this,ev);
        } else {
          Kokkos::parallel_reduce(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXRNA2,HALF,0,1> >(0,anum*nsplit),*this,ev);
        }
      }
    } else if (neighflag == HALFTHREAD) {
      if (newton_pair) {
        if (oxdnaflag==OXDNA2) {
          Kokkos::parallel_reduce(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXDNA2,HALFTHREAD,1,1> >(0,anum*nsplit),*this,ev);
        } else {
          Kokkos::parallel_reduce(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXRNA2,HALFTHREAD,1,1> >(0,anum*nsplit),*this,ev);
        }
      } else {
        if (oxdnaflag==OXDNA2) {
          Kokkos::parallel_reduce(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXDNA2,HALFTHREAD,0,1> >(0,anum*nsplit),*this,ev);
        } else {
          Kokkos::parallel_reduce(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXRNA2,HALFTHREAD,0,1> >(0,anum*nsplit),*this,ev);
        }
      }
    } else if (neighflag == FULL) {
      if (newton_pair) {
        if (oxdnaflag==OXDNA2) {
          Kokkos::parallel_reduce(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXDNA2,FULL,1,1> >(0,anum*nsplit),*this,ev);
        } else {
          Kokkos::parallel_reduce(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXRNA2,FULL,1,1> >(0,anum*nsplit),*this,ev);
        }
      } else {
        if (oxdnaflag==OXDNA2) {
          Kokkos::parallel_reduce(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXDNA2,FULL,0,1> >(0,anum*nsplit),*this,ev);
        } else {
          Kokkos::parallel_reduce(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXRNA2,FULL,0,1> >(0,anum*nsplit),*this,ev);
        }
      }
    }
  } else {
    if (neighflag == HALF) {
      if (newton_pair) {
        if (oxdnaflag==OXDNA2) {
          Kokkos::parallel_for(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXDNA2,HALF,1,0> >(0,anum*nsplit),*this);
        } else {
          Kokkos::parallel_for(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXRNA2,HALF,1,0> >(0,anum*nsplit),*this);
        }
      } else {
        if (oxdnaflag==OXDNA2) {
          Kokkos::parallel_for(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXDNA2,HALF,0,0> >(0,anum*nsplit),*this);
        } else {
          Kokkos::parallel_for(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXRNA2,HALF,0,0> >(0,anum*nsplit),*this);
        }
      }
    } else if (neighflag == HALFTHREAD) {
      if (newton_pair) {
        if (oxdnaflag==OXDNA2) {
          Kokkos::parallel_for(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXDNA2,HALFTHREAD,1,0> >(0,anum*nsplit),*this);
        } else {
          Kokkos::parallel_for(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXRNA2,HALFTHREAD,1,0> >(0,anum*nsplit),*this);
        }
      } else {
        if (oxdnaflag==OXDNA2) {
          Kokkos::parallel_for(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXDNA2,HALFTHREAD,0,0> >(0,anum*nsplit),*this);
        } else {
          Kokkos::parallel_for(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXRNA2,HALFTHREAD,0,0> >(0,anum*nsplit),*this);
        }
      }
    } else if (neighflag == FULL) {
      if (newton_pair) {
        if (oxdnaflag==OXDNA2) {
          Kokkos::parallel_for(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXDNA2,FULL,1,0> >(0,anum*nsplit),*this);
        } else {
          Kokkos::parallel_for(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXRNA2,FULL,1,0> >(0,anum*nsplit),*this);
        }
      } else {
        if (oxdnaflag==OXDNA2) {
          Kokkos::parallel_for(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXDNA2,FULL,0,0> >(0,anum*nsplit),*this);
        } else {
          Kokkos::parallel_for(OxdnaRangePolicy<DeviceType, TagPairOxdna2DhCompute<OXRNA2,FULL,0,0> >(0,anum*nsplit),*this);
        }
      }
    }
  }

  if (need_dup) {
    Kokkos::Experimental::contribute(f, dup_f);
    Kokkos::Experimental::contribute(torque, dup_torque);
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

  if (vflag_fdotr) pair_virial_fdotr_compute(this, typename AT::t_kkfloat_1d_3_lr(atomKK->k_x.template view<DeviceType>()));

  if (eflag_atom) {
    if (need_dup)
      Kokkos::Experimental::contribute(d_eatom, dup_eatom);
    k_eatom.template modify<DeviceType>();
    k_eatom.sync_host();
  }

  if (vflag_atom) {
    if (need_dup)
      Kokkos::Experimental::contribute(d_vatom, dup_vatom);
    k_vatom.template modify<DeviceType>();
    k_vatom.sync_host();
  }

  copymode = 0;

  // free duplicated memory
  if (need_dup) {
    dup_f        = decltype(dup_f)();
    dup_torque   = decltype(dup_torque)();
    dup_eatom    = decltype(dup_eatom)();
    dup_vatom    = decltype(dup_vatom)();
  }
}

template<class DeviceType>
template<int OXDNAFLAG, int NEIGHFLAG, int NEWTON_PAIR, int EVFLAG>
KOKKOS_INLINE_FUNCTION
void PairOxdna2DhKokkos<DeviceType>::operator()(TagPairOxdna2DhCompute<OXDNAFLAG,NEIGHFLAG,NEWTON_PAIR,EVFLAG>, \
  const int &ia, EV_FLOAT &ev) const
{
  // f and torque array are duplicated for OpenMP, atomic for GPU, and neither for Serial

  auto v_f = ScatterViewHelper<NeedDup_v<NEIGHFLAG,DeviceType>,decltype(dup_f),decltype(ndup_f)>::get(dup_f,ndup_f);
  auto a_f = v_f.template access<AtomicDup_v<NEIGHFLAG,DeviceType>>();
  auto v_torque = ScatterViewHelper<NeedDup_v<NEIGHFLAG,DeviceType>,\
    decltype(dup_torque),decltype(ndup_torque)>::get(dup_torque,ndup_torque);
  auto a_torque = v_torque.template access<AtomicDup_v<NEIGHFLAG,DeviceType>>();

  // with nsplit > 1, the neighbors of an atom are shared by nsplit
  // consecutive work items (see compute())
  const int a = d_alist(ia / nsplit);
  const int ib0 = ia % nsplit;
  const int atype = type(a);
  KK_FLOAT ra_cs0, ra_cs1, ra_cs2;
  KK_FLOAT rtmp_s0, rtmp_s1, rtmp_s2;

  // vector COM-backbone site a
  if constexpr (OXDNAFLAG==OXDNA2) {
    constexpr KK_FLOAT d_cs_x = static_cast<KK_FLOAT>(-0.34);
    constexpr KK_FLOAT d_cs_y = static_cast<KK_FLOAT>(+0.3408);
    ra_cs0 = Kokkos::fma(d_cs_x, d_nx_xtrct(a,0), d_cs_y*d_ny_xtrct(a,0));
    ra_cs1 = Kokkos::fma(d_cs_x, d_nx_xtrct(a,1), d_cs_y*d_ny_xtrct(a,1));
    ra_cs2 = Kokkos::fma(d_cs_x, d_nx_xtrct(a,2), d_cs_y*d_ny_xtrct(a,2));
  } else {
    // OXRNA2
    constexpr KK_FLOAT d_cs_x = static_cast<KK_FLOAT>(-0.4);
    constexpr KK_FLOAT d_cs_z = static_cast<KK_FLOAT>(+0.2);
    ra_cs0 = Kokkos::fma(d_cs_x, d_nx_xtrct(a,0), d_cs_z*d_nz_xtrct(a,0));
    ra_cs1 = Kokkos::fma(d_cs_x, d_nx_xtrct(a,1), d_cs_z*d_nz_xtrct(a,1));
    ra_cs2 = Kokkos::fma(d_cs_x, d_nx_xtrct(a,2), d_cs_z*d_nz_xtrct(a,2));
  }

  rtmp_s0 = x(a,0) + ra_cs0;
  rtmp_s1 = x(a,1) + ra_cs1;
  rtmp_s2 = x(a,2) + ra_cs2;

  KK_ACC_FLOAT ftmp_a0 = 0.0;
  KK_ACC_FLOAT ftmp_a1 = 0.0;
  KK_ACC_FLOAT ftmp_a2 = 0.0;
  KK_ACC_FLOAT ttmp_a0 = 0.0;
  KK_ACC_FLOAT ttmp_a1 = 0.0;
  KK_ACC_FLOAT ttmp_a2 = 0.0;

  const KK_FLOAT qeff_a = qeff(a);

  const int bnum = d_numneigh(a);

  for (int ib = ib0; ib < bnum; ib += nsplit) {

    int b = d_neighbors(a,ib);
    const KK_FLOAT factor_lj = static_cast<KK_FLOAT>(special_lj[sbmask(b)]);
    if (factor_lj == static_cast<KK_FLOAT>(0.0)) continue;
    b &= NEIGHMASK;
    // all data of b from its packed record, with 16-byte vector loads
    OxdnaRow rowb;
    oxdna_load_row<16>(xn, b, rowb);
    const int btype = static_cast<int>(rowb.v[3]);

    KK_FLOAT rb_cs0, rb_cs1, rb_cs2;
    if constexpr (OXDNAFLAG==OXDNA2) {
      constexpr KK_FLOAT d_cs_x = static_cast<KK_FLOAT>(-0.34);
      constexpr KK_FLOAT d_cs_y = static_cast<KK_FLOAT>(+0.3408);
      rb_cs0 = Kokkos::fma(d_cs_x, rowb.v[4], d_cs_y*rowb.v[7]);
      rb_cs1 = Kokkos::fma(d_cs_x, rowb.v[5], d_cs_y*rowb.v[8]);
      rb_cs2 = Kokkos::fma(d_cs_x, rowb.v[6], d_cs_y*rowb.v[9]);
    } else {
      constexpr KK_FLOAT d_cs_x = static_cast<KK_FLOAT>(-0.4);
      constexpr KK_FLOAT d_cs_z = static_cast<KK_FLOAT>(+0.2);
      rb_cs0 = Kokkos::fma(d_cs_x, rowb.v[4], d_cs_z*rowb.v[10]);
      rb_cs1 = Kokkos::fma(d_cs_x, rowb.v[5], d_cs_z*rowb.v[11]);
      rb_cs2 = Kokkos::fma(d_cs_x, rowb.v[6], d_cs_z*rowb.v[12]);
    }

    const KK_FLOAT delx = rtmp_s0 - rowb.v[0] - rb_cs0;
    const KK_FLOAT dely = rtmp_s1 - rowb.v[1] - rb_cs1;
    const KK_FLOAT delz = rtmp_s2 - rowb.v[2] - rb_cs2;
    const KK_FLOAT rsq = Kokkos::fma(delz, delz, Kokkos::fma(dely, dely, delx * delx));

    const ParamsOxdnaDh p = d_params_dh(atype, btype);
    if (rsq > p.cutsq_dh_c) continue; // Note the switch of sign, > vs <=, due to using continue

    const KK_FLOAT qeff_b = rowb.v[13];
    const KK_FLOAT qeff_dh_pf = p.qeff_dh_pf;
    const KK_FLOAT kappa = p.kappa_dh;
    const KK_FLOAT b_dh = p.b_dh;
    const KK_FLOAT cut_dh_ast = p.cut_dh_ast;
    const KK_FLOAT cut_dh_c = p.cut_dh_c;

    const KK_FLOAT rinv = static_cast<KK_FLOAT>(Kokkos::rsqrt(rsq));
    const KK_FLOAT r = rsq * rinv;
    KK_FLOAT fpair;
    KK_FLOAT evdwl_loc = 0.0;

    if (r <= cut_dh_ast) {
      const KK_FLOAT expterm = Kokkos::exp(-kappa * r);
      fpair = qeff_a * qeff_b * qeff_dh_pf * expterm * (kappa + rinv) * rinv * rinv;

      if constexpr (EVFLAG) {
        evdwl_loc = qeff_a * qeff_b * qeff_dh_pf * expterm * rinv;
      }

    } else {
      const KK_FLOAT delrcut = cut_dh_c - r;
      fpair = static_cast<KK_FLOAT>(2.0) * qeff_a * qeff_b * b_dh * delrcut * rinv;

      if constexpr (EVFLAG) {
        evdwl_loc = qeff_a * qeff_b * b_dh * delrcut * delrcut; // double negative, so safe to keep delrcut as is
      }
    }

    fpair *= factor_lj;
    if constexpr (EVFLAG) {
      evdwl_loc *= factor_lj;
    }

    const KK_ACC_FLOAT delf0 = static_cast<KK_ACC_FLOAT>(delx * fpair);
    const KK_ACC_FLOAT delf1 = static_cast<KK_ACC_FLOAT>(dely * fpair);
    const KK_ACC_FLOAT delf2 = static_cast<KK_ACC_FLOAT>(delz * fpair);

    // apply force and torque to each of 2 atoms
    ftmp_a0 += delf0;
    ftmp_a1 += delf1;
    ftmp_a2 += delf2;
    const KK_ACC_FLOAT delta0 = static_cast<KK_ACC_FLOAT>(Kokkos::fma(static_cast<KK_ACC_FLOAT>(ra_cs1), delf2, -static_cast<KK_ACC_FLOAT>(ra_cs2)*delf1));
    const KK_ACC_FLOAT delta1 = static_cast<KK_ACC_FLOAT>(Kokkos::fma(static_cast<KK_ACC_FLOAT>(ra_cs2), delf0, -static_cast<KK_ACC_FLOAT>(ra_cs0)*delf2));
    const KK_ACC_FLOAT delta2 = static_cast<KK_ACC_FLOAT>(Kokkos::fma(static_cast<KK_ACC_FLOAT>(ra_cs0), delf1, -static_cast<KK_ACC_FLOAT>(ra_cs1)*delf0));
    ttmp_a0 += delta0;
    ttmp_a1 += delta1;
    ttmp_a2 += delta2;
    if ((NEIGHFLAG==HALF || NEIGHFLAG==HALFTHREAD) && (NEWTON_PAIR || b < nlocal)) {
      a_f(b,0) -= delf0;
      a_f(b,1) -= delf1;
      a_f(b,2) -= delf2;
      const KK_ACC_FLOAT deltb0 = static_cast<KK_ACC_FLOAT>(Kokkos::fma(static_cast<KK_ACC_FLOAT>(rb_cs1), delf2, -static_cast<KK_ACC_FLOAT>(rb_cs2)*delf1));
      const KK_ACC_FLOAT deltb1 = static_cast<KK_ACC_FLOAT>(Kokkos::fma(static_cast<KK_ACC_FLOAT>(rb_cs2), delf0, -static_cast<KK_ACC_FLOAT>(rb_cs0)*delf2));
      const KK_ACC_FLOAT deltb2 = static_cast<KK_ACC_FLOAT>(Kokkos::fma(static_cast<KK_ACC_FLOAT>(rb_cs0), delf1, -static_cast<KK_ACC_FLOAT>(rb_cs1)*delf0));
      a_torque(b,0) -= deltb0;
      a_torque(b,1) -= deltb1;
      a_torque(b,2) -= deltb2;
    }

    // increment energy and virial
    // NOTE: The virial is calculated on the 'molecular' basis.
    // (see G. Ciccotti and J.P. Ryckaert, Comp. Phys. Rep. 4, 345-392 (1986))

    if constexpr (EVFLAG) {
      ev.evdwl += static_cast<KK_ACC_FLOAT>((((NEIGHFLAG==HALF || NEIGHFLAG==HALFTHREAD)&&(NEWTON_PAIR||(b<nlocal)))?static_cast<KK_FLOAT>(1.0):static_cast<KK_FLOAT>(0.5))*evdwl_loc);

      if (vflag_either || eflag_atom) {
        this->template ev_tally_xyz<NEIGHFLAG,NEWTON_PAIR>(ev,a,b,evdwl_loc,\
        delf0,delf1,delf2,x(a,0)-x(b,0), x(a,1)-x(b,1), x(a,2)-x(b,2));
      }
    }
  }
  if ((NEIGHFLAG == FULL) && (nsplit > 1)) {
    // the nsplit work items of atom a all update it
    Kokkos::atomic_add(&f(a,0), ftmp_a0);
    Kokkos::atomic_add(&f(a,1), ftmp_a1);
    Kokkos::atomic_add(&f(a,2), ftmp_a2);
    Kokkos::atomic_add(&torque(a,0), ttmp_a0);
    Kokkos::atomic_add(&torque(a,1), ttmp_a1);
    Kokkos::atomic_add(&torque(a,2), ttmp_a2);
  } else {
    a_f(a,0) += ftmp_a0;
    a_f(a,1) += ftmp_a1;
    a_f(a,2) += ftmp_a2;
    a_torque(a,0) += ttmp_a0;
    a_torque(a,1) += ttmp_a1;
    a_torque(a,2) += ttmp_a2;
  }
}

template<class DeviceType>
template<int OXDNAFLAG, int NEIGHFLAG, int NEWTON_PAIR, int EVFLAG>
KOKKOS_INLINE_FUNCTION
void PairOxdna2DhKokkos<DeviceType>::operator()(TagPairOxdna2DhCompute<OXDNAFLAG,NEIGHFLAG,NEWTON_PAIR,EVFLAG>, \
  const int &ia) const
{
  EV_FLOAT ev;
  this->template operator()<OXDNAFLAG,NEIGHFLAG,NEWTON_PAIR,EVFLAG>\
  (TagPairOxdna2DhCompute<OXDNAFLAG,NEIGHFLAG,NEWTON_PAIR,EVFLAG>(),ia,ev);
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairOxdna2DhKokkos<DeviceType>::allocate()
{
  PairOxdna2Dh::allocate();

  int n = atom->ntypes;

  k_params_dh = decltype(k_params_dh)("PairOxdna2DhKokkos:params_dh", n+1, n+1);
  d_params_dh = k_params_dh.template view<DeviceType>();

}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairOxdna2DhKokkos<DeviceType>::settings(int narg, char **/*arg*/)
{
  if (narg != 0) error->all(FLERR, "The oxDNA and oxRNA pair styles do not take any arguments");

}

/* ----------------------------------------------------------------------
   the parent coeff() sets the effective charges of the local atoms on the host
------------------------------------------------------------------------- */

template<class DeviceType>
void PairOxdna2DhKokkos<DeviceType>::coeff(int narg, char **arg)
{
  atomKK->sync(Host, CG_DNA_MASK);
  PairOxdna2Dh::coeff(narg, arg);
  atomKK->modified(Host, CG_DNA_MASK);
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairOxdna2DhKokkos<DeviceType>::init_style()
{
  // the internal helper fixes are always created for the default KOKKOS variant,
  // so /kk/host styles cannot work with them when LAMMPS is compiled for a GPU

  if (std::is_same_v<DeviceType, LMPHostType> && !std::is_same_v<DeviceType, LMPDeviceType>)
    error->all(FLERR, "The /kk/host variants of the CG-DNA styles are not supported "
               "when LAMMPS is compiled for a GPU");

  neighbor->add_request(this);
  neighflag = lmp->kokkos->neighflag;

  // in dilute systems the neighbors of a nucleotide are mostly in its own
  // strand, and on GPUs a full neighbor list, which needs no atomic updates of
  // the neighbors, is faster than a half list with them.  in dense systems the
  // full list doubles a long list and is slower.  use the full list when there
  // would be less than one neighbor at the mean number density (H100: dilute
  // oligomer solution 0.18, DNA origami brick 1.6).  this choice only affects
  // the performance, not the results.

  if ((execution_space != HostKK) && (neighflag == HALFTHREAD) && (domain->dimension == 3)) {
    double cut = 0.0;
    for (int i = 1; i <= atom->ntypes; i++)
      for (int j = i; j <= atom->ntypes; j++)
        if (setflag[i][j]) cut = MAX(cut, MAX(cut_dh_c[i][j], cut_dh_c[j][i]));
    cut += neighbor->skin;
    const double volume = domain->xprd * domain->yprd * domain->zprd;
    if ((cut > 0.0) && (volume > 0.0)) {
      const double nuniform = (double) atom->natoms / volume * 4.0 / 3.0 * MY_PI * cut * cut * cut;
      if (nuniform < 1.0) neighflag = FULL;
    }
  }

  auto request = neighbor->find_request(this);
  request->set_kokkos_host(std::is_same_v<DeviceType,LMPHostType> &&
                           !std::is_same_v<DeviceType,LMPDeviceType>);
  request->set_kokkos_device(std::is_same_v<DeviceType,LMPDeviceType>);
  if (neighflag == FULL) request->enable_full();

  fix_oxdna_lrfKK = nullptr;
  Kokkos::fence("before OXDNA/LRF/kk lookup");
  auto fixes = modify->get_fix_by_style("^OXDNA/LRF/kk");
  if (fixes.size() == 0) error->all(FLERR, "Fix OXDNA/LRF/kk not found. Ensure pair ox*na*/excv/kk is present");
  else fix_oxdna_lrfKK = dynamic_cast<FixOxdnaLRFKokkos<DeviceType> *>(fixes[0]);

}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
double PairOxdna2DhKokkos<DeviceType>::init_one(int i, int j)
{
  double cutone = PairOxdna2Dh::init_one(i,j);

  // Assign directionally: [i][j] gets [i][j], [j][i] gets [j][i]
  k_params_dh.view_host()(i,j).qeff_dh_pf = static_cast<KK_FLOAT>(qeff_dh_pf[i][j]);
  k_params_dh.view_host()(j,i).qeff_dh_pf = static_cast<KK_FLOAT>(qeff_dh_pf[j][i]);
  k_params_dh.view_host()(i,j).kappa_dh = static_cast<KK_FLOAT>(kappa_dh[i][j]);
  k_params_dh.view_host()(j,i).kappa_dh = static_cast<KK_FLOAT>(kappa_dh[j][i]);
  k_params_dh.view_host()(i,j).b_dh = static_cast<KK_FLOAT>(b_dh[i][j]);
  k_params_dh.view_host()(j,i).b_dh = static_cast<KK_FLOAT>(b_dh[j][i]);
  k_params_dh.view_host()(i,j).cut_dh_ast = static_cast<KK_FLOAT>(cut_dh_ast[i][j]);
  k_params_dh.view_host()(j,i).cut_dh_ast = static_cast<KK_FLOAT>(cut_dh_ast[j][i]);
  k_params_dh.view_host()(i,j).cutsq_dh_ast = static_cast<KK_FLOAT>(cutsq_dh_ast[i][j]);
  k_params_dh.view_host()(j,i).cutsq_dh_ast = static_cast<KK_FLOAT>(cutsq_dh_ast[j][i]);
  k_params_dh.view_host()(i,j).cut_dh_c = static_cast<KK_FLOAT>(cut_dh_c[i][j]);
  k_params_dh.view_host()(j,i).cut_dh_c = static_cast<KK_FLOAT>(cut_dh_c[j][i]);
  k_params_dh.view_host()(i,j).cutsq_dh_c = static_cast<KK_FLOAT>(cutsq_dh_c[i][j]);
  k_params_dh.view_host()(j,i).cutsq_dh_c = static_cast<KK_FLOAT>(cutsq_dh_c[j][i]);
  k_params_dh.modify_host();

  // Sync to device
  k_params_dh.template sync<DeviceType>();

  // "cutone" is "cut_dh_c[i][j]", sets the master list distance cutoff
  return cutone;
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
template<int NEIGHFLAG, int NEWTON_PAIR>
KOKKOS_INLINE_FUNCTION
void PairOxdna2DhKokkos<DeviceType>::ev_tally_xyz(EV_FLOAT &ev, const int &i, const int &j,
      const KK_FLOAT &epair, const KK_ACC_FLOAT &fx, const KK_ACC_FLOAT &fy, const KK_ACC_FLOAT &fz,
      const KK_FLOAT &delx, const KK_FLOAT &dely, const KK_FLOAT &delz) const
{
  const int EFLAG = eflag;
  const int VFLAG = vflag_either;

  // The eatom and vatom arrays are duplicated for OpenMP, atomic for GPU, and neither for Serial

  auto v_eatom = ScatterViewHelper<NeedDup_v<NEIGHFLAG,DeviceType>,\
    decltype(dup_eatom),decltype(ndup_eatom)>::get(dup_eatom,ndup_eatom);
  auto a_eatom = v_eatom.template access<AtomicDup_v<NEIGHFLAG,DeviceType>>();

  auto v_vatom = ScatterViewHelper<NeedDup_v<NEIGHFLAG,DeviceType>,\
    decltype(dup_vatom),decltype(ndup_vatom)>::get(dup_vatom,ndup_vatom);
  auto a_vatom = v_vatom.template access<AtomicDup_v<NEIGHFLAG,DeviceType>>();

  if (EFLAG) {
    if (eflag_atom) {
      const KK_ACC_FLOAT epairhalf = static_cast<KK_ACC_FLOAT>(static_cast<KK_FLOAT>(0.5) * epair);
      if (NEIGHFLAG!=FULL) {
        if (NEWTON_PAIR || i < nlocal) a_eatom[i] += epairhalf;
        if (NEWTON_PAIR || j < nlocal) a_eatom[j] += epairhalf;
      } else {
        a_eatom[i] += epairhalf;
      }
    }
  }

  if (VFLAG) {
    const KK_ACC_FLOAT v0 = static_cast<KK_ACC_FLOAT>(delx)*fx;
    const KK_ACC_FLOAT v1 = static_cast<KK_ACC_FLOAT>(dely)*fy;
    const KK_ACC_FLOAT v2 = static_cast<KK_ACC_FLOAT>(delz)*fz;
    const KK_ACC_FLOAT v3 = static_cast<KK_ACC_FLOAT>(delx)*fy;
    const KK_ACC_FLOAT v4 = static_cast<KK_ACC_FLOAT>(delx)*fz;
    const KK_ACC_FLOAT v5 = static_cast<KK_ACC_FLOAT>(dely)*fz;

    if (vflag_global) {
      if (NEIGHFLAG!=FULL) {
        if (NEWTON_PAIR || i < nlocal) {
          ev.v[0] += static_cast<KK_ACC_FLOAT>(0.5) * v0;
          ev.v[1] += static_cast<KK_ACC_FLOAT>(0.5) * v1;
          ev.v[2] += static_cast<KK_ACC_FLOAT>(0.5) * v2;
          ev.v[3] += static_cast<KK_ACC_FLOAT>(0.5) * v3;
          ev.v[4] += static_cast<KK_ACC_FLOAT>(0.5) * v4;
          ev.v[5] += static_cast<KK_ACC_FLOAT>(0.5) * v5;
        }
        if (NEWTON_PAIR || j < nlocal) {
        ev.v[0] += static_cast<KK_ACC_FLOAT>(0.5) * v0;
        ev.v[1] += static_cast<KK_ACC_FLOAT>(0.5) * v1;
        ev.v[2] += static_cast<KK_ACC_FLOAT>(0.5) * v2;
        ev.v[3] += static_cast<KK_ACC_FLOAT>(0.5) * v3;
        ev.v[4] += static_cast<KK_ACC_FLOAT>(0.5) * v4;
        ev.v[5] += static_cast<KK_ACC_FLOAT>(0.5) * v5;
        }
      } else {
        ev.v[0] += static_cast<KK_ACC_FLOAT>(0.5) * v0;
        ev.v[1] += static_cast<KK_ACC_FLOAT>(0.5) * v1;
        ev.v[2] += static_cast<KK_ACC_FLOAT>(0.5) * v2;
        ev.v[3] += static_cast<KK_ACC_FLOAT>(0.5) * v3;
        ev.v[4] += static_cast<KK_ACC_FLOAT>(0.5) * v4;
        ev.v[5] += static_cast<KK_ACC_FLOAT>(0.5) * v5;
      }
    }

    if (vflag_atom) {
      if (NEIGHFLAG!=FULL) {
        if (NEWTON_PAIR || i < nlocal) {
          a_vatom(i,0) += static_cast<KK_ACC_FLOAT>(0.5) * v0;
          a_vatom(i,1) += static_cast<KK_ACC_FLOAT>(0.5) * v1;
          a_vatom(i,2) += static_cast<KK_ACC_FLOAT>(0.5) * v2;
          a_vatom(i,3) += static_cast<KK_ACC_FLOAT>(0.5) * v3;
          a_vatom(i,4) += static_cast<KK_ACC_FLOAT>(0.5) * v4;
          a_vatom(i,5) += static_cast<KK_ACC_FLOAT>(0.5) * v5;
        }
        if (NEWTON_PAIR || j < nlocal) {
        a_vatom(j,0) += static_cast<KK_ACC_FLOAT>(0.5) * v0;
        a_vatom(j,1) += static_cast<KK_ACC_FLOAT>(0.5) * v1;
        a_vatom(j,2) += static_cast<KK_ACC_FLOAT>(0.5) * v2;
        a_vatom(j,3) += static_cast<KK_ACC_FLOAT>(0.5) * v3;
        a_vatom(j,4) += static_cast<KK_ACC_FLOAT>(0.5) * v4;
        a_vatom(j,5) += static_cast<KK_ACC_FLOAT>(0.5) * v5;
        }
      } else {
        a_vatom(i,0) += static_cast<KK_ACC_FLOAT>(0.5) * v0;
        a_vatom(i,1) += static_cast<KK_ACC_FLOAT>(0.5) * v1;
        a_vatom(i,2) += static_cast<KK_ACC_FLOAT>(0.5) * v2;
        a_vatom(i,3) += static_cast<KK_ACC_FLOAT>(0.5) * v3;
        a_vatom(i,4) += static_cast<KK_ACC_FLOAT>(0.5) * v4;
        a_vatom(i,5) += static_cast<KK_ACC_FLOAT>(0.5) * v5;
      }
    }
  }
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
KOKKOS_INLINE_FUNCTION
int PairOxdna2DhKokkos<DeviceType>::sbmask(const int& j) const {
  return j >> SBBITS & 3;
}

namespace LAMMPS_NS {
template class PairOxdna2DhKokkos<LMPDeviceType>;
#ifdef LMP_KOKKOS_GPU
template class PairOxdna2DhKokkos<LMPHostType>;
#endif
}
