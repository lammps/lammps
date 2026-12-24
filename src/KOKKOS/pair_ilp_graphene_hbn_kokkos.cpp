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
   Contributing author: Wengen Ouyang (Wuhan University)
                        Kokkos port: Goktug (ITU)
------------------------------------------------------------------------- */

#include "pair_ilp_graphene_hbn_kokkos.h"

#include "atom_kokkos.h"
#include "atom_masks.h"
#include "error.h"
#include "force.h"
#include "kokkos.h"
#include "memory_kokkos.h"
#include "neigh_list_kokkos.h"
#include "neigh_request.h"
#include "neighbor.h"

#include <cmath>

using namespace LAMMPS_NS;

/* ---------------------------------------------------------------------- */

template<class DeviceType>
PairILPGrapheneHBNKokkos<DeviceType>::PairILPGrapheneHBNKokkos(LAMMPS *lmp)
  : PairILPGrapheneHBN(lmp)
{
  respa_enable = 0;

  kokkosable = 1;
  atomKK = (AtomKokkos *) atom;
  execution_space = ExecutionSpaceFromDevice<DeviceType>::space;
  datamask_read = X_MASK | F_MASK | TYPE_MASK | TAG_MASK | MOLECULE_MASK | ENERGY_MASK | VIRIAL_MASK;
  datamask_modify = F_MASK | ENERGY_MASK | VIRIAL_MASK;

  kk_nmax = 0;
  need_dup = 0;
  kk_tap_flag = tap_flag;
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
PairILPGrapheneHBNKokkos<DeviceType>::~PairILPGrapheneHBNKokkos()
{
  if (copymode) return;

  memoryKK->destroy_kokkos(k_eatom, eatom);
  memoryKK->destroy_kokkos(k_vatom, vatom);
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairILPGrapheneHBNKokkos<DeviceType>::init_style()
{
  if (force->newton_pair == 0)
    error->all(FLERR, "Pair style ilp/graphene/hbn/kk requires newton pair on");
  if (!atom->molecule_flag)
    error->all(FLERR, "Pair style ilp/graphene/hbn/kk requires atom attribute molecule");

  auto *request = neighbor->add_request(this, NeighConst::REQ_FULL);
  request->set_kokkos_host(std::is_same_v<DeviceType, LMPHostType> &&
                           !std::is_same_v<DeviceType, LMPDeviceType>);
  request->set_kokkos_device(std::is_same_v<DeviceType, LMPDeviceType>);

  kk_tap_flag = tap_flag;
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairILPGrapheneHBNKokkos<DeviceType>::coeff(int narg, char **arg)
{
  PairILPGrapheneHBN::coeff(narg, arg);
  sync_params_to_device();
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
double PairILPGrapheneHBNKokkos<DeviceType>::init_one(int i, int j)
{
  double cut = PairILPGrapheneHBN::init_one(i, j);
  cutsq[i][j] = cutsq[j][i] = cut * cut;
  sync_cutsq_to_device();
  return cut;
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairILPGrapheneHBNKokkos<DeviceType>::sync_params_to_device()
{
  k_params = tdual_param_1d("PairILPGrapheneHBNKokkos::params", nparams);
  auto h_params = k_params.view_host();
  for (int m = 0; m < nparams; m++) {
    h_params(m).z0 = static_cast<KK_FLOAT>(params[m].z0);
    h_params(m).alpha = static_cast<KK_FLOAT>(params[m].alpha);
    h_params(m).epsilon = static_cast<KK_FLOAT>(params[m].epsilon);
    h_params(m).C = static_cast<KK_FLOAT>(params[m].C);
    h_params(m).delta = static_cast<KK_FLOAT>(params[m].delta);
    h_params(m).d = static_cast<KK_FLOAT>(params[m].d);
    h_params(m).sR = static_cast<KK_FLOAT>(params[m].sR);
    h_params(m).reff = static_cast<KK_FLOAT>(params[m].reff);
    h_params(m).C6 = static_cast<KK_FLOAT>(params[m].C6);
    h_params(m).S = static_cast<KK_FLOAT>(params[m].S);
    h_params(m).delta2inv = static_cast<KK_FLOAT>(params[m].delta2inv);
    h_params(m).seff = static_cast<KK_FLOAT>(params[m].seff);
    h_params(m).lambda = static_cast<KK_FLOAT>(params[m].lambda);
    h_params(m).rcut = static_cast<KK_FLOAT>(params[m].rcut);
    h_params(m).ielement = params[m].ielement;
    h_params(m).jelement = params[m].jelement;
  }
  k_params.modify_host();
  k_params.template sync<DeviceType>();
  d_params = k_params.template view<DeviceType>();

  Kokkos::View<int**, Kokkos::HostSpace> h_elem2param("h_elem2param", nelements, nelements);
  Kokkos::View<KK_FLOAT**, Kokkos::HostSpace> h_cutILPsq("h_cutILPsq", nelements, nelements);
  for (int i = 0; i < nelements; i++) {
    for (int j = 0; j < nelements; j++) {
      h_elem2param(i, j) = elem2param[i][j];
      h_cutILPsq(i, j) = static_cast<KK_FLOAT>(cutILPsq[i][j]);
    }
  }
  d_elem2param = Kokkos::create_mirror_view_and_copy(DeviceType(), h_elem2param);
  d_cutILPsq = Kokkos::create_mirror_view_and_copy(DeviceType(), h_cutILPsq);

  int n = atom->ntypes + 1;
  Kokkos::View<int*, Kokkos::HostSpace> h_map("h_map", n);
  for (int i = 0; i < n; i++) h_map(i) = map[i];
  d_map = Kokkos::create_mirror_view_and_copy(DeviceType(), h_map);
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairILPGrapheneHBNKokkos<DeviceType>::sync_cutsq_to_device()
{
  int n = atom->ntypes + 1;
  Kokkos::View<KK_FLOAT**, Kokkos::HostSpace> h_cutsq("h_cutsq", n, n);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      h_cutsq(i, j) = static_cast<KK_FLOAT>(cutsq[i][j]);
    }
  }
  d_cutsq = Kokkos::create_mirror_view_and_copy(DeviceType(), h_cutsq);
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairILPGrapheneHBNKokkos<DeviceType>::compute(int eflag_in, int vflag_in)
{
  eflag = eflag_in;
  vflag = vflag_in;

  no_virial_fdotr_compute = 1;
  ev_init(eflag, vflag, 0);
  pvector[0] = pvector[1] = 0.0;

  if (eflag_atom) {
    memoryKK->destroy_kokkos(k_eatom, eatom);
    memoryKK->create_kokkos(k_eatom, eatom, maxeatom, "pair:eatom");
    d_eatom = k_eatom.view<DeviceType>();
  }
  if (vflag_atom) {
    memoryKK->destroy_kokkos(k_vatom, vatom);
    memoryKK->create_kokkos(k_vatom, vatom, maxvatom, "pair:vatom");
    d_vatom = k_vatom.view<DeviceType>();
  }

  atomKK->sync(execution_space, datamask_read);
  if (eflag || vflag) atomKK->modified(execution_space, datamask_modify);
  else atomKK->modified(execution_space, F_MASK);

  x = atomKK->k_x.view<DeviceType>();
  f = atomKK->k_f.view<DeviceType>();
  type = atomKK->k_type.view<DeviceType>();
  tag = atomKK->k_tag.view<DeviceType>();
  molecule = atomKK->k_molecule.view<DeviceType>();

  nlocal = atom->nlocal;
  kk_tap_flag = tap_flag;

  auto *k_list = static_cast<NeighListKokkos<DeviceType> *>(list);
  int inum = k_list->inum;
  d_numneigh = k_list->d_numneigh;
  d_neighbors = k_list->d_neighbors;
  d_ilist = k_list->d_ilist;

  if (atom->nmax > kk_nmax) {
    kk_nmax = atom->nmax;
    d_ilp_numneigh = Kokkos::View<int*, DeviceType>("ILPGrapheneHBNKokkos::ilp_numneigh", kk_nmax);
    d_ilp_neigh = Kokkos::View<int*[3], DeviceType>("ILPGrapheneHBNKokkos::ilp_neigh", kk_nmax);
    d_normal = Kokkos::View<KK_FLOAT*[3], DeviceType>("ILPGrapheneHBNKokkos::normal", kk_nmax);
    d_dnormdri = Kokkos::View<KK_FLOAT*[3][3], DeviceType>("ILPGrapheneHBNKokkos::dnormdri", kk_nmax);
    d_dnormal = Kokkos::View<KK_FLOAT*[3][3][3], DeviceType>("ILPGrapheneHBNKokkos::dnormal", kk_nmax);
  }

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

  copymode = 1;

  // Kernel 1: build intralayer neighbor list and compute surface normals + derivatives
  int err_flags = 0;
  Kokkos::parallel_reduce(
    Kokkos::RangePolicy<DeviceType, TagILPNormal>(0, inum),
    *this, Kokkos::BOr<int>(err_flags));

  if (err_flags & 1) {
    copymode = 0;
    error->one(FLERR, Error::NOLASTLINE,
               "There are too many neighbors for some atoms, please check your configuration");
  }
  if (err_flags & 2) {
    copymode = 0;
    error->one(FLERR, Error::NOLASTLINE, "The magnitude of the normal vector is zero");
  }

  // Kernel 2: van der Waals forces and energy
  // Kernel 3: repulsive forces and energy
  EV_FLOAT ev_vdw, ev_rep;

  if (evflag) {
    Kokkos::parallel_reduce(
      Kokkos::RangePolicy<DeviceType, TagILPFvdW<1>>(0, inum), *this, ev_vdw);
    Kokkos::parallel_reduce(
      Kokkos::RangePolicy<DeviceType, TagILPFRep<1>>(0, inum), *this, ev_rep);
  } else {
    Kokkos::parallel_for(
      Kokkos::RangePolicy<DeviceType, TagILPFvdW<0>>(0, inum), *this);
    Kokkos::parallel_for(
      Kokkos::RangePolicy<DeviceType, TagILPFRep<0>>(0, inum), *this);
  }

  if (need_dup)
    Kokkos::Experimental::contribute(f, dup_f);

  if (eflag) {
    pvector[0] = static_cast<double>(ev_vdw.evdwl);
    pvector[1] = static_cast<double>(ev_rep.evdwl);
  }
  if (eflag_global)
    eng_vdwl += static_cast<double>(ev_vdw.evdwl + ev_rep.evdwl);
  if (vflag_global) {
    for (int m = 0; m < 6; m++)
      virial[m] += static_cast<double>(ev_vdw.v[m] + ev_rep.v[m]);
  }

  if (eflag_atom) {
    if (need_dup) Kokkos::Experimental::contribute(d_eatom, dup_eatom);
    k_eatom.template modify<DeviceType>();
    k_eatom.sync_host();
  }
  if (vflag_atom) {
    if (need_dup) Kokkos::Experimental::contribute(d_vatom, dup_vatom);
    k_vatom.template modify<DeviceType>();
    k_vatom.sync_host();
  }

  copymode = 0;

  // free duplicated memory
  if (need_dup) {
    dup_f     = {};
    dup_eatom = {};
    dup_vatom = {};
  }
}

/* ----------------------------------------------------------------------
   Kernel 1: build intralayer neighbor list and calculate normals + derivatives
------------------------------------------------------------------------- */

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairILPGrapheneHBNKokkos<DeviceType>::operator()(TagILPNormal, const int &ii, int &err) const
{
  const int i = d_ilist[ii];
  const KK_FLOAT xtmp = x(i, 0);
  const KK_FLOAT ytmp = x(i, 1);
  const KK_FLOAT ztmp = x(i, 2);
  const int itype = d_map[type[i]];
  const tagint imol = molecule[i];
  const int jnum = d_numneigh[i];

  KK_FLOAT vet[3][3];
  for (int m = 0; m < 3; m++)
    for (int d = 0; d < 3; d++)
      vet[m][d] = static_cast<KK_FLOAT>(0.0);

  int cont = 0;
  for (int jj = 0; jj < jnum; jj++) {
    int j = d_neighbors(i, jj);
    j &= NEIGHMASK;
    const int jtype = d_map[type[j]];
    const KK_FLOAT delx = xtmp - x(j, 0);
    const KK_FLOAT dely = ytmp - x(j, 1);
    const KK_FLOAT delz = ztmp - x(j, 2);
    const KK_FLOAT rsq = delx * delx + dely * dely + delz * delz;

    if (rsq != static_cast<KK_FLOAT>(0.0) &&
        rsq < d_cutILPsq(itype, jtype) &&
        imol == molecule[j]) {
      if (cont < 3) {
        d_ilp_neigh(i, cont) = j;
        vet[cont][0] = -delx;
        vet[cont][1] = -dely;
        vet[cont][2] = -delz;
      }
      cont++;
    }
  }

  if (cont > 3) {
    err |= 1;
    return;
  }
  d_ilp_numneigh[i] = cont;

  if (cont <= 1) {
    d_normal(i, 0) = static_cast<KK_FLOAT>(0.0);
    d_normal(i, 1) = static_cast<KK_FLOAT>(0.0);
    d_normal(i, 2) = static_cast<KK_FLOAT>(1.0);
    for (int id = 0; id < 3; id++) {
      for (int ip = 0; ip < 3; ip++) {
        d_dnormdri(i, id, ip) = static_cast<KK_FLOAT>(0.0);
        for (int m = 0; m < 3; m++)
          d_dnormal(i, id, ip, m) = static_cast<KK_FLOAT>(0.0);
      }
    }
  } else if (cont == 2) {
    KK_FLOAT pv12[3], dpvdri[3][3], dpv12[3][3][3];
    pv12[0] = vet[0][1] * vet[1][2] - vet[1][1] * vet[0][2];
    pv12[1] = vet[0][2] * vet[1][0] - vet[1][2] * vet[0][0];
    pv12[2] = vet[0][0] * vet[1][1] - vet[1][0] * vet[0][1];

    dpvdri[0][0] = static_cast<KK_FLOAT>(0.0);
    dpvdri[0][1] = vet[0][2] - vet[1][2];
    dpvdri[0][2] = vet[1][1] - vet[0][1];
    dpvdri[1][0] = vet[1][2] - vet[0][2];
    dpvdri[1][1] = static_cast<KK_FLOAT>(0.0);
    dpvdri[1][2] = vet[0][0] - vet[1][0];
    dpvdri[2][0] = vet[0][1] - vet[1][1];
    dpvdri[2][1] = vet[1][0] - vet[0][0];
    dpvdri[2][2] = static_cast<KK_FLOAT>(0.0);

    dpv12[0][0][0] = static_cast<KK_FLOAT>(0.0);
    dpv12[0][1][0] = vet[1][2];
    dpv12[0][2][0] = -vet[1][1];
    dpv12[1][0][0] = -vet[1][2];
    dpv12[1][1][0] = static_cast<KK_FLOAT>(0.0);
    dpv12[1][2][0] = vet[1][0];
    dpv12[2][0][0] = vet[1][1];
    dpv12[2][1][0] = -vet[1][0];
    dpv12[2][2][0] = static_cast<KK_FLOAT>(0.0);

    dpv12[0][0][1] = static_cast<KK_FLOAT>(0.0);
    dpv12[0][1][1] = -vet[0][2];
    dpv12[0][2][1] = vet[0][1];
    dpv12[1][0][1] = vet[0][2];
    dpv12[1][1][1] = static_cast<KK_FLOAT>(0.0);
    dpv12[1][2][1] = -vet[0][0];
    dpv12[2][0][1] = -vet[0][1];
    dpv12[2][1][1] = vet[0][0];
    dpv12[2][2][1] = static_cast<KK_FLOAT>(0.0);

    for (int id = 0; id < 3; id++)
      for (int ip = 0; ip < 3; ip++)
        dpv12[id][ip][2] = static_cast<KK_FLOAT>(0.0);

    const KK_FLOAT n1[3] = {pv12[0], pv12[1], pv12[2]};
    const KK_FLOAT nn2 = n1[0] * n1[0] + n1[1] * n1[1] + n1[2] * n1[2];
    const KK_FLOAT nn = Kokkos::sqrt(nn2);
    if (nn == static_cast<KK_FLOAT>(0.0)) {
      err |= 2;
      return;
    }

    d_normal(i, 0) = n1[0] / nn;
    d_normal(i, 1) = n1[1] / nn;
    d_normal(i, 2) = n1[2] / nn;

    KK_FLOAT dni[3];
    dni[0] = (n1[0] * dpvdri[0][0] + n1[1] * dpvdri[1][0] + n1[2] * dpvdri[2][0]) / nn;
    dni[1] = (n1[0] * dpvdri[0][1] + n1[1] * dpvdri[1][1] + n1[2] * dpvdri[2][1]) / nn;
    dni[2] = (n1[0] * dpvdri[0][2] + n1[1] * dpvdri[1][2] + n1[2] * dpvdri[2][2]) / nn;

    for (int id = 0; id < 3; id++)
      for (int ip = 0; ip < 3; ip++)
        d_dnormdri(i, id, ip) = dpvdri[id][ip] / nn - n1[id] * dni[ip] / nn2;

    KK_FLOAT dnn[3][3];
    for (int m = 0; m < 3; m++)
      for (int id = 0; id < 3; id++)
        dnn[id][m] = (n1[0] * dpv12[0][id][m] + n1[1] * dpv12[1][id][m] + n1[2] * dpv12[2][id][m]) / nn;

    for (int m = 0; m < 3; m++)
      for (int id = 0; id < 3; id++)
        for (int ip = 0; ip < 3; ip++)
          d_dnormal(i, id, ip, m) = dpv12[id][ip][m] / nn - n1[id] * dnn[ip][m] / nn2;
  } else {
    // cont == 3
    KK_FLOAT pv12[3], pv31[3], pv23[3];
    KK_FLOAT dpv12[3][3][3], dpv31[3][3][3], dpv23[3][3][3];

    pv12[0] = vet[0][1] * vet[1][2] - vet[1][1] * vet[0][2];
    pv12[1] = vet[0][2] * vet[1][0] - vet[1][2] * vet[0][0];
    pv12[2] = vet[0][0] * vet[1][1] - vet[1][0] * vet[0][1];

    dpv12[0][0][0] = static_cast<KK_FLOAT>(0.0);
    dpv12[0][1][0] = vet[1][2];
    dpv12[0][2][0] = -vet[1][1];
    dpv12[1][0][0] = -vet[1][2];
    dpv12[1][1][0] = static_cast<KK_FLOAT>(0.0);
    dpv12[1][2][0] = vet[1][0];
    dpv12[2][0][0] = vet[1][1];
    dpv12[2][1][0] = -vet[1][0];
    dpv12[2][2][0] = static_cast<KK_FLOAT>(0.0);

    dpv12[0][0][1] = static_cast<KK_FLOAT>(0.0);
    dpv12[0][1][1] = -vet[0][2];
    dpv12[0][2][1] = vet[0][1];
    dpv12[1][0][1] = vet[0][2];
    dpv12[1][1][1] = static_cast<KK_FLOAT>(0.0);
    dpv12[1][2][1] = -vet[0][0];
    dpv12[2][0][1] = -vet[0][1];
    dpv12[2][1][1] = vet[0][0];
    dpv12[2][2][1] = static_cast<KK_FLOAT>(0.0);

    for (int id = 0; id < 3; id++)
      for (int ip = 0; ip < 3; ip++)
        dpv12[id][ip][2] = static_cast<KK_FLOAT>(0.0);

    pv31[0] = vet[2][1] * vet[0][2] - vet[0][1] * vet[2][2];
    pv31[1] = vet[2][2] * vet[0][0] - vet[0][2] * vet[2][0];
    pv31[2] = vet[2][0] * vet[0][1] - vet[0][0] * vet[2][1];

    dpv31[0][0][0] = static_cast<KK_FLOAT>(0.0);
    dpv31[0][1][0] = -vet[2][2];
    dpv31[0][2][0] = vet[2][1];
    dpv31[1][0][0] = vet[2][2];
    dpv31[1][1][0] = static_cast<KK_FLOAT>(0.0);
    dpv31[1][2][0] = -vet[2][0];
    dpv31[2][0][0] = -vet[2][1];
    dpv31[2][1][0] = vet[2][0];
    dpv31[2][2][0] = static_cast<KK_FLOAT>(0.0);

    for (int id = 0; id < 3; id++)
      for (int ip = 0; ip < 3; ip++)
        dpv31[id][ip][1] = static_cast<KK_FLOAT>(0.0);

    dpv31[0][0][2] = static_cast<KK_FLOAT>(0.0);
    dpv31[0][1][2] = vet[0][2];
    dpv31[0][2][2] = -vet[0][1];
    dpv31[1][0][2] = -vet[0][2];
    dpv31[1][1][2] = static_cast<KK_FLOAT>(0.0);
    dpv31[1][2][2] = vet[0][0];
    dpv31[2][0][2] = vet[0][1];
    dpv31[2][1][2] = -vet[0][0];
    dpv31[2][2][2] = static_cast<KK_FLOAT>(0.0);

    pv23[0] = vet[1][1] * vet[2][2] - vet[2][1] * vet[1][2];
    pv23[1] = vet[1][2] * vet[2][0] - vet[2][2] * vet[1][0];
    pv23[2] = vet[1][0] * vet[2][1] - vet[2][0] * vet[1][1];

    for (int id = 0; id < 3; id++)
      for (int ip = 0; ip < 3; ip++)
        dpv23[id][ip][0] = static_cast<KK_FLOAT>(0.0);

    dpv23[0][0][1] = static_cast<KK_FLOAT>(0.0);
    dpv23[0][1][1] = vet[2][2];
    dpv23[0][2][1] = -vet[2][1];
    dpv23[1][0][1] = -vet[2][2];
    dpv23[1][1][1] = static_cast<KK_FLOAT>(0.0);
    dpv23[1][2][1] = vet[2][0];
    dpv23[2][0][1] = vet[2][1];
    dpv23[2][1][1] = -vet[2][0];
    dpv23[2][2][1] = static_cast<KK_FLOAT>(0.0);

    dpv23[0][0][2] = static_cast<KK_FLOAT>(0.0);
    dpv23[0][1][2] = -vet[1][2];
    dpv23[0][2][2] = vet[1][1];
    dpv23[1][0][2] = vet[1][2];
    dpv23[1][1][2] = static_cast<KK_FLOAT>(0.0);
    dpv23[1][2][2] = -vet[1][0];
    dpv23[2][0][2] = -vet[1][1];
    dpv23[2][1][2] = vet[1][0];
    dpv23[2][2][2] = static_cast<KK_FLOAT>(0.0);

    const KK_FLOAT inv3 = static_cast<KK_FLOAT>(1.0) / static_cast<KK_FLOAT>(3.0);
    const KK_FLOAT n1[3] = {
      (pv12[0] + pv31[0] + pv23[0]) * inv3,
      (pv12[1] + pv31[1] + pv23[1]) * inv3,
      (pv12[2] + pv31[2] + pv23[2]) * inv3
    };
    const KK_FLOAT nn2 = n1[0] * n1[0] + n1[1] * n1[1] + n1[2] * n1[2];
    const KK_FLOAT nn = Kokkos::sqrt(nn2);
    if (nn == static_cast<KK_FLOAT>(0.0)) {
      err |= 2;
      return;
    }

    d_normal(i, 0) = n1[0] / nn;
    d_normal(i, 1) = n1[1] / nn;
    d_normal(i, 2) = n1[2] / nn;

    for (int id = 0; id < 3; id++)
      for (int ip = 0; ip < 3; ip++)
        d_dnormdri(i, id, ip) = static_cast<KK_FLOAT>(0.0);

    KK_FLOAT dn1[3][3][3];
    for (int id = 0; id < 3; id++)
      for (int ip = 0; ip < 3; ip++)
        for (int m = 0; m < 3; m++)
          dn1[id][ip][m] = (dpv12[id][ip][m] + dpv23[id][ip][m] + dpv31[id][ip][m]) * inv3;

    KK_FLOAT dnn[3][3];
    for (int m = 0; m < 3; m++)
      for (int id = 0; id < 3; id++)
        dnn[id][m] = (n1[0] * dn1[0][id][m] + n1[1] * dn1[1][id][m] + n1[2] * dn1[2][id][m]) / nn;

    for (int m = 0; m < 3; m++)
      for (int id = 0; id < 3; id++)
        for (int ip = 0; ip < 3; ip++)
          d_dnormal(i, id, ip, m) = dn1[id][ip][m] / nn - n1[id] * dnn[ip][m] / nn2;
  }
}

/* ----------------------------------------------------------------------
   Kernel 2: van der Waals forces and energy
------------------------------------------------------------------------- */

template<class DeviceType>
template<int EVFLAG>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairILPGrapheneHBNKokkos<DeviceType>::operator()(TagILPFvdW<EVFLAG>, const int &ii, EV_FLOAT &ev) const
{
  auto v_f = ScatterViewHelper<NeedDup_v<HALFTHREAD, DeviceType>, decltype(dup_f), decltype(ndup_f)>::get(dup_f, ndup_f);
  auto a_f = v_f.template access<AtomicDup_v<HALFTHREAD, DeviceType>>();

  const int i = d_ilist[ii];
  const KK_FLOAT xtmp = x(i, 0);
  const KK_FLOAT ytmp = x(i, 1);
  const KK_FLOAT ztmp = x(i, 2);
  const int itype = type[i];
  const int imap = d_map[itype];
  const tagint itag = tag[i];
  const tagint imol = molecule[i];
  const int jnum = d_numneigh[i];

  KK_ACC_FLOAT fxtmp = static_cast<KK_ACC_FLOAT>(0.0);
  KK_ACC_FLOAT fytmp = static_cast<KK_ACC_FLOAT>(0.0);
  KK_ACC_FLOAT fztmp = static_cast<KK_ACC_FLOAT>(0.0);

  for (int jj = 0; jj < jnum; jj++) {
    int j = d_neighbors(i, jj);
    j &= NEIGHMASK;
    const int jtype = type[j];
    const tagint jtag = tag[j];

    // two-body interactions from full neighbor list, skip half of them
    if (itag > jtag) {
      if ((itag + jtag) % 2 == 0) continue;
    } else if (itag < jtag) {
      if ((itag + jtag) % 2 == 1) continue;
    } else {
      if (x(j, 2) < ztmp) continue;
      if (x(j, 2) == ztmp && x(j, 1) < ytmp) continue;
      if (x(j, 2) == ztmp && x(j, 1) == ytmp && x(j, 0) < xtmp) continue;
    }

    const KK_FLOAT delx = xtmp - x(j, 0);
    const KK_FLOAT dely = ytmp - x(j, 1);
    const KK_FLOAT delz = ztmp - x(j, 2);
    const KK_FLOAT rsq = delx * delx + dely * dely + delz * delz;

    const KK_FLOAT csq = d_cutsq(itype, jtype);
    if (rsq < csq && imol != molecule[j]) {
      const int iparam_ij = d_elem2param(imap, d_map[jtype]);
      const ParamILPKokkos &p = d_params[iparam_ij];

      const KK_FLOAT r = Kokkos::sqrt(rsq);
      const KK_FLOAT r2inv = static_cast<KK_FLOAT>(1.0) / rsq;
      const KK_FLOAT r6inv = r2inv * r2inv * r2inv;
      const KK_FLOAT r8inv = r6inv * r2inv;

      KK_FLOAT Tap, dTap;
      if (kk_tap_flag) {
        const KK_FLOAT Rcut = Kokkos::sqrt(csq);
        Tap = calc_Tap(r, Rcut);
        dTap = calc_dTap(r, Rcut);
      } else {
        Tap = static_cast<KK_FLOAT>(1.0);
        dTap = static_cast<KK_FLOAT>(0.0);
      }

      const KK_FLOAT TSvdw = static_cast<KK_FLOAT>(1.0) + Kokkos::exp(-p.d * (r / p.seff - static_cast<KK_FLOAT>(1.0)));
      const KK_FLOAT TSvdw2inv = static_cast<KK_FLOAT>(1.0) / (TSvdw * TSvdw);
      const KK_FLOAT Vilp = -p.C6 * r6inv / TSvdw;

      const KK_FLOAT fpair = static_cast<KK_FLOAT>(-6.0) * p.C6 * r8inv / TSvdw +
          p.C6 * p.d / p.seff * (TSvdw - static_cast<KK_FLOAT>(1.0)) * TSvdw2inv * r8inv * r;
      const KK_FLOAT fsum = fpair * Tap - Vilp * dTap / r;

      const KK_FLOAT fx = fsum * delx;
      const KK_FLOAT fy = fsum * dely;
      const KK_FLOAT fz = fsum * delz;

      fxtmp += static_cast<KK_ACC_FLOAT>(fx);
      fytmp += static_cast<KK_ACC_FLOAT>(fy);
      fztmp += static_cast<KK_ACC_FLOAT>(fz);
      a_f(j, 0) -= static_cast<KK_ACC_FLOAT>(fx);
      a_f(j, 1) -= static_cast<KK_ACC_FLOAT>(fy);
      a_f(j, 2) -= static_cast<KK_ACC_FLOAT>(fz);

      if (EVFLAG) {
        const KK_FLOAT evdwl = Vilp * Tap;
        ev_tally_xyz(ev, i, j, evdwl, fx, fy, fz, delx, dely, delz);
      }
    }
  }

  a_f(i, 0) += fxtmp;
  a_f(i, 1) += fytmp;
  a_f(i, 2) += fztmp;
}

template<class DeviceType>
template<int EVFLAG>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairILPGrapheneHBNKokkos<DeviceType>::operator()(TagILPFvdW<EVFLAG>, const int &ii) const
{
  EV_FLOAT ev;
  this->template operator()<EVFLAG>(TagILPFvdW<EVFLAG>(), ii, ev);
}

/* ----------------------------------------------------------------------
   Kernel 3: repulsive forces and energy
------------------------------------------------------------------------- */

template<class DeviceType>
template<int EVFLAG>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairILPGrapheneHBNKokkos<DeviceType>::operator()(TagILPFRep<EVFLAG>, const int &ii, EV_FLOAT &ev) const
{
  auto v_f = ScatterViewHelper<NeedDup_v<HALFTHREAD, DeviceType>, decltype(dup_f), decltype(ndup_f)>::get(dup_f, ndup_f);
  auto a_f = v_f.template access<AtomicDup_v<HALFTHREAD, DeviceType>>();

  const int i = d_ilist[ii];
  const KK_FLOAT xtmp = x(i, 0);
  const KK_FLOAT ytmp = x(i, 1);
  const KK_FLOAT ztmp = x(i, 2);
  const int itype = type[i];
  const int imap = d_map[itype];
  const tagint imol = molecule[i];
  const int jnum = d_numneigh[i];
  const int ilp_n = d_ilp_numneigh[i];

  const KK_FLOAT nx = d_normal(i, 0);
  const KK_FLOAT ny = d_normal(i, 1);
  const KK_FLOAT nz = d_normal(i, 2);

  KK_ACC_FLOAT fxtmp = static_cast<KK_ACC_FLOAT>(0.0);
  KK_ACC_FLOAT fytmp = static_cast<KK_ACC_FLOAT>(0.0);
  KK_ACC_FLOAT fztmp = static_cast<KK_ACC_FLOAT>(0.0);

  for (int jj = 0; jj < jnum; jj++) {
    int j = d_neighbors(i, jj);
    j &= NEIGHMASK;
    const int jtype = type[j];

    const KK_FLOAT delx = xtmp - x(j, 0);
    const KK_FLOAT dely = ytmp - x(j, 1);
    const KK_FLOAT delz = ztmp - x(j, 2);
    const KK_FLOAT rsq = delx * delx + dely * dely + delz * delz;

    const KK_FLOAT csq = d_cutsq(itype, jtype);
    if (rsq < csq && imol != molecule[j]) {
      const int iparam_ij = d_elem2param(imap, d_map[jtype]);
      const ParamILPKokkos &p = d_params[iparam_ij];

      const KK_FLOAT r = Kokkos::sqrt(rsq);
      KK_FLOAT Tap, dTap;
      if (kk_tap_flag) {
        const KK_FLOAT Rcut = Kokkos::sqrt(csq);
        Tap = calc_Tap(r, Rcut);
        dTap = calc_dTap(r, Rcut);
      } else {
        Tap = static_cast<KK_FLOAT>(1.0);
        dTap = static_cast<KK_FLOAT>(0.0);
      }

      const KK_FLOAT prodnorm1 = nx * delx + ny * dely + nz * delz;
      const KK_FLOAT rhosq1 = rsq - prodnorm1 * prodnorm1;
      const KK_FLOAT rdsq1 = rhosq1 * p.delta2inv;

      const KK_FLOAT exp0 = Kokkos::exp(-p.lambda * (r - p.z0));
      const KK_FLOAT exp1 = Kokkos::exp(-rdsq1);

      const KK_FLOAT frho1 = exp1 * p.C;
      const KK_FLOAT Erep = static_cast<KK_FLOAT>(0.5) * p.epsilon + frho1;
      const KK_FLOAT Vilp = exp0 * Erep;

      const KK_FLOAT fpair = p.lambda * exp0 / r * Erep;
      const KK_FLOAT fpair1 = static_cast<KK_FLOAT>(2.0) * exp0 * frho1 * p.delta2inv;
      const KK_FLOAT fsum = fpair + fpair1;

      const KK_FLOAT dprod0 =
          d_dnormdri(i, 0, 0) * delx + d_dnormdri(i, 1, 0) * dely + d_dnormdri(i, 2, 0) * delz;
      const KK_FLOAT dprod1 =
          d_dnormdri(i, 0, 1) * delx + d_dnormdri(i, 1, 1) * dely + d_dnormdri(i, 2, 1) * delz;
      const KK_FLOAT dprod2 =
          d_dnormdri(i, 0, 2) * delx + d_dnormdri(i, 1, 2) * dely + d_dnormdri(i, 2, 2) * delz;

      const KK_FLOAT fp1_0 = prodnorm1 * nx * fpair1;
      const KK_FLOAT fp1_1 = prodnorm1 * ny * fpair1;
      const KK_FLOAT fp1_2 = prodnorm1 * nz * fpair1;

      const KK_FLOAT fprod1_0 = prodnorm1 * dprod0 * fpair1;
      const KK_FLOAT fprod1_1 = prodnorm1 * dprod1 * fpair1;
      const KK_FLOAT fprod1_2 = prodnorm1 * dprod2 * fpair1;

      const KK_FLOAT fkcx = (delx * fsum - fp1_0) * Tap - Vilp * dTap * delx / r;
      const KK_FLOAT fkcy = (dely * fsum - fp1_1) * Tap - Vilp * dTap * dely / r;
      const KK_FLOAT fkcz = (delz * fsum - fp1_2) * Tap - Vilp * dTap * delz / r;

      fxtmp += static_cast<KK_ACC_FLOAT>(fkcx - fprod1_0 * Tap);
      fytmp += static_cast<KK_ACC_FLOAT>(fkcy - fprod1_1 * Tap);
      fztmp += static_cast<KK_ACC_FLOAT>(fkcz - fprod1_2 * Tap);
      a_f(j, 0) -= static_cast<KK_ACC_FLOAT>(fkcx);
      a_f(j, 1) -= static_cast<KK_ACC_FLOAT>(fkcy);
      a_f(j, 2) -= static_cast<KK_ACC_FLOAT>(fkcz);

      for (int kk = 0; kk < ilp_n; kk++) {
        const int k = d_ilp_neigh(i, kk);
        if (k == i) continue;
        const KK_FLOAT dk0 =
            d_dnormal(i, 0, 0, kk) * delx + d_dnormal(i, 1, 0, kk) * dely + d_dnormal(i, 2, 0, kk) * delz;
        const KK_FLOAT dk1 =
            d_dnormal(i, 0, 1, kk) * delx + d_dnormal(i, 1, 1, kk) * dely + d_dnormal(i, 2, 1, kk) * delz;
        const KK_FLOAT dk2 =
            d_dnormal(i, 0, 2, kk) * delx + d_dnormal(i, 1, 2, kk) * dely + d_dnormal(i, 2, 2, kk) * delz;
        const KK_FLOAT fkx = (-prodnorm1 * dk0 * fpair1) * Tap;
        const KK_FLOAT fky = (-prodnorm1 * dk1 * fpair1) * Tap;
        const KK_FLOAT fkz = (-prodnorm1 * dk2 * fpair1) * Tap;

        a_f(k, 0) += static_cast<KK_ACC_FLOAT>(fkx);
        a_f(k, 1) += static_cast<KK_ACC_FLOAT>(fky);
        a_f(k, 2) += static_cast<KK_ACC_FLOAT>(fkz);

        if (EVFLAG) {
          const KK_FLOAT delkix = x(k, 0) - xtmp;
          const KK_FLOAT delkiy = x(k, 1) - ytmp;
          const KK_FLOAT delkiz = x(k, 2) - ztmp;
          ev_tally_xyz(ev, k, i, static_cast<KK_FLOAT>(0.0), fkx, fky, fkz, delkix, delkiy, delkiz);
        }
      }

      if (EVFLAG) {
        const KK_FLOAT evdwl = Tap * Vilp;
        ev_tally_xyz(ev, i, j, evdwl, fkcx, fkcy, fkcz, delx, dely, delz);
      }
    }
  }

  a_f(i, 0) += fxtmp;
  a_f(i, 1) += fytmp;
  a_f(i, 2) += fztmp;
}

template<class DeviceType>
template<int EVFLAG>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairILPGrapheneHBNKokkos<DeviceType>::operator()(TagILPFRep<EVFLAG>, const int &ii) const
{
  EV_FLOAT ev;
  this->template operator()<EVFLAG>(TagILPFRep<EVFLAG>(), ii, ev);
}

/* ----------------------------------------------------------------------
   Energy and virial tally (newton_pair == 1 is always required)
------------------------------------------------------------------------- */

template<class DeviceType>
// NOLINTNEXTLINE
KOKKOS_INLINE_FUNCTION
void PairILPGrapheneHBNKokkos<DeviceType>::ev_tally_xyz(
    EV_FLOAT &ev, const int &i, const int &j,
    const KK_FLOAT &epair,
    const KK_FLOAT &fx, const KK_FLOAT &fy, const KK_FLOAT &fz,
    const KK_FLOAT &delx, const KK_FLOAT &dely, const KK_FLOAT &delz) const
{
  auto v_eatom = ScatterViewHelper<NeedDup_v<HALFTHREAD, DeviceType>, decltype(dup_eatom), decltype(ndup_eatom)>::get(dup_eatom, ndup_eatom);
  auto a_eatom = v_eatom.template access<AtomicDup_v<HALFTHREAD, DeviceType>>();

  auto v_vatom = ScatterViewHelper<NeedDup_v<HALFTHREAD, DeviceType>, decltype(dup_vatom), decltype(ndup_vatom)>::get(dup_vatom, ndup_vatom);
  auto a_vatom = v_vatom.template access<AtomicDup_v<HALFTHREAD, DeviceType>>();

  if (eflag_either) {
    ev.evdwl += static_cast<KK_ACC_FLOAT>(epair);
    if (eflag_atom) {
      const KK_ACC_FLOAT epairhalf = static_cast<KK_ACC_FLOAT>(0.5) * static_cast<KK_ACC_FLOAT>(epair);
      a_eatom[i] += epairhalf;
      a_eatom[j] += epairhalf;
    }
  }

  if (vflag_either) {
    const KK_ACC_FLOAT v0 = static_cast<KK_ACC_FLOAT>(delx * fx);
    const KK_ACC_FLOAT v1 = static_cast<KK_ACC_FLOAT>(dely * fy);
    const KK_ACC_FLOAT v2 = static_cast<KK_ACC_FLOAT>(delz * fz);
    const KK_ACC_FLOAT v3 = static_cast<KK_ACC_FLOAT>(delx * fy);
    const KK_ACC_FLOAT v4 = static_cast<KK_ACC_FLOAT>(delx * fz);
    const KK_ACC_FLOAT v5 = static_cast<KK_ACC_FLOAT>(dely * fz);

    if (vflag_global) {
      ev.v[0] += v0;
      ev.v[1] += v1;
      ev.v[2] += v2;
      ev.v[3] += v3;
      ev.v[4] += v4;
      ev.v[5] += v5;
    }

    if (vflag_atom) {
      const KK_ACC_FLOAT half = static_cast<KK_ACC_FLOAT>(0.5);
      a_vatom(i, 0) += half * v0;
      a_vatom(i, 1) += half * v1;
      a_vatom(i, 2) += half * v2;
      a_vatom(i, 3) += half * v3;
      a_vatom(i, 4) += half * v4;
      a_vatom(i, 5) += half * v5;

      a_vatom(j, 0) += half * v0;
      a_vatom(j, 1) += half * v1;
      a_vatom(j, 2) += half * v2;
      a_vatom(j, 3) += half * v3;
      a_vatom(j, 4) += half * v4;
      a_vatom(j, 5) += half * v5;
    }
  }
}

namespace LAMMPS_NS {
template class PairILPGrapheneHBNKokkos<LMPDeviceType>;
#ifdef LMP_KOKKOS_GPU
template class PairILPGrapheneHBNKokkos<LMPHostType>;
#endif
}    // namespace LAMMPS_NS
