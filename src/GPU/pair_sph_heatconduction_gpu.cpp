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
   Contributing author: Trung Dac Nguyen (U Chicago)
------------------------------------------------------------------------- */

#include "pair_sph_heatconduction_gpu.h"

#include "atom.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "gpu_extra.h"
#include "info.h"
#include "lammps_gpu.h"
#include "neigh_list.h"
#include "neighbor.h"
#include "suffix.h"

#include <cmath>

using namespace LAMMPS_NS;
using namespace LAMMPS_GPU;


/* ---------------------------------------------------------------------- */

PairSPHHeatConductionGPU::PairSPHHeatConductionGPU(LAMMPS *lmp) :
  PairSPHHeatConduction(lmp), gpu_mode(GPU_FORCE)
{
  dE_pinned = nullptr;
  respa_enable = 0;
  reinitflag = 0;
  suffix_flag |= Suffix::GPU;
  GPU_EXTRA::gpu_ready(lmp->modify, lmp->error);
  if (!atom->vest)
    error->all(FLERR,
               "Pair sph/heatconduction/gpu requires atom attribute vest, e.g. in atom_style sph");
}

/* ----------------------------------------------------------------------
   free all arrays
------------------------------------------------------------------------- */

PairSPHHeatConductionGPU::~PairSPHHeatConductionGPU()
{
  sph_heatconduction_gpu_clear();
}

/* ---------------------------------------------------------------------- */

void PairSPHHeatConductionGPU::compute(int eflag, int vflag)
{
  ev_init(eflag, vflag);

  int nall = atom->nlocal + atom->nghost;
  int inum;

  bool success = true;
  int *ilist, *numneigh, **firstneigh;

  double *rho = atom->rho;
  double *esph = atom->esph;
  sph_heatconduction_gpu_get_extra_data(rho, esph);

  if (gpu_mode != GPU_FORCE) {
    double sublo[3], subhi[3];
    if (domain->triclinic == 0) {
      sublo[0] = domain->sublo[0];
      sublo[1] = domain->sublo[1];
      sublo[2] = domain->sublo[2];
      subhi[0] = domain->subhi[0];
      subhi[1] = domain->subhi[1];
      subhi[2] = domain->subhi[2];
    } else {
      domain->bbox(domain->sublo_lamda, domain->subhi_lamda, sublo, subhi);
    }
    inum = atom->nlocal;
    firstneigh = sph_heatconduction_gpu_compute_n(
        neighbor->ago, inum, nall, atom->x, atom->type,
        sublo, subhi, atom->tag, atom->nspecial, atom->special, eflag, vflag,
        eflag_atom, vflag_atom, &ilist, &numneigh,
        success, atom->vest);
  } else {
    inum = list->inum;
    ilist = list->ilist;
    numneigh = list->numneigh;
    firstneigh = list->firstneigh;
    sph_heatconduction_gpu_compute(neighbor->ago, inum, nall, atom->x, atom->type,
                       ilist, numneigh, firstneigh, eflag, vflag,
                       eflag_atom, vflag_atom, success,
                       atom->tag, atom->vest);
  }
  if (!success) error->one(FLERR, "Insufficient memory on accelerator");

  // get the drho and dE from device

  double *desph = atom->desph;
  sph_heatconduction_gpu_update_dE(&dE_pinned);

  int nlocal = atom->nlocal;
  if (acc_float) {
    auto *dE_ptr = (float *)dE_pinned;
    for (int i = 0; i < nlocal; i++) {
      desph[i] = dE_ptr[i];
    }

  } else {
    auto *dE_ptr = (double *)dE_pinned;
    for (int i = 0; i < nlocal; i++) {
      desph[i] = dE_ptr[i];
    }
  }

  if (atom->molecular != Atom::ATOMIC && neighbor->ago == 0)
    neighbor->build_topology();
}

/* ----------------------------------------------------------------------
   init specific to this pair style
------------------------------------------------------------------------- */

void PairSPHHeatConductionGPU::init_style()
{

  // Repeat cutsq calculation because done after call to init_style
  double maxcut = -1.0;
  double mcut;
  for (int i = 1; i <= atom->ntypes; i++) {
    for (int j = i; j <= atom->ntypes; j++) {
      if (setflag[i][j] != 0 || (setflag[i][i] != 0 && setflag[j][j] != 0)) {
        mcut = init_one(i, j);
        mcut *= mcut;
        if (mcut > maxcut) maxcut = mcut;
        cutsq[i][j] = cutsq[j][i] = mcut;
      } else
        cutsq[i][j] = cutsq[j][i] = 0.0;
    }
  }
  double cell_size = sqrt(maxcut) + neighbor->skin;

  int maxspecial = 0;
  if (atom->molecular != Atom::ATOMIC) maxspecial = atom->maxspecial;
  int mnf = 5e-2 * neighbor->oneatom;
  int success =
      sph_heatconduction_gpu_init(atom->ntypes + 1, cutsq, cut, alpha, atom->mass,
                      domain->dimension, force->special_lj, atom->nlocal,
                      atom->nlocal + atom->nghost,
                      mnf, maxspecial, cell_size, gpu_mode, screen);
  GPU_EXTRA::check_flag(success, error, world);

  acc_float = Info::has_accelerator_feature("GPU", "precision", "single");

  if (gpu_mode == GPU_FORCE) neighbor->add_request(this, NeighConst::REQ_FULL);
}

/* ---------------------------------------------------------------------- */

double PairSPHHeatConductionGPU::memory_usage()
{
  double bytes = Pair::memory_usage();
  return bytes + sph_heatconduction_gpu_bytes();
}
