/* ----------------------------------------------------------------------
 *
 *                    *** Smooth Mach Dynamics ***
 *
 * This file is part of the MACHDYN package for LAMMPS.
 * Copyright (2014) Georg C. Ganzenmueller, georg.ganzenmueller@emi.fhg.de
 * Fraunhofer Ernst-Mach Institute for High-Speed Dynamics, EMI,
 * Eckerstrasse 4, D-79104 Freiburg i.Br, Germany.
 *
 * ----------------------------------------------------------------------- */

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

#include "compute_smd_ulsph_strain.h"

#include "atom.h"
#include "comm.h"
#include "error.h"
#include "memory.h"
#include "modify.h"
#include "update.h"

#include <cstring>

using namespace std;
using namespace LAMMPS_NS;

/* ---------------------------------------------------------------------- */

ComputeSMDULSPHstrain::ComputeSMDULSPHstrain(LAMMPS *lmp, int narg, char **arg) :
    Compute(lmp, narg, arg)
{
  if (narg != 3) error->all(FLERR, "Illegal compute smd/ulsph/strain command");
  if (!atom->smd_data_9) error->all(FLERR, "Compute smd/ulsph/strain requires atom style smd");

  peratom_flag = 1;
  size_peratom_cols = 6;

  nmax = 0;
  strainVector = nullptr;
}

/* ---------------------------------------------------------------------- */

ComputeSMDULSPHstrain::~ComputeSMDULSPHstrain()
{
  memory->sfree(strainVector);
}

/* ---------------------------------------------------------------------- */

void ComputeSMDULSPHstrain::init()
{

  if ((comm->me == 0) && (modify->get_compute_by_style("^smd/ulsph/strain$").size() > 1))
    error->warning(FLERR, "More than one compute {}", style);
}

/* ---------------------------------------------------------------------- */

void ComputeSMDULSPHstrain::compute_peratom()
{
  double **atom_data9 =
      atom->smd_data_9;    // ULSPH strain is stored in the first 6 entries of this data field

  invoked_peratom = update->ntimestep;

  // grow vector array if necessary

  if (atom->nmax > nmax) {
    memory->destroy(strainVector);
    nmax = atom->nmax;
    memory->create(strainVector, nmax, size_peratom_cols, "smd/ulsph/strain:strainVector");
    array_atom = strainVector;
  }

  int *mask = atom->mask;
  int nlocal = atom->nlocal;

  for (int i = 0; i < nlocal; i++) {
    if (mask[i] & groupbit) {

      strainVector[i][0] = atom_data9[i][0];
      strainVector[i][1] = atom_data9[i][1];
      strainVector[i][2] = atom_data9[i][2];
      strainVector[i][3] = atom_data9[i][3];
      strainVector[i][4] = atom_data9[i][4];
      strainVector[i][5] = atom_data9[i][5];
    } else {
      for (int j = 0; j < size_peratom_cols; j++) { strainVector[i][j] = 0.0; }
    }
  }
}

/* ----------------------------------------------------------------------
 memory usage of local atom-based array
 ------------------------------------------------------------------------- */

double ComputeSMDULSPHstrain::memory_usage()
{
  double bytes = (double) size_peratom_cols * nmax * sizeof(double);
  return bytes;
}
