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

#ifndef LMP_KSPACE_GRAV_EXTRA_H
#define LMP_KSPACE_GRAV_EXTRA_H

#include <mpi.h>

namespace LAMMPS_NS {
class Atom;
class LAMMPS;
class Memory;

// Functions shared by the KSpace styles for Newtonian gravity, which
// derive from a Coulomb solver and use the per-atom masses as the
// source strengths, see kspace_grav_extra.cpp

namespace KSpaceGravExtra {
  double gconst_from_pair(LAMMPS *);
  double *update_masses(Atom *, Memory *, double *&, int &);
  void mass_sums(const double *, int, MPI_Comm, double &, double &);
  void background_virial(double, double, const double *, int, int, int, double *, double **);
}    // namespace KSpaceGravExtra
}    // namespace LAMMPS_NS

#endif
