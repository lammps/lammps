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

#ifdef FIX_CLASS
// clang-format off
FixStyle(propel/quorum,FixPropelQuorum);
// clang-format on
#else

#ifndef LMP_FIX_PROPEL_QUORUM_H
#define LMP_FIX_PROPEL_QUORUM_H

#include "fix.h"

namespace LAMMPS_NS {

class FixPropelQuorum : public Fix {
 public:
  FixPropelQuorum(class LAMMPS *, int, char **);
  ~FixPropelQuorum() override;
  int setmask() override;
  void init() override;
  void init_list(int, class NeighList *) override;
  void setup(int) override;
  void post_force(int) override;
  void post_force_respa(int, int, int) override;

  void grow_arrays(int) override;
  void copy_arrays(int, int, int) override;
  int pack_exchange(int, double *) override;
  int unpack_exchange(int, double *) override;
  double memory_usage() override;

 protected:
  int mode;                   // per-atom property that stores the orientation
  int law;                    // speed law v(rho)
  int kernel;                 // kernel used for the local density
  int selfflag;               // 1 if atom i contributes to its own density
  int sensebit;               // bitmask of the group of atoms that are counted
  double magnitude;           // propulsion force at zero density
  double cutoff, cutsq;       // kernel radius and its square
  double offset;              // distance of the sensing point along the orientation
  double par1, par2, par3;    // parameters of the speed law
  double knorm;               // kernel normalization 1/Z
  double sx, sy, sz;          // body-frame propulsion direction for quat mode
  int ilevel_respa;
  char *idsense;    // ID of the sense group, or null for the fix group

  double **density;    // per-atom output: local density, speed factor
  class AtomVecEllipsoid *avec;
  class NeighList *list;

  double kernel_value(double) const;
  double speed_factor(double) const;
  void orientation(int, double *) const;
};

}    // namespace LAMMPS_NS
#endif
#endif
