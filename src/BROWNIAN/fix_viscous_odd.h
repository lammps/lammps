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
FixStyle(viscous/odd,FixViscousOdd);
// clang-format on
#else

#ifndef LMP_FIX_VISCOUS_ODD_H
#define LMP_FIX_VISCOUS_ODD_H

#include "fix.h"

namespace LAMMPS_NS {

class FixViscousOdd : public Fix {
 public:
  FixViscousOdd(class LAMMPS *, int, char **);
  int setmask() override;
  void init() override;
  void setup(int) override;
  void post_force(int) override;
  void post_force_respa(int, int, int) override;

 private:
  int mode;            // VELOCITY: odd friction, MOBILITY: odd mobility
  int spinflag;        // 1 if the axis is the angular velocity of each particle
  double kappa;        // strength of the odd (transverse) response
  double axis[3];      // unit vector of the fixed odd axis
  int ilevel_respa;    // rRESPA level at which the force is applied
};

}    // namespace LAMMPS_NS
#endif
#endif
