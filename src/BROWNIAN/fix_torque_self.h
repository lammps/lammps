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
FixStyle(torque/self,FixTorqueSelf);
// clang-format on
#else

#ifndef LMP_FIX_TORQUE_SELF_H
#define LMP_FIX_TORQUE_SELF_H

#include "fix.h"

namespace LAMMPS_NS {

class FixTorqueSelf : public Fix {
 public:
  FixTorqueSelf(class LAMMPS *, int, char **);
  int setmask() override;
  void init() override;
  void setup(int) override;
  void post_force(int) override;
  void post_force_respa(int, int, int) override;

 private:
  int mode;            // DIPOLE: fixed lab frame axis, QUAT: body frame axis
  double magnitude;    // torque magnitude (sign selects the handedness)
  double axis[3];      // unit vector of the torque axis
  int ilevel_respa;    // rRESPA level at which the torque is applied
  class AtomVecEllipsoid *avec;

  void post_force_dipole();
  void post_force_quat();
};

}    // namespace LAMMPS_NS
#endif
#endif
