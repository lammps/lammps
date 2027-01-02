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
PairStyle(gw/zbl,PairGWZBL);
// clang-format on
#else

#ifndef LMP_PAIR_GW_ZBL_H
#define LMP_PAIR_GW_ZBL_H

#include "pair_gw.h"

#include "math_special.h"
#include <cmath>

namespace LAMMPS_NS {

class PairGWZBL : public PairGW {
 public:
  PairGWZBL(class LAMMPS *);

  static constexpr int NPARAMS_PER_LINE = 21;

 protected:
  double global_a_0;          // Bohr radius for Coulomb repulsion
  double global_epsilon_0;    // permittivity of vacuum for Coulomb repulsion
  double global_e;            // proton charge (negative of electron charge)

  void read_file(char *) override;
  void repulsive(Param *, double, double &, int, double &) override;

  double gw_fa(double, Param *) override;
  double gw_fa_d(double, Param *) override;

  /* ----------------------------------------------------------------------
   Fermi-like smoothing function
------------------------------------------------------------------------- */

  [[nodiscard]] double F_fermi(double r, Param *param) const
  { return 1.0 / (1.0 + exp(-param->ZBLexpscale * (r - param->ZBLcut))); }

  /* ----------------------------------------------------------------------
   Fermi-like smoothing function derivative with respect to r
------------------------------------------------------------------------- */

  [[nodiscard]] double F_fermi_d(double r, Param *param) const
  {
    return param->ZBLexpscale * exp(-param->ZBLexpscale * (r - param->ZBLcut)) /
        MathSpecial::square(1.0 + exp(-param->ZBLexpscale * (r - param->ZBLcut)));
  }
};
}    // namespace LAMMPS_NS
#endif
#endif
