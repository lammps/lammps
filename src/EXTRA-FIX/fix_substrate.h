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
FixStyle(substrate,FixSubstrate);
// clang-format on
#else

#ifndef LMP_FIX_SUBSTRATE_H
#define LMP_FIX_SUBSTRATE_H

#include "fix.h"

namespace LAMMPS_NS {

class FixSubstrate : public Fix {
 public:
  FixSubstrate(class LAMMPS *, int, char **);
  ~FixSubstrate() override;

  int setmask() override;
  void init() override;
  void setup(int) override;
  void min_setup(int) override;
  void setup_pre_reverse(int, int) override;
  void pre_reverse(int, int) override;
  void min_pre_reverse(int, int) override;
  void post_force(int) override;
  void post_force_respa(int, int, int) override;
  void min_post_force(int) override;
  double compute_scalar() override;
  double compute_vector(int) override;
  double memory_usage() override;

  // potential and lab-frame force of one point (x,y)
  void evaluate(double x, double y, double &e, double &fx, double &fy) const;

 protected:
  enum { PLANEWAVE, GAUSS };
  int style;

  // frame: V(r) = V_frame( R(-angle) (r - origin) )
  double origin[2], angle, cosa, sina;

  // planewave: V_frame(u) = sum_j amp_j cos(G_j . u + phase_j), G_j = (kx_j, ky_j)
  std::vector<double> amp, kx, ky, phase;

  // gauss: V_frame(u) = -v0 sum_{n1,n2} sum_k w(|u - n1 a1 - n2 a2 - b_k|), b_k = (bx_k, by_k)
  double v0, sigma, rcut, rin, rcutsq;
  double a1[2], a2[2], ainv[2][2], h1, h2;    // h1, h2 = spacing of the lines f1, f2 = const
  std::vector<double> bx, by;

  double foriginal[4], foriginal_all[4];
  int force_flag;
  int ilevel_respa;
  int eflag_caller;

  int nmax;           // allocated length of sarray
  double **sarray;    // per-atom output: substrate energy, fx, fy (0 for atoms outside the group)

  void eval_planewave(double, double, double &, double &, double &) const;
  void eval_gauss(double, double, double &, double &, double &) const;
  void check_commensurate();
};

}    // namespace LAMMPS_NS

#endif
#endif
