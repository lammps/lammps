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

#ifdef INTEGRATE_CLASS
// clang-format off
IntegrateStyle(respa/kk,RespaKokkos);
IntegrateStyle(respa/kk/device,RespaKokkos);
IntegrateStyle(respa/kk/host,RespaKokkos);
// clang-format on
#else

// clang-format off
#ifndef LMP_RESPA_KOKKOS_H
#define LMP_RESPA_KOKKOS_H

#include "respa.h"

namespace LAMMPS_NS {

class FixRespaKokkos;

// run_style respa with the forces of every level kept on the device:
// same levels, loops and force order as Respa, with the per-level copies,
// sums and the force clearing done by device kernels and the forces
// migrating with the atoms in FixRespaKokkos

class RespaKokkos : public Respa {
 public:
  RespaKokkos(class LAMMPS *, int, char **);

  void init() override;
  void run(int) override;
  void force_clear() override;

  void copy_f_flevel(int) override;
  void copy_flevel_f(int) override;
  void sum_flevel_f() override;    // public: CUDA device lambda inside

 protected:
  class AtomKokkos *atomKK;
  FixRespaKokkos *fix_respa_kk;    // same object as fix_respa

  void add_fix_respa() override;
  void setup_fixes() override;
  void compute_level(int, int) override;
  template<class Style> void compute_style(Style *);
};
}

#endif
#endif
