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
PairStyle(hippo/gpu,PairHippoGPU);
// clang-format on
#else

#ifndef LMP_PAIR_HIPPO_GPU_H
#define LMP_PAIR_HIPPO_GPU_H

#include "pair_amoeba.h"

#include <vector>

namespace LAMMPS_NS {

class PairHippoGPU : public PairAmoeba {
 public:
  PairHippoGPU(LAMMPS *lmp);
  ~PairHippoGPU() override;
  void compute(int, int) override;
  void init_style() override;
  double memory_usage() override;

  enum { GPU_FORCE, GPU_NEIGH, GPU_HYB_NEIGH };

  void induce() override;

  void repulsion() override;
  void dispersion_real() override;
  void multipole_real() override;
  void udirect2b(double **, double **) override;
  void umutual1(double **, double **) override;
  void fphi_uind(FFT_SCALAR ****, double **, double **, double **) override;
  void umutual2b(double **, double **) override;
  void ufield0c(double **, double **) override;
  void polar_real() override;
  void charge_transfer() override;
  void dispersion_kspace() override;
  void rotate_multipoles() override;
  void comm_induced() override;
  void multipole_self() override;
  void multipole_kspace() override;
  void multipole_grid(double *) override;
  void polar_kspace() override;
  void polar_self() override;
  void polar_grid() override;
  void polar_grid_virial(double *) override;

 private:
  int gpu_mode;
  void *tq_pinned;
  void *fieldp_pinned;
  bool acc_float;

  bool gpu_hal_ready;
  bool gpu_repulsion_ready;
  bool gpu_dispersion_real_ready;
  bool gpu_multipole_real_ready;
  bool gpu_udirect2b_ready;
  bool gpu_umutual1_ready;
  bool gpu_fphi_uind_ready;
  bool gpu_umutual2b_ready;
  bool gpu_polar_real_ready;
  bool gpu_charge_transfer_ready;

  // reciprocal space solvers of the GPU library for a single MPI rank

  bool pme_ready;    // true if the B-splines of the electrostatic grids are only on the GPU
  std::vector<double> pme_frac;                  // position of the atoms between grid points
  std::vector<int> pme_igrid;                    // grid points of the atoms
  std::vector<double> pme_vfac;                  // virial pre-factors for the electrostatic grids
  int pme_vfac_version;
  std::vector<double> pme_dfac, pme_dvfac;       // pre-factors for the dispersion grid
  double pme_dfac_recip[3][3];
  int pme_dfac_version;

  void pme_atoms(const double *);
  void pme_virial_factors();
  void pme_disp_factors();
  void pme_virial(const double *, double *) const;
  void host_splines();

  // induced dipole solver of the GPU library for a single MPI rank

  std::vector<int> solver_owner;       // index of the owned atom for each atom
  bool solver_owner_current;           // false after reneighboring
  std::vector<double> solver_pol;      // polarizability of the owned atoms
  bool solver_owner_valid;             // true if all ghost atoms have an owned atom

  bool induce_gpu(int, int &, double &, double &);
  bool find_owners();

  // torques of all terms are collected on the GPU and converted to forces there

  bool torque_gpu;                     // true if this is done in the current step
  std::vector<int> torque_frame;       // atoms that define the local frame of each atom
  int torque_frame_version;            // increased when torque_frame has changed

  void torque_start();
  void torque_stop();
  void torque_to_force(void *, double *);

  // the multipoles are rotated to the global frame on the GPU, together with torque_gpu

  bool rpole_gpu;                      // true if this is done in the current step
  bool rpole_host;                     // true if rpole is set in the current step
  std::vector<double> local_mpole;     // multipoles in the local frame, pval, amtype, amgroup
  double mpole_self_energy;            // does not depend on the orientation of the multipoles
  double mpole_self_aewald;            // Ewald coefficient for mpole_self_energy
  int mpole_self_version;              // torque_frame_version for mpole_self_energy

  bool torque_possible();
  void host_multipoles();
  void host_multipoles_to_gpu();

  void udirect2b_cpu();

  template <class numtyp> void compute_force_from_torque(const numtyp *, double **, double *);
};

}    // namespace LAMMPS_NS
#endif
#endif
