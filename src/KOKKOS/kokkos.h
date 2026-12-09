// clang-format off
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

#ifndef KOKKOS_LMP_H
#define KOKKOS_LMP_H

#include "pointers.h"
#include "kokkos_type.h"
#include "pair_kokkos.h"

#include <functional>

namespace LAMMPS_NS {

class KokkosLMP : protected Pointers {
 public:
  int kokkos_exists;
  int neighflag;
  int neighflag_qeq;
  int neighflag_qeq_set;
  int exchange_comm_legacy;
  int forward_comm_legacy;
  int reverse_comm_legacy;
  int forward_pair_comm_legacy;
  int reverse_pair_comm_legacy;
  int forward_fix_comm_legacy;
  int reverse_fix_comm_legacy;
  int forward_compute_comm_legacy;
  int sort_legacy;
  int atom_map_legacy;
  int exchange_comm_on_host;
  int forward_comm_on_host;
  int reverse_comm_on_host;
  int exchange_comm_changed;
  int forward_comm_changed;
  int reverse_comm_changed;
  int forward_pair_comm_changed;
  int reverse_pair_comm_changed;
  int forward_fix_comm_changed;
  int reverse_fix_comm_changed;
  int forward_compute_comm_changed;
  int sort_changed;
  int atom_map_changed;
  int nthreads,ngpus;
  int kk_fp32;
  int auto_sync;
  int gpu_aware_flag;
  int neigh_thread;
  int neigh_thread_set;
  int neigh_transpose;
  int pair_compact;        // 1 = use the compacted force kernel of styles that offer one,
                           // 2 = with the cluster-pair neighbor list
  double cluster_delta;    // inner-list buffer of the cluster-pair list (distance units),
                           // 0.0 = one third of the neighbor skin
  int pair_async;          // 1 = run it on a second device stream during verlet/kk runs
  int pair_async_allowed;  // set by VerletKokkos around the pair compute of a run step
  std::function<void()> pair_async_join;    // set by a pair style that left its kernel running
  int newtonflag;
  int allow_overlap;
  double binsize;
  int threads_per_atom;
  int threads_per_atom_set;
  int pair_team_size;
  int pair_team_size_set;
  int nbin_atoms_per_bin;
  int nbin_atoms_per_bin_set;
  int nbor_chunk_size;
  int nbor_chunk_size_set;
  int bond_chunk_size;
  int bond_chunk_size_set;
  int autotuning;
  int perf_nsamples;
  int perf_mode;
  double perf_rel_tol;

  static int is_finalized;
  static int init_ngpus;

  KokkosLMP(class LAMMPS *, int, char **);

  static void initialize(const Kokkos::InitializationSettings&, Error *);
  static void finalize();
  void accelerator(int, char **);
  void newton_check();
  void respa_check();
  bigint neigh_count(int);

  // warn (on rank 0) when a KOKKOS-enabled style relies on an internal helper
  // compute that is not itself a KOKKOS style, which forces a host/device sync
  // every step.  Detected via the compute's kokkosable member.  No-op when the
  // compute is null or already kokkosable.
  static void warn_nonkokkos_compute(class LAMMPS *, const std::string &parentstyle,
                                     class Compute *, const std::string &role);

  template<class DeviceType>
  int need_dup(int qeq_flag = 0)
  {
    int value = 0;
    int neighflag = this->neighflag;
    if (qeq_flag) neighflag = this->neighflag_qeq;

    if (neighflag == HALFTHREAD)
      value = std::is_same_v<NeedDup_v<HALFTHREAD,DeviceType>,Kokkos::Experimental::ScatterDuplicated>;

    return value;
  }

 private:
  static void my_signal_handler(int);
};

}

#endif

