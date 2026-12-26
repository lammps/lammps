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
FixStyle(NEIGH_HISTORY,FixNeighHistory);
// clang-format on
#else

#ifndef LMP_FIX_NEIGH_HISTORY_H
#define LMP_FIX_NEIGH_HISTORY_H

#include "fix.h"

namespace LAMMPS_NS {

class FixNeighHistory : public Fix {
 public:
  int nlocal_neigh;            // nlocal at last time neigh list was built
  int nall_neigh;              // ditto for nlocal+nghost
  int use_bit_flag;            // flag whether this fix uses the extra bit in the nlist
  int **firstflag;             // ptr to each atom's neighbor flag
  double **firstvalue;         // ptr to each atom's values
  class Pair *pair;            // ptr to pair style that uses neighbor history
  class NeighList *otherlist;  // ptr to list if not using a pair style

  FixNeighHistory(class LAMMPS *, int, char **);
  ~FixNeighHistory() override;
  int setmask() override;
  void init() override;
  void setup_pre_neighbor() override;
  void setup_post_neighbor() override;
  void pre_exchange() final;
  void min_pre_exchange() override;
  void pre_neighbor() override;
  void min_pre_neighbor() override;
  void post_neighbor() final;
  void min_post_neighbor() override;
  void pre_force(int) override;
  void pre_force_respa(int, int, int) override;
  void min_pre_force(int) override;
  void post_run() override;

  double memory_usage() override;
  void grow_arrays(int) override;
  void copy_arrays(int, int, int) override;
  void set_arrays(int) override;

  int pack_reverse_comm_size(int, int) override;
  int pack_reverse_comm(int, int, double *) override;
  void unpack_reverse_comm(int, int *, double *) override;
  int pack_exchange(int, double *) override;
  int unpack_exchange(int, double *) override;
  void write_restart(FILE *) override;
  int pack_restart(int, double *) override;
  void unpack_restart(int, int) override;
  int size_restart(int) override;
  int maxsize_restart() override;

  [[nodiscard]] int get_dnum() const { return dnum; }
  [[nodiscard]] int get_maxpartner() const { return maxpartner; }
  [[nodiscard]] int *get_npartner() const { return npartner; }
  [[nodiscard]] tagint **get_partner() const { return partner; }
  [[nodiscard]] double **get_valuepartner() const { return valuepartner; }
  [[nodiscard]] MyPage<tagint> *get_ipage_atom() const { return ipage_atom; }
  [[nodiscard]] MyPage<double> *get_dpage_atom() const { return dpage_atom; }

 protected:
  int newton_pair;        // same as force setting
  int dnum, dnumbytes;    // dnum = # of values per neighbor
  int onesided;           // 1 for line/tri history, else 0
  int surface_global;     // 1 for surface/global, else 0

  int maxatom;     // max size of firstflag and firstvalue
  int commflag;    // mode of reverse comm to get ghost info
  double *zeroes;

  // per-atom data structures
  // partners = flagged neighbors of an atom

  int *npartner;            // # of partners of each atom
  tagint **partner;         // global atom IDs for the partners
  double **valuepartner;    // values for the partners
  int maxpartner;           // max # of partners for any of my atoms
  int latest_history;       // LATEST_ATOM or LATEST_NEIGHBOR: which copy of the history is the
                            //   most recent (both may be equal) and must be preserved
  int nlist_processed;      // 1 if the history was already restored into the current neighbor list

  // per-atom data structs pointed to by partner & valuepartner

  int pgsize, oneatom;           // copy of settings in Neighbor
  MyPage<tagint> *ipage_atom;    // pages of partner atom IDs
  MyPage<double> *dpage_atom;    // pages of partner values

  // per-neighbor data structs pointed to by firstflag & firstvalue

  MyPage<int> *ipage_neigh;       // pages of local atom indices
  MyPage<double> *dpage_neigh;    // pages of partner values

  virtual void pre_exchange_onesided();
  virtual void pre_exchange_newton();
  virtual void pre_exchange_no_newton();
  virtual void restore_history();
  void allocate_pages();

  // Shift by HISTBITS and check the first bit
  [[nodiscard]] int histmask(int j) const { return j >> HISTBITS & 1; }

  enum { DEFAULT, NPARTNER, PERPARTNER };
  enum { LATEST_ATOM, LATEST_NEIGHBOR };
};

}    // namespace LAMMPS_NS

#endif
#endif
