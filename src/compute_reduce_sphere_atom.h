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

/* ----------------------------------------------------------------------
   compute reduce/sphere/atom
   Spatial (neighbor-sphere) sum or average of arbitrary per-atom
   quantities. Modeled on compute ave/sphere/atom (S. Moore) and
   fix ave/atom / compute reduce for input handling.
------------------------------------------------------------------------- */

#ifdef COMPUTE_CLASS
// clang-format off
ComputeStyle(reduce/sphere/atom,ComputeReduceSphereAtom);
// clang-format on
#else

#ifndef LMP_COMPUTE_REDUCE_SPHERE_ATOM_H
#define LMP_COMPUTE_REDUCE_SPHERE_ATOM_H

#include "compute.h"

#include <string>
#include <vector>

namespace LAMMPS_NS {

class ComputeReduceSphereAtom : public Compute {
 public:
  ComputeReduceSphereAtom(class LAMMPS *, int, char **);
  ~ComputeReduceSphereAtom() override;
  void init() override;
  void init_list(int, class NeighList *) override;
  void compute_peratom() override;
  int pack_forward_comm(int, int *, double *, int, int *) override;
  void unpack_forward_comm(int, int, double *) override;
  double memory_usage() override;

 protected:
  enum { SUM, AVE };

  struct value_t {
    int which;         // COMPUTE, FIX, VARIABLE, DNAME, INAME
    int argindex;      // 1-based column index for arrays, 0 for vectors
    int iarg;          // argument index in original argument list
    std::string id;    // compute/fix/variable/custom-property name
    union {
      class Compute *c;
      class Fix *f;
      int v;           // variable index or custom property index
    } val;
  };
  std::vector<value_t> values;
  int nvalues;

  int mode;            // SUM or AVE
  int selfflag;        // 1 = include central atom itself
  int nbgroup;         // group index of atoms allowed to contribute as neighbors
  int nbgroupbit;
  std::string nbgroup_id;

  int nmax;
  double cutoff, cutsq;
  class NeighList *list;

  double **inval;      // per-atom input values (owned + ghost), nmax x nvalues
  double *varatom;     // scratch for atom-style variables
  double **result;     // per-atom output, nmax x nvalues

  void gather_inputs();
  void lookup_inputs(int);
};

}    // namespace LAMMPS_NS

#endif
#endif
