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

#ifdef COMPUTE_CLASS

// clang-format off
ComputeStyle(frenkel,ComputeFrenkel)
// clang-format on

#else

#ifndef LMP_COMPUTE_FRENKEL_H
#define LMP_COMPUTE_FRENKEL_H

#include "compute.h"

#include <functional>
#include <unordered_map>

namespace LAMMPS_NS {

class ComputeFrenkel : public Compute {
 public:
  ComputeFrenkel(class LAMMPS *, int, char **);
  ~ComputeFrenkel() override;

  void init() override;
  int pack_reverse_comm(int, int, double *) override;
  void unpack_reverse_comm(int, int *, double *) override;

  void compute_vector() override;
  void compute_array() override;
  void compute_peratom() override;
  void compute_local() override;
  int compute_image(int *&, double **&) override;
  double memory_usage() override;

 private:
  // graphics-object output for "dump image ... compute <ID> ...":
  // one sphere per defect cluster (vacancy or interstitial)
  int *image_objvec;
  double **image_objarray;
  int image_nmax;

  class Region *region;
  std::string idregion;
  std::string sitefile;
  bool rescale;

  double *mindist;
  double *site_mindist;
  int *noccupants;
  tagint **occupant_tag;
  int nnormal;                // number of Wigner-Seitz cell normals per basis site
  double **normal;            // normals of all basis sites in box units, with their squared length
  int *site_basis;            // basis site of the reference lattice for each local site
  double ws_scale[3];         // stretch of the reference sites with rescale yes
  double dr_vac, dr_int;      // cluster connection distances in units of dnn
  double dnn;                 // nearest neighbor distance of the reference lattice
  double cut_vac, cut_int;    // the same connection distances in distance units
  double cutoff, binwidth;    // derived search and binning cutoff
  int nlatsites, nlatghosts;
  bigint nlatsites_all;    // total number of reference sites on all processes
  int warn_vacancies;      // 1 while the plausibility check is still pending
  double **latsites;
  double **latsites0;
  tagint *site_tag;
  tagint first_local_tag;
  int nlatbins[4];
  double binlo[3], binsize[3];    // origin and width of the bins, in the coordinates of box2bin()
  int ****latbins;
  std::vector<std::vector<tagint>> nlist;         // per-site neighbor lists
  std::unordered_map<tagint, int> ghost_index;    // ghost site tag -> local ghost index
  std::vector<int> ghost_procs;                   // ranks of the adjacent subdomains
  std::vector<int> ghost_send_counts;             // owned sites mirrored onto ghost_procs[i]
  std::vector<int> ghost_recv_counts;             // ghosts held from ghost_procs[i] (this pass)
  tagint *clusterID;                              // Per-site vector
  std::vector<int> cluster_size;                  // Negative => vacancy; positive => interstitial
  std::vector<int> cluster_nsites;                // Number of sites involved in cluster
  double **cluster_center;                        // Geometric center of cluster in x,y,z
  int noccupied;
  tagint *occupied_cluster_ID;          // Per-cluster vector, length noccupied
  double old_boxlo[3], old_boxhi[3];    // box the reference sites were created for
  double bin_boxlo[3], bin_boxhi[3];    // box the site bins were built for
  double bin_tilt[3];                   // tilt factors of the box the site bins were built for

  bigint invoked_find_defects;
  bigint invoked_find_clusters;

  double nearest_neighbor_distance();
  void update_cutoffs(double);
  void create_lattice_sites();
  void put_sites_in_bins();
  int site_tag2index(tagint);
  void build_ghost_procs();
  void exchange_lattice_ghosts();
  int push_ghost_labels_to_owners();
  void exchange_one(const std::function<void *(int)> &, const std::function<void *(int)> &,
                    const std::vector<int> &, const std::vector<int> &, const std::vector<int> &,
                    int, MPI_Datatype, int);
  int closest_basis_site(const double *);
  void construct_WS_cell();
  int owner_site(int, int);
  int local_site_at(const double *, double);
  void find_defects();
  void find_clusters();
  void find_occupied_clusters();
  int clusterID2occupied_index(tagint);
  bool center_in_subdomain(const double *) const;
  void box2bin(const double *, double *) const;
  void cutoff2bin(double, double *) const;
  void ghost_image(double *) const;
  void find_closest_bin(const double *, int &, int &, int &);
  void bin_pbc(int &, int &, int &);
  bool tag_is_already_in_occupancy_list(tagint, int);
  int next_free_occupant_tag_index(int, int);
  template <typename TYPE> void reallocate_array(TYPE **&, int, int, int, int);
  template <typename TYPE> void reallocate_array(TYPE ***&, int, int, int, int, int, int);
  void construct_site_nlists();
  void rescale_lattice_sites();

  int process_neighbor(int, int, int);
};    // end class ComputeFrenkel
}    // namespace LAMMPS_NS

#endif
#endif
