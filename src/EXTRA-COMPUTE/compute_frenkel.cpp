/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/ Sandia National Laboratories
   LAMMPS Development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   Contributing author:  Karl D. Hammond <hammondkd@missouri.edu>
                         University of Missouri, Columbia (USA), 2018

   Updated July 8, 2022 by the author.

   Refactored for inclusion into LAMMPS: June to August 2026
   to use dump local for writing out interstitials and vacancies
   and to use dump image for graphics: by Axel Kohlmeyer, Temple U
------------------------------------------------------------------------- */

#include "compute_frenkel.h"

#include "atom.h"
#include "citeme.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "graphics.h"
#include "lattice.h"
#include "math_const.h"
#include "memory.h"
#include "modify.h"
#include "neighbor.h"
#include "pair.h"
#include "region.h"
#include "text_file_reader.h"
#include "update.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <memory>

namespace {
constexpr int BIN_GROW_SIZE = 32;    // minimum number of sites per bin
constexpr int MAX_OCCUPANTS = 8;     // max number of occupants of one lattice site
constexpr double BIG = 1.0e20;
constexpr double SMALL = 1.0e-10;

// Default cluster connection distances, as multiples of the nearest neighbor
// distance of the reference lattice.  Expressed this way, one setting has the
// same meaning for every lattice: with the distances of the neighbor shells
// divided by the nearest neighbor distance being 1, 1.414, 1.732, 2.0 for both
// simple cubic and fcc lattices and 1, 1.155, 1.633, 1.915 for bcc lattices,
// 1.5 connects the first two neighbor shells and 1.82 the first three for all
// of them.  Interstitial configurations such as dumbbells are spatially more
// extended than vacancies, hence the larger default for the latter.
constexpr double DEFAULT_DRVAC = 1.5;
constexpr double DEFAULT_DRINT = 1.82;

// Lower bound for the binning and nearest site search cutoff, also as a multiple
// of the nearest neighbor distance.  Without it, small drvac or drint settings
// would shrink the bins so much that an atom no longer finds its reference site
// and would be counted as a vacancy.
constexpr double MIN_SEARCH_DISTANCE = 1.5;

// An atom closer to a face of a Wigner-Seitz cell than this fraction of the
// distance of the face from the site is considered to be on the face, i.e.
// equally close to both sites.  This is far above the rounding errors of
// the coordinates (relative to the box size), so that all processes agree on
// it, and far below any physically meaningful displacement.
constexpr double TIE_TOLERANCE = 1.0e-8;

// Maximum number of steps from one site to an equally close one when assigning
// an atom on a face of a Wigner-Seitz cell.  Each step goes to a site that comes
// earlier in the order of coordinates, so only a few are needed.
constexpr int MAX_SITE_STEPS = 16;

// Fraction of empty reference sites above which the analysis is almost certainly
// not measuring what the user intended, and a warning is printed.
constexpr double VACANCY_WARN_FRACTION = 0.2;

// Number of sites from a site file that MPI rank 0 reads and broadcasts at a time
constexpr int SITE_CHUNK = 1024;

// true if the site at the other side of the cell face with normal n comes before
// the center of the cell in the order of x, then y, then z coordinates
bool face_precedes(const double *n)
{
  const double eps = TIE_TOLERANCE * sqrt(n[3]);
  for (int d = 0; d < 3; ++d) {
    if (n[d] < -eps) return true;
    if (n[d] > eps) return false;
  }
  return false;
}

// true if face normal a comes before face normal b in the order of x, then y, then z
bool face_less(const double *a, const double *b)
{
  const double eps = TIE_TOLERANCE * sqrt(MAX(a[3], b[3]));
  for (int d = 0; d < 3; ++d) {
    if (a[d] < b[d] - eps) return true;
    if (a[d] > b[d] + eps) return false;
  }
  return false;
}

// small, fixed MPI message tags for the ghost-site exchange.  Using the MPI
// rank (or rank + n*nprocs) as a tag can exceed the guaranteed MPI_TAG_UB
// (>= 32767) on large runs; the source rank is already given to MPI_Irecv, so
// one constant tag per message type is sufficient and portable.
constexpr int TAG_COUNT = 0;
constexpr int TAG_SITE = 1;
constexpr int TAG_X = 2;
constexpr int TAG_OCCUP = 3;
constexpr int TAG_CLUST = 4;
constexpr int TAG_RTAG = 5;    // reverse (ghost -> owner) label push: site tags
constexpr int TAG_RCID = 6;    // reverse (ghost -> owner) label push: cluster IDs
}    // namespace

using namespace LAMMPS_NS;
using MathConst::MY_2PI;
using MathConst::MY_PI;

static const char cite_compute_frenkel_c[] =
    "compute_frenkel command: doi:10.1016/j.cpc.2019.106862\n\n"
    "@article{Hammond2020a,\n"
    "  author  = \"Hammond, Karl D.\",\n"
    "  title   = \"Parallel Point Defect Identification in Molecular Dynamics\n"
    "             Simulations Without Post-Processing: A Compute and Dump Style\n"
    "             for {LAMMPS}\",\n"
    "  journal = \"Computer Physics Communications\",\n"
    "  volume  = 247,\n"
    "  pages   = 106862,\n"
    "  doi     = 10.1016/j.cpc.2019.106862,\n"
    "  year    = 2020,\n"
    "}\n\n";

ComputeFrenkel::ComputeFrenkel(class LAMMPS *lmp, int narg, char **arg) :
    Compute(lmp, narg, arg), image_objvec(nullptr), image_objarray(nullptr), image_nmax(0),
    region(nullptr), rescale(false), mindist(nullptr), site_mindist(nullptr), noccupants(nullptr),
    occupant_tag(nullptr), nnormal(0), normal(nullptr), site_basis(nullptr),
    ws_scale{1.0, 1.0, 1.0}, nlatsites(0), nlatghosts(0), nlatsites_all(0), warn_vacancies(0),
    latsites(nullptr), latsites0(nullptr), site_tag(nullptr), first_local_tag(0),
    nlatbins{0, 0, 0, 0}, binlo{0.0, 0.0, 0.0}, binsize{1.0, 1.0, 1.0}, latbins(nullptr),
    clusterID(nullptr), cluster_center(nullptr), noccupied(0), occupied_cluster_ID(nullptr),
    old_boxlo{0.0, 0.0, 0.0}, old_boxhi{0.0, 0.0, 0.0}, bin_boxlo{0.0, 0.0, 0.0},
    bin_boxhi{0.0, 0.0, 0.0}, bin_tilt{0.0, 0.0, 0.0}, invoked_find_defects(-1),
    invoked_find_clusters(-1)
{
  if (narg < 3) utils::missing_cmd_args(FLERR, "compute frenkel", error);

  if (lmp->citeme) lmp->citeme->add(cite_compute_frenkel_c);

  // every atom must have an ID, and we need a lattice to define the reference sites
  if (!atom->tag_enable)
    error->all(FLERR, "Cannot use compute style frenkel unless atoms have IDs");
  if (!domain->lattice || domain->lattice->nbasis == 0)
    error->all(FLERR, "Use of compute style frenkel with undefined lattice");

  // base-class Compute settings
  comm_reverse = 1;
  vector_flag = array_flag = peratom_flag = local_flag = image_flag = 1;
  size_peratom_cols = 0;
  size_local_rows = 0;
  size_local_cols = 5;     // cluster tag, cluster size, x, y, z
  size_vector = 3;         // vacancies (0), interstitials (1), irregulars (2)
  size_array_rows = 2;     // vacancies and interstitials
  size_array_cols = 20;    // clusters larger than this are counted in the last column
  extvector = 0;
  extarray = 0;
  vector_atom = nullptr;
  array_local = nullptr;
  memory->create(vector, size_vector, "ComputeFrenkel:vector");
  memory->create(array, size_array_rows, size_array_cols, "ComputeFrenkel:array");

  // Cluster connection distances, in multiples of the nearest neighbor distance.
  // They are converted to distance units in init(), where the lattice is known
  // to be the one that will be used for generating the reference sites.
  dr_vac = DEFAULT_DRVAC;
  dr_int = DEFAULT_DRINT;
  dnn = cut_vac = cut_int = cutoff = binwidth = 0.0;

  // optional keyword/value pairs

  int iarg = 3;
  while (iarg < narg) {
    if (strcmp(arg[iarg], "drvac") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "compute frenkel drvac", error);
      dr_vac = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      if (dr_vac <= 0.0) error->all(FLERR, iarg + 1, "Compute frenkel drvac value must be > 0.0");
      iarg += 2;
    } else if (strcmp(arg[iarg], "drint") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "compute frenkel drint", error);
      dr_int = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      if (dr_int <= 0.0) error->all(FLERR, iarg + 1, "Compute frenkel drint value must be > 0.0");
      iarg += 2;
    } else if (strcmp(arg[iarg], "region") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "compute frenkel region", error);
      idregion.clear();
      if (strcmp(arg[iarg + 1], "none") != 0) {
        if (!domain->get_region_by_id(arg[iarg + 1]))
          error->all(FLERR, iarg + 1, "Region {} for compute frenkel doesn't exist", arg[iarg + 1]);
        idregion = arg[iarg + 1];
      }
      iarg += 2;
    } else if (strcmp(arg[iarg], "rescale") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "compute frenkel rescale", error);
      rescale = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "site_file") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "compute frenkel site_file", error);
      sitefile.clear();
      if (strcmp(arg[iarg + 1], "none") != 0) {
        sitefile = arg[iarg + 1];
        // the file is only read on MPI rank 0
        int readable = 0;
        if (comm->me == 0) readable = platform::file_is_readable(sitefile) ? 1 : 0;
        MPI_Bcast(&readable, 1, MPI_INT, 0, world);
        if (!readable)
          error->all(FLERR, iarg + 1, "Compute frenkel site file {} is not readable", sitefile);
      }
      iarg += 2;
    } else {
      error->all(FLERR, iarg, "Unknown compute frenkel keyword: {}", arg[iarg]);
    }
  }
}

/****************************************************************************/

ComputeFrenkel::~ComputeFrenkel()
{
  memory->destroy(vector);
  memory->destroy(array);
  memory->destroy(array_local);

  memory->destroy(latsites);
  memory->destroy(latsites0);
  memory->destroy(site_tag);
  memory->destroy(site_basis);
  memory->destroy(normal);
  memory->destroy(noccupants);
  memory->destroy(occupant_tag);
  memory->destroy(latbins);
  memory->destroy(mindist);
  memory->destroy(site_mindist);
  memory->destroy(clusterID);
  memory->destroy(cluster_center);
  memory->destroy(occupied_cluster_ID);
  memory->destroy(image_objvec);
  memory->destroy(image_objarray);
}

/****************************************************************************/

void ComputeFrenkel::init()
{
  // Note that invoked_vector and invoked_array are reset inside
  // modify->compute[]->init during the initialization routines.
  invoked_find_defects = -1;
  invoked_find_clusters = -1;
  ws_scale[0] = ws_scale[1] = ws_scale[2] = 1.0;

  // Make sure we have a way to generate lattice sites
  if (!domain->lattice)
    error->all(FLERR, Error::NOLASTLINE, "Use of compute style frenkel with undefined lattice");

  // look up the region pointer from its ID.  This must be done here and not in
  // the constructor, since the region may have been deleted and redefined.
  region = nullptr;
  if (!idregion.empty()) {
    region = domain->get_region_by_id(idregion);
    if (!region)
      error->all(FLERR, Error::NOLASTLINE, "Region {} for compute frenkel does not exist",
                 idregion);
  }

  // Unsupported cases: the reference sites do not follow a changing box tilt,
  // and the site-to-processor assignment and ghost-site exchange assume the
  // regular processor grid, which mid-run rebalancing or comm_style tiled break.
  if (rescale && domain->triclinic)
    error->all(FLERR, Error::NOLASTLINE,
               "Compute frenkel with rescale yes does not support triclinic simulation boxes; "
               "please contact the LAMMPS developers");
  if (comm->style == Comm::TILED)
    error->all(FLERR, Error::NOLASTLINE,
               "Compute frenkel is not compatible with comm_style tiled; "
               "please contact the LAMMPS developers");
  if (!modify->get_fix_by_style("^balance").empty())
    error->all(FLERR, Error::NOLASTLINE,
               "Compute frenkel is not compatible with fix balance; "
               "please contact the LAMMPS developers");

  // The reference sites follow a changing box only with rescale yes, and they
  // never follow a changing box shape.  Warn about both cases separately, so it
  // is clear which one applies (a changing shape implies a triclinic box, which
  // is rejected above when rescale is enabled).
  if (!rescale && (comm->me == 0)) {
    if (domain->box_change_size)
      error->warning(FLERR,
                     "The size of the simulation box changes during the run but compute "
                     "frenkel rescale is not enabled: the reference sites will not follow "
                     "the box");
    if (domain->box_change_shape)
      error->warning(FLERR,
                     "The shape of the simulation box changes during the run: the reference "
                     "sites of compute frenkel do not follow a shearing box");
  }

  // check the number of vacancies once per run, on the first invocation
  warn_vacancies = 1;

  // Convert the cluster connection distances to distance units.  This is done
  // here and not in the constructor, because the lattice command that defines
  // the reference sites may have been issued or changed in between.
  dnn = nearest_neighbor_distance();
  update_cutoffs(1.0);

  if (comm->me == 0)
    utils::logmesg(lmp,
                   "Compute {} nearest neighbor distance {:.6} with cluster connection "
                   "distances {:.6} for vacancies and {:.6} for interstitials\n",
                   id, dnn, cut_vac, cut_int);

  // Ghost atoms must reach at least one search cutoff beyond the subdomain or
  // defects near subdomain boundaries can be silently misidentified.  The
  // actual ghost range is not finalized until comm->setup() (after this), so
  // estimate it the way the neighbor/comm code will (pair cutoff + skin, or a
  // user-set comm cutoff), as compute rdf does.
  double ghostcut = comm->cutghostuser;
  if (force->pair) ghostcut = MAX(ghostcut, force->pair->cutforce + neighbor->skin);
  if ((comm->me == 0) && (comm->nprocs > 1) && (cutoff > ghostcut))
    error->warning(FLERR,
                   "Compute frenkel cutoff {} exceeds the communication cutoff {}; "
                   "use the comm_modify cutoff command to increase the ghost range",
                   cutoff, ghostcut);

  create_lattice_sites();
  put_sites_in_bins();

  // Initialize occupancy lists for all (local) sites
  memory->destroy(noccupants);
  memory->destroy(occupant_tag);
  memory->create(noccupants, nlatsites, "ComputeFrenkel:noccupants");
  memory->create(occupant_tag, nlatsites, MAX_OCCUPANTS, "ComputeFrenkel:occupant_tag");
  std::fill_n(noccupants, nlatsites, 0);
  std::fill_n(&occupant_tag[0][0], nlatsites * MAX_OCCUPANTS, tagint(-1));    // contiguous block

  construct_WS_cell();

  // Build neighbor list, which should never change until the sites do.  Note
  // ghost sites are deliberately NOT binned: the atom-to-site assignment in
  // find_defects must only ever pick a local site (occupancy is counted by the
  // owning rank).  Cross-boundary clusters still connect because each ghost
  // site's neighbor list (from its clamped edge bin) points back at the nearby
  // local sites, which find_clusters merges.
  exchange_lattice_ghosts();    // should skip occupancies until second one
  construct_site_nlists();
  // These two are redone every time find_defects() runs, so the initial pass
  // here is partly redundant; it is kept because it is a one-time setup cost
  // (negligible against the per-invocation defect search) and primes the ghost
  // sites and neighbor lists before the first compute call.

  // Store current box boundaries
  old_boxlo[0] = domain->boxlo[0];
  old_boxlo[1] = domain->boxlo[1];
  old_boxlo[2] = domain->boxlo[2];
  old_boxhi[0] = domain->boxhi[0];
  old_boxhi[1] = domain->boxhi[1];
  old_boxhi[2] = domain->boxhi[2];
}

/****************************************************************************/

int ComputeFrenkel::pack_reverse_comm(int n, int first, double *buf)
{
  int m, last;
  m = 0;
  last = first + n;
  for (int i = first; i < last; i++) buf[m++] = mindist[i];
  return m;
}

/****************************************************************************/

void ComputeFrenkel::unpack_reverse_comm(int n, int *list, double *buf)
{
  int j = 0, m = 0;
  double tmp;

  for (int i = 0; i < n; i++) {
    j = list[i];
    tmp = buf[m++];    // So that m doesn't get incremented TWICE
    mindist[j] = MIN(mindist[j], tmp);
  }
}

/****************************************************************************/

void ComputeFrenkel::find_defects()
{
  invoked_find_defects = update->ntimestep;

  rescale_lattice_sites();

  // The bins tile the (moving) subdomain, so when the box changes size or shape a
  // site drifts away from the bin it was stored in: with rescale yes because the
  // sites are moved, without it because the subdomain boundaries are.  Either way
  // the atom-to-site search would then scan a bin that no longer holds the nearby
  // sites and report false vacancies, so rebuild the bins whenever the box is no
  // longer the one they were built for.
  if ((domain->boxlo[0] != bin_boxlo[0]) || (domain->boxlo[1] != bin_boxlo[1]) ||
      (domain->boxlo[2] != bin_boxlo[2]) || (domain->boxhi[0] != bin_boxhi[0]) ||
      (domain->boxhi[1] != bin_boxhi[1]) || (domain->boxhi[2] != bin_boxhi[2]) ||
      (domain->xy != bin_tilt[0]) || (domain->xz != bin_tilt[1]) || (domain->yz != bin_tilt[2]))
    put_sites_in_bins();

  exchange_lattice_ghosts();    // In case sites are NOW close enough to exchange
  construct_site_nlists();

  // Allocate and zero out mindist, site_mindist, and noccupants
  memory->destroy(site_mindist);
  memory->create(site_mindist, nlatsites, "ComputeFrenkel:site_mindist");
  std::fill_n(noccupants, nlatsites, 0);
  std::fill_n(&occupant_tag[0][0], nlatsites * MAX_OCCUPANTS, tagint(-1));    // contiguous block
  std::fill_n(site_mindist, nlatsites, BIG);

  memory->destroy(mindist);
  memory->create(mindist, atom->nmax, "ComputeFrenkel:mindist");
  std::fill_n(mindist, atom->nmax, BIG);

  double cutsq = cutoff * cutoff;

  // Loop over all atoms and ghosts; atoms outside the compute group are
  // ignored and never counted as occupants of a lattice site
  for (int n = 0; n < atom->nlocal + atom->nghost; n++) {
    if (!(atom->mask[n] & groupbit)) continue;

    // Find closest lattice bin
    int ii, jj, kk;
    find_closest_bin(atom->x[n], ii, jj, kk);

    // Find closest site within this bin
    double drsq_min = BIG;
    int closest_site = -1;
    double dx, dy, dz, drsq;
    auto scan_bin = [&](int bi, int bj, int bk) {
      for (int m = 0; m < nlatbins[3]; m++) {
        int s = latbins[bi][bj][bk][m];
        if (s < 0) break;    // Reached end of list
        double *r_s = latsites[s];
        dx = r_s[0] - atom->x[n][0];
        dy = r_s[1] - atom->x[n][1];
        dz = r_s[2] - atom->x[n][2];
        // Apply periodic boundary conditions, if necessary
        domain->minimum_image(FLERR, dx, dy, dz);
        drsq = dx * dx + dy * dy + dz * dz;
        if (drsq < drsq_min && drsq <= cutsq) {
          drsq_min = drsq;
          closest_site = s;
        }
      }
    };
    scan_bin(ii, jj, kk);

    // The bin can hold no site within the cutoff, e.g. for an atom outside the
    // subdomain or near the boundary of a region, or for a lattice with few sites
    // per volume (e.g. diamond).  Then search the surrounding bins as well, or
    // the atom would not be assigned to any site.
    if (closest_site < 0) {
      for (int i = ii - 1; i <= ii + 1; i++)
        for (int j = jj - 1; j <= jj + 1; j++)
          for (int k = kk - 1; k <= kk + 1; k++) {
            int bi = i, bj = j, bk = k;
            bin_pbc(bi, bj, bk);
            scan_bin(bi, bj, bk);
          }
    }

    // Now loop over the neighbor list of that site, to find ghosts that
    // might be even closer (ghosts are not always in the right bin)
    if (closest_site >= 0) {
      int closest_site_before = closest_site;
      do {
        closest_site_before = closest_site;
        for (tagint t : nlist[closest_site]) {
          int s = site_tag2index(t);
          if (s < 0) continue;    // Reached end of list
          double *r_s = latsites[s];
          dx = r_s[0] - atom->x[n][0];
          dy = r_s[1] - atom->x[n][1];
          dz = r_s[2] - atom->x[n][2];
          // Apply periodic boundary conditions, if necessary
          domain->minimum_image(FLERR, dx, dy, dz);
          drsq = dx * dx + dy * dy + dz * dz;
          if (drsq < drsq_min && drsq <= cutsq) {
            drsq_min = drsq;
            closest_site = s;
            break;
          }
        }
      } while (closest_site != closest_site_before);
    }

    // If a nearby site was found on this process, set mindist
    // Otherwise, leave it set to BIG (implies it's on another process)
    if (closest_site < 0) {
      mindist[n] = BIG;
      continue;
    } else
      mindist[n] = sqrt(drsq_min);

    site_mindist[closest_site] = MIN(site_mindist[closest_site], mindist[n]);

    // Add the atom to the occupancy list of the site whose Wigner-Seitz cell
    // contains it (if it's not already in it).  That is the closest site or, for
    // an atom on a face of the cell, one of the equally close sites.  An atom
    // that belongs to a site of another process is counted there.
    const int site = owner_site(n, closest_site);
    if (site >= 0) {
      // If already in site's occupancy list, we're done
      if (tag_is_already_in_occupancy_list(atom->tag[n], site)) continue;
      // If not, add it to the list and increase site occupancy
      noccupants[site] += 1;
      int s = next_free_occupant_tag_index(site, __LINE__);
      occupant_tag[site][s] = atom->tag[n];
    }
  }

  // Exchange mindist info amongst processes for ghost atoms
  comm->reverse_comm(this);

  // per-atom output values for atoms outside the compute group are zero
  for (int i = 0; i < atom->nlocal; i++)
    if (!(atom->mask[i] & groupbit)) mindist[i] = 0.0;

  // Once per run, check that the result is plausible.  A large fraction of empty
  // sites usually means that the lattice does not match the crystal, or that
  // part of the simulation box is empty and a region restriction is needed.
  if (warn_vacancies) {
    warn_vacancies = 0;
    bigint nvac = 0;
    for (int k = 0; k < nlatsites; k++)
      if (noccupants[k] == 0) nvac++;
    bigint nvac_all = 0;
    MPI_Allreduce(&nvac, &nvac_all, 1, MPI_LMP_BIGINT, MPI_SUM, world);
    if ((comm->me == 0) && (nlatsites_all > 0) &&
        ((double) nvac_all > VACANCY_WARN_FRACTION * (double) nlatsites_all))
      error->warning(FLERR,
                     "Compute frenkel finds {} vacancies for {} reference sites. Please check "
                     "that the lattice matches the crystal and whether a region is needed to "
                     "exclude empty parts of the simulation box",
                     nvac_all, nlatsites_all);
  }
}

/****************************************************************************/

void ComputeFrenkel::find_clusters()
{
  invoked_find_clusters = update->ntimestep;

  memory->destroy(clusterID);
  memory->create(clusterID, nlatsites, "ComputeFrenkel:clusterID");

  // Exchange "ghost" sites with nearby processes
  // includes site tag, cluster ID, position, and number of occupants
  //  exchange_lattice_ghosts ();

  // Start each defect off in its own cluster with cluster ID = site ID
  for (int k = 0; k < nlatsites; k++) {
    if (noccupants[k] == 1)
      clusterID[k] = 0;    // "regular" sites
    else
      clusterID[k] = site_tag[k];    // interstitials, vacancies, and "irregulars"
  }

  double dx, dy, dz, drsq;
  double cutvacsq = cut_vac * cut_vac;
  double cutintsq = cut_int * cut_int;

  // For each local site, parse the neighbor list to find clusters.  This is a
  // distributed connected-components (union-find) labelling: adjacent defect
  // sites repeatedly adopt the smaller of their two cluster IDs until a global
  // fixpoint is reached.  Each outer pass:
  //   (1) exchange_lattice_ghosts() stamps each owner's current cluster ID onto
  //       the ghost copies held by neighbouring subdomains;
  //   (2) a local relaxation merges neighbouring sites (owned and ghost) by MIN;
  //   (3) push_ghost_labels_to_owners() reverse-communicates any label a ghost
  //       picked up in step (2) back to its owner (also by MIN).
  //
  // Step (3) is essential.  Without it a relabelling that can only be found on
  // the *receiver* side of a boundary lives solely on a ghost copy, is
  // overwritten by the next exchange, and is rediscovered every pass.  For a
  // compact cluster wrapping a corner where >= 2 subdomain cuts meet that made
  // the old "did any (owned-or-ghost) label change?" flag stay true forever -- a
  // livelock.  We instead iterate until no *owned* label changes on any rank,
  // which is a genuine fixpoint because owned labels only ever decrease and are
  // bounded below (so the loop is guaranteed to terminate).
  int global_changes_made = false;
  std::vector<tagint> prev_clusterID(nlatsites);
  do {
    exchange_lattice_ghosts();

    // snapshot the owned labels so we can detect real progress this pass
    for (int k = 0; k < nlatsites; k++) prev_clusterID[k] = clusterID[k];

    // local relaxation over owned sites and ghosts (only ever lowers labels)
    int done;
    do {
      done = true;
      for (int n = 0; n < nlatsites + nlatghosts; n++) {
        if (noccupants[n] == 1) continue;    // Skip "normal" sites
        for (tagint t : nlist[n]) {
          int m = site_tag2index(t);
          if (m != n && m >= 0 && noccupants[m] != 1 && clusterID[m] != clusterID[n]) {
            dx = latsites[n][0] - latsites[m][0];
            dy = latsites[n][1] - latsites[m][1];
            dz = latsites[n][2] - latsites[m][2];
            domain->minimum_image(FLERR, dx, dy, dz);
            drsq = dx * dx + dy * dy + dz * dz;
            if ((noccupants[m] >= 2 && drsq <= cutintsq) ||
                (noccupants[m] == 0 && drsq <= cutvacsq)) {
              clusterID[n] = clusterID[m] = MIN(clusterID[n], clusterID[m]);
              done = false;
            }
          }
        }
      }
    } while (!done);

    // send labels learned on ghost copies back to their owners (MIN)
    push_ghost_labels_to_owners();

    // a pass is productive only if some *owned* label actually decreased
    int changes_made = 0;
    for (int k = 0; k < nlatsites; k++)
      if (clusterID[k] != prev_clusterID[k]) {
        changes_made = 1;
        break;
      }

    // we stop only once no process lowered an owned label this pass
    MPI_Allreduce(&changes_made, &global_changes_made, 1, MPI_INT, MPI_LOR, world);

  } while (global_changes_made);

  // Find the size of each cluster by counting the sites in each cluster;
  // vacancies are counted as -1 and interstitials as +1.

  // This algorithm is O(nlatsites_global), or O(natoms), in memory if we do
  // it with global site IDs.  This works great for small systems, but if
  // you have a billion atoms, it sort of defeats the purpose of
  // parallelization.... Instead, we generate an array containing a list of
  // all cluster IDs that are non-zero and store ONLY those cluster sizes and
  // centers of mass.
  find_occupied_clusters();

  // If we found NO occupied clusters, we're done
  if (noccupied == 0) return;

  // Find the number of sites involved in each cluster (its size), and the
  // center of each cluster (NOT the center of mass, the center)
  std::vector<int> local_cluster_size(noccupied, 0);
  std::vector<int> local_cluster_nsites(noccupied, 0);
  double **local_cluster_xi;
  double **local_cluster_zeta;
  memory->create(local_cluster_xi, noccupied, 3, "ComputeFrenkel::local_cluster_xi");
  memory->create(local_cluster_zeta, noccupied, 3, "ComputeFrenkel::local_cluster_zeta");
  for (int i = 0; i < noccupied * 3; i++) local_cluster_xi[0][i] = local_cluster_zeta[0][i] = 0.0;
  int n = 0;
  double theta;
  for (int k = 0; k < nlatsites; k++) {
    if (clusterID[k] == 0) continue;
    n = clusterID2occupied_index(clusterID[k]);
    if (n < 0) {
      // should NEVER happen...
      error->warning(FLERR, "Did not find cluster index");
      continue;
    }
    if (noccupants[k] == 0)    // vacancy
      local_cluster_size[n] += -1;
    else if (noccupants[k] >= 2)    // interstitial
      local_cluster_size[n] += +1;

    // This calculates the center of mass using the image as determined from
    // the method of Bai and Breen (J. Graph. Tools 13(4): 53-60 (2008).
    // Note that their method does NOT calculate the center of mass;
    // here's what I actually do:
    //  (1) For each spatial dimension, wrap the simulation box around the
    //      complex unit circle:  z_j = exp(2*pi*i*x_j/L) = xi_j + i*zeta_j
    //  (2) What we want is the /geometric/ mean,
    //      <z> = prod_{j=1}^N z_j^(1/N)
    //  but that has N-1 non-degenerate branches, all of which produce a
    //  different value of <z>!  So we need to pick the "right" geometric mean
    //  (3) Calculate the /arithmetic/ mean in the complex plane,
    //      <z>_a = sum_{j=1}^N z_j/N
    //  (4) Back out <x>_a, the arithmetic mean position, via
    //      <x>_a = arg(<z>_a)
    //  (5) Calculate the "correct" center of mass by taking the image closest
    //    to <x>_a for each particle and averaging in the usual way
    // The positions are wrapped in fractional coordinates of the box (lamda),
    // which also covers triclinic boxes.
    if (noccupants[k] != 1) {
      local_cluster_nsites[n] += 1;
      double lamda[3];
      domain->x2lamda(latsites[k], lamda);
      for (int d = 0; d < 3; d++) {
        if (domain->periodicity[d]) {
          theta = lamda[d] * MY_2PI;
          local_cluster_zeta[n][d] += sin(theta);
          local_cluster_xi[n][d] += cos(theta);
        } else    // If not periodic, xi = lamda (no projection required)
          local_cluster_xi[n][d] += lamda[d];
      }
    }
  }

  // Find the global cluster size for each cluster across all processes
  cluster_size.assign(noccupied, 0);
  cluster_nsites.assign(noccupied, 0);
  MPI_Allreduce(local_cluster_size.data(), cluster_size.data(), noccupied, MPI_INT, MPI_SUM, world);
  MPI_Allreduce(local_cluster_nsites.data(), cluster_nsites.data(), noccupied, MPI_INT, MPI_SUM,
                world);

  // Now average the center in the complex plane <z>_a = (<xi>,<zeta>) across
  // all processes for all clusters
  double **cluster_xi;
  double **cluster_zeta;
  memory->create(cluster_xi, noccupied, 3, "ComputeFrenkel:cluster_xi");
  memory->create(cluster_zeta, noccupied, 3, "ComputeFrenkel:cluster_zeta");
  for (int i = 0; i < noccupied * 3; i++) cluster_xi[0][i] = cluster_zeta[0][i] = 0.0;
  MPI_Allreduce(local_cluster_xi[0], cluster_xi[0], noccupied * 3, MPI_DOUBLE, MPI_SUM, world);
  MPI_Allreduce(local_cluster_zeta[0], cluster_zeta[0], noccupied * 3, MPI_DOUBLE, MPI_SUM, world);
  memory->destroy(local_cluster_xi);
  memory->destroy(local_cluster_zeta);

  // If not periodic in that direction, then just divide xi by the cluster
  // size to get the center; else back out the angle and the center
  double **cluster_approx_center;
  memory->create(cluster_approx_center, noccupied, 3, "ComputeFrenkel::cluster_approx_center");
  for (int n = 0; n < noccupied; n++) {
    if (cluster_nsites[n] == 0) continue;
    cluster_xi[n][0] /= cluster_nsites[n];
    cluster_xi[n][1] /= cluster_nsites[n];
    cluster_xi[n][2] /= cluster_nsites[n];
    cluster_zeta[n][0] /= cluster_nsites[n];
    cluster_zeta[n][1] /= cluster_nsites[n];
    cluster_zeta[n][2] /= cluster_nsites[n];
    double lamda[3];
    for (int d = 0; d < 3; d++) {
      if (domain->periodicity[d]) {
        theta = atan2(-cluster_zeta[n][d], -cluster_xi[n][d]) + MY_PI;
        lamda[d] = theta / MY_2PI;
      } else
        lamda[d] = cluster_xi[n][d];
    }
    domain->lamda2x(lamda, cluster_approx_center[n]);
    domain->remap(cluster_approx_center[n]);
  }
  memory->destroy(cluster_zeta);
  memory->destroy(cluster_xi);

  // Now find the center using the approximate center to pick the right image
  double **local_cluster_x;
  double nearest_image[3];
  memory->create(local_cluster_x, noccupied, 3, "ComputeFrenkel:local_cluster_x");
  for (int i = 0; i < noccupied * 3; i++) local_cluster_x[0][i] = 0.0;
  memory->destroy(cluster_center);
  memory->create(cluster_center, noccupied, 3, "ComputeFrenkel::cluster_center");
  for (int i = 0; i < noccupied * 3; i++) cluster_center[0][i] = 0.0;
  for (int k = 0; k < nlatsites; k++) {
    if (clusterID[k] == 0) continue;
    n = clusterID2occupied_index(clusterID[k]);
    if (n < 0) continue;
    domain->closest_image(cluster_approx_center[n], latsites[k], nearest_image);
    local_cluster_x[n][0] += nearest_image[0] / cluster_nsites[n];
    local_cluster_x[n][1] += nearest_image[1] / cluster_nsites[n];
    local_cluster_x[n][2] += nearest_image[2] / cluster_nsites[n];
  }
  MPI_Allreduce(local_cluster_x[0], cluster_center[0], noccupied * 3, MPI_DOUBLE, MPI_SUM, world);

  // The average of the images can be outside the box for a cluster on a periodic
  // boundary.  Then no process would own its center in compute_local() and
  // compute_image(), so wrap it back into the box.
  for (int n = 0; n < noccupied; n++) domain->remap(cluster_center[n]);

  memory->destroy(local_cluster_x);
  memory->destroy(cluster_approx_center);
}

/****************************************************************************/

void ComputeFrenkel::find_occupied_clusters()
{
  tagint *local_occupied_cluster_ID;
  int local_noccupied = 0;
  for (int k = 0; k < nlatsites; k++)
    if (clusterID[k] > 0) local_noccupied += 1;
  memory->create(local_occupied_cluster_ID, local_noccupied, "ComputeFrenkel:occupied_cluster_ID");

  // Assign occupied clusters to an array
  int n = 0;
  for (int k = 0; k < nlatsites; k++)
    if (clusterID[k] > 0) local_occupied_cluster_ID[n++] = clusterID[k];
  // sort, then remove duplicates (defects with more than one site involved);
  // all stored IDs are positive, so sort+unique yields the distinct cluster IDs
  std::sort(local_occupied_cluster_ID, local_occupied_cluster_ID + local_noccupied);
  local_noccupied = static_cast<int>(
      std::unique(local_occupied_cluster_ID, local_occupied_cluster_ID + local_noccupied) -
      local_occupied_cluster_ID);
  memory->grow(local_occupied_cluster_ID, local_noccupied,
               "ComputeFrenkel:reallocate_local_occupied_cluster_ID");

  // Now make the array global (size will be number of clusters across ALL
  // processes)
  MPI_Allreduce(&local_noccupied, &noccupied, 1, MPI_INT, MPI_SUM, world);
  memory->destroy(occupied_cluster_ID);
  memory->create(occupied_cluster_ID, noccupied, "ComputeFrenkel:occupied_cluster_ID");
  std::vector<int> nreceive(comm->nprocs, 0);
  MPI_Allgather(&local_noccupied, 1, MPI_INT, nreceive.data(), 1, MPI_INT, world);
  int displ;
  MPI_Scan(&local_noccupied, &displ, 1, MPI_INT, MPI_SUM, world);
  displ -= local_noccupied;
  std::vector<int> displacement(comm->nprocs, 0);
  MPI_Allgather(&displ, 1, MPI_INT, displacement.data(), 1, MPI_INT, world);
  MPI_Allgatherv(local_occupied_cluster_ID, local_noccupied, MPI_LMP_TAGINT, occupied_cluster_ID,
                 nreceive.data(), displacement.data(), MPI_LMP_TAGINT, world);
  memory->destroy(local_occupied_cluster_ID);

  // sort the gathered array and once again remove duplicates
  std::sort(occupied_cluster_ID, occupied_cluster_ID + noccupied);
  noccupied = static_cast<int>(std::unique(occupied_cluster_ID, occupied_cluster_ID + noccupied) -
                               occupied_cluster_ID);
  memory->grow(occupied_cluster_ID, noccupied, "ComputeFrenkel:reallocate_occupied_cluster_ID");
}

/****************************************************************************/

int ComputeFrenkel::clusterID2occupied_index(tagint id)
{
  for (int i = 0; i < noccupied; i++)
    if (id == occupied_cluster_ID[i]) return i;
  return -1;
}

/****************************************************************************/

void ComputeFrenkel::compute_vector()
{
  if (invoked_vector == update->ntimestep) return;
  invoked_vector = update->ntimestep;

  // If we haven't identified the defects yet, do so now
  if (invoked_find_defects != update->ntimestep) find_defects();

  // Zero out the array
  for (int n = 0; n < size_vector; n++) vector[n] = 0.0;

  // Add up all sites with zero (vacancies), two (interstitials), and more
  // than two occupants (irregular).
  int nints = 0, nvacs = 0, nirreg = 0;
  for (int k = 0; k < nlatsites; k++) {
    switch (noccupants[k]) {
      case 0:
        nvacs += 1;
        break;
      case 1:
        break;
      case 2:
        nints += 1;
        break;
      default:
        nints += 1;
        nirreg += 1;
    }
  }

  int nvacancies = 0, ninterstitials = 0, nirregular = 0;
  MPI_Allreduce(&nvacs, &nvacancies, 1, MPI_INT, MPI_SUM, world);
  MPI_Allreduce(&nints, &ninterstitials, 1, MPI_INT, MPI_SUM, world);
  MPI_Allreduce(&nirreg, &nirregular, 1, MPI_INT, MPI_SUM, world);

  vector[0] = static_cast<double>(nvacancies);
  vector[1] = static_cast<double>(ninterstitials);
  vector[2] = static_cast<double>(nirregular);
}

/****************************************************************************/

void ComputeFrenkel::compute_array()
{
  if (invoked_array == update->ntimestep) return;
  invoked_array = update->ntimestep;

  // If we haven't identified the defects or clusters yet, do so now
  if (invoked_find_defects != update->ntimestep) find_defects();
  if (invoked_find_clusters != update->ntimestep) find_clusters();

  // Initialize the array
  for (int i = 0; i < size_array_cols * size_array_rows; i++) array[0][i] = 0;

  // Add up # of -1's, -2's, etc. in the cluster size lists.
  for (int n = 0; n < noccupied; n++) {
    if (cluster_size[n] == 0) continue;
    if (cluster_size[n] > 0 && cluster_size[n] < size_array_cols)
      array[1][cluster_size[n] - 1] += 1;
    else if (cluster_size[n] >= size_array_cols)
      array[1][size_array_cols - 1] += 1;
    else if (cluster_size[n] < 0 && cluster_size[n] > -size_array_cols)
      array[0][-cluster_size[n] - 1] += 1;
    else
      array[0][size_array_cols - 1] += 1;
  }
}

/****************************************************************************/

void ComputeFrenkel::compute_peratom()
{
  invoked_peratom = update->ntimestep;

  // If we haven't identified the defects yet, do so now
  if (invoked_find_defects != update->ntimestep) find_defects();

  vector_atom = mindist;
}

/****************************************************************************/

// True if point x lies in this processor's subdomain.  Used to assign each
// defect cluster to exactly one rank (by its center) so global per-cluster
// output is neither duplicated nor dropped in parallel runs.  The point is
// wrapped into the periodic box in the same coordinates in which it is
// compared with the subdomain bounds, since converting between box and
// fractional coordinates can move a point on the boundary of the box just
// outside of it.
bool ComputeFrenkel::center_in_subdomain(const double *x) const
{
  const int triclinic = domain->triclinic;
  const double *const lo = triclinic ? domain->sublo_lamda : domain->sublo;
  const double *const hi = triclinic ? domain->subhi_lamda : domain->subhi;
  const double *const boxlo = triclinic ? domain->boxlo_lamda : domain->boxlo;
  const double *const boxhi = triclinic ? domain->boxhi_lamda : domain->boxhi;
  const double *const period = triclinic ? domain->prd_lamda : domain->prd;
  double c[3];
  box2bin(x, c);
  for (int d = 0; d < 3; d++) {
    if (!domain->periodicity[d]) continue;
    while (c[d] < boxlo[d]) c[d] += period[d];
    while (c[d] >= boxhi[d]) c[d] -= period[d];
    c[d] = MAX(c[d], boxlo[d]);
  }
  return (c[0] >= lo[0] && c[0] < hi[0] && c[1] >= lo[1] && c[1] < hi[1] && c[2] >= lo[2] &&
          c[2] < hi[2]);
}

/****************************************************************************/

// Converts the point x in box coordinates to the coordinates of the subdomain
// bounds, which are also used for the bins: box coordinates for an orthogonal
// box and fractional coordinates of the box (lamda) for a triclinic box.
void ComputeFrenkel::box2bin(const double *x, double *c) const
{
  if (domain->triclinic) {
    double xtmp[3] = {x[0], x[1], x[2]};
    domain->x2lamda(xtmp, c);
  } else {
    c[0] = x[0];
    c[1] = x[1];
    c[2] = x[2];
  }
}

/****************************************************************************/

// Converts the distance r to the extent in each direction of the coordinates
// of box2bin() that holds all points within r of a plane of constant
// coordinate.  For a triclinic box this is r divided by the distance between
// the planes of lamda = 0 and lamda = 1, as in Comm::setup().
void ComputeFrenkel::cutoff2bin(double r, double *c) const
{
  if (domain->triclinic) {
    const double *const h_inv = domain->h_inv;
    c[0] = r * sqrt(h_inv[0] * h_inv[0] + h_inv[5] * h_inv[5] + h_inv[4] * h_inv[4]);
    c[1] = r * sqrt(h_inv[1] * h_inv[1] + h_inv[3] * h_inv[3]);
    c[2] = r * h_inv[2];
  } else {
    c[0] = c[1] = c[2] = r;
  }
}

/****************************************************************************/

// Moves the ghost site x to the periodic image that is adjacent to my
// subdomain.  The owner sends a site with its own coordinates, which are on
// the far side of the box when the owner is across a periodic boundary, and
// the site could then not be binned with the local sites next to it.  Of the
// images of x, the one inside the interval of one box length centered on my
// subdomain is chosen in each periodic direction.
void ComputeFrenkel::ghost_image(double *x) const
{
  const double *const lo = domain->triclinic ? domain->sublo_lamda : domain->sublo;
  const double *const hi = domain->triclinic ? domain->subhi_lamda : domain->subhi;
  const double *const period = domain->triclinic ? domain->prd_lamda : domain->prd;
  double c[3];
  box2bin(x, c);
  double shift[3] = {0.0, 0.0, 0.0};
  for (int d = 0; d < 3; d++) {
    if (!domain->periodicity[d]) continue;
    const double start = lo[d] - 0.5 * (period[d] - (hi[d] - lo[d]));
    shift[d] = std::floor((c[d] - start) / period[d]);
  }

  // subtract the shifts as multiples of the box vectors (h in Voigt notation)
  if (domain->triclinic) {
    const double *const h = domain->h;
    x[0] -= shift[0] * h[0] + shift[1] * h[5] + shift[2] * h[4];
    x[1] -= shift[1] * h[1] + shift[2] * h[3];
    x[2] -= shift[2] * h[2];
  } else {
    x[0] -= shift[0] * domain->xprd;
    x[1] -= shift[1] * domain->yprd;
    x[2] -= shift[2] * domain->zprd;
  }
}

/****************************************************************************/

void ComputeFrenkel::compute_local()
{
  invoked_local = update->ntimestep;

  // If we haven't identified defects yet, do that, too
  if (invoked_find_defects != update->ntimestep) find_defects();

  // Ditto for clusters
  if (invoked_find_clusters != update->ntimestep) find_clusters();

  //  if ( noccupied == 0 ) return;

  // Find out whether the cluster belongs to this subdomain
  // (this prevents duplicate output)
  std::vector<bool> owned(noccupied);
  int nowned = 0;
  for (int i = 0; i < noccupied; i++) {
    owned[i] = center_in_subdomain(cluster_center[i]);
    if (owned[i]) nowned++;
  }

  size_local_rows = nowned;

  if (nowned == 0) { return; }

  memory->destroy(array_local);
  memory->create(array_local, size_local_rows, size_local_cols, "ComputeFrenkel:array_local");

  // Store the following quantities in the local array:
  // id, size, center_x, center_y, center_z
  int i = 0;
  for (int j = 0; j < noccupied; j++) {
    if (!owned[j]) continue;
    array_local[i][0] = static_cast<double>(occupied_cluster_ID[j]);
    array_local[i][1] = static_cast<double>(cluster_size[j]);
    /*    array_local[i][2] = (cluster_center[j][0] - domain->boxlo[0])/domain->xprd;
    array_local[i][3] = (cluster_center[j][1] - domain->boxlo[1])/domain->yprd;
    array_local[i][4] = (cluster_center[j][2] - domain->boxlo[2])/domain->zprd;
*/
    array_local[i][2] = cluster_center[j][0];
    array_local[i][3] = cluster_center[j][1];
    array_local[i][4] = cluster_center[j][2];
    i++;
  }
}

/****************************************************************************/

// Provide one sphere per defect cluster to "dump image ... compute <ID> ...".
// objarray columns are {color-index, x, y, z, diameter}; color index 1 marks
// vacancy clusters and 2 marks interstitial clusters.
int ComputeFrenkel::compute_image(int *&objs, double **&parms)
{
  if (invoked_image != update->ntimestep) {
    invoked_image = update->ntimestep;
    if (invoked_find_defects != update->ntimestep) find_defects();
    if (invoked_find_clusters != update->ntimestep) find_clusters();

    // only draw clusters whose center is owned by this subdomain, so each
    // defect is rendered exactly once when running in parallel
    int nowned = 0;
    for (int j = 0; j < noccupied; j++)
      if (center_in_subdomain(cluster_center[j])) nowned++;

    memory->destroy(image_objvec);
    memory->destroy(image_objarray);
    int alloc = (nowned > 0) ? nowned : 1;
    memory->create(image_objvec, alloc, "ComputeFrenkel:image_objvec");
    memory->create(image_objarray, alloc, 5, "ComputeFrenkel:image_objarray");

    double a = domain->lattice->xlattice;
    if (domain->lattice->ylattice < a) a = domain->lattice->ylattice;
    if (domain->lattice->zlattice < a) a = domain->lattice->zlattice;
    double diam = 0.6 * a;

    int n = 0;
    for (int j = 0; j < noccupied; j++) {
      double *c = cluster_center[j];
      if (!center_in_subdomain(c)) continue;
      image_objvec[n] = Graphics::SPHERE;
      image_objarray[n][0] = (cluster_size[j] < 0) ? 1.0 : 2.0;
      image_objarray[n][1] = c[0];
      image_objarray[n][2] = c[1];
      image_objarray[n][3] = c[2];
      image_objarray[n][4] = diam;
      n++;
    }
    image_nmax = n;
  }

  objs = image_objvec;
  parms = image_objarray;
  return image_nmax;
}

/****************************************************************************/

void ComputeFrenkel::create_lattice_sites()
{
  if (domain->lattice == nullptr)
    error->all(FLERR, Error::NOLASTLINE, "Use of compute style frenkel with undefined lattice");

  // Generate the reference lattice sites directly from the lattice definition,
  // keeping the ones whose position falls in this processor's subdomain.  This
  // is the same tiling create_atoms does, but a compute must not add atoms,
  // create groups, or run input commands, so it is done inline here.

  static constexpr double EPSILON = 1.0e-6;
  Lattice *const lattice = domain->lattice;
  const int triclinic = domain->triclinic;

  // my subdomain bounds (box coords if orthogonal, lamda coords if triclinic),
  // shrunk by EPSILON at the global periodic boundaries so that a site sitting
  // exactly on a periodic face is generated on exactly one side of the box.
  double sublo[3], subhi[3];
  for (int d = 0; d < 3; ++d) {
    sublo[d] = triclinic ? domain->sublo_lamda[d] : domain->sublo[d];
    subhi[d] = triclinic ? domain->subhi_lamda[d] : domain->subhi[d];
  }
  const int periodic[3] = {domain->xperiodic, domain->yperiodic, domain->zperiodic};
  for (int d = 0; d < 3; ++d) {
    if (!periodic[d]) continue;
    const double eps = triclinic ? EPSILON : domain->prd[d] * EPSILON;
    if (comm->layout != Comm::LAYOUT_TILED) {
      if (comm->myloc[d] == 0) sublo[d] -= eps;
      if (comm->myloc[d] == comm->procgrid[d] - 1) subhi[d] -= 2.0 * eps;
    } else {
      if (comm->mysplit[d][0] == 0.0) sublo[d] -= eps;
      if (comm->mysplit[d][1] == 1.0) subhi[d] -= 2.0 * eps;
    }
  }

  // true if box-coordinate point x lies in my (shrunk) subdomain
  auto in_subdomain = [&](double *x) {
    double lamda[3];
    const double *c = x;
    if (triclinic) {
      domain->x2lamda(x, lamda);
      c = lamda;
    }
    return (c[0] >= sublo[0] && c[0] < subhi[0] && c[1] >= sublo[1] && c[1] < subhi[1] &&
            c[2] >= sublo[2] && c[2] < subhi[2]);
  };

  // required before Region::match() for regions with a variable shape
  if (region) region->prematch();

  std::vector<std::array<double, 3>> sites;
  std::vector<int> basis_index;    // basis site of the lattice whose Wigner-Seitz cell is used

  if (!sitefile.empty()) {
    // explicit site coordinates, one "x y z" per line: MPI rank 0 reads them and
    // broadcasts them in chunks, and each process keeps the sites in its subdomain.
    // a read error on rank 0 is broadcast as a negative count, so that all
    // processes stop together.
    std::unique_ptr<TextFileReader> reader;
    std::vector<double> buf(3 * SITE_CHUNK);
    std::string errmsg;
    int n = 0;
    do {
      if (comm->me == 0) {
        n = 0;
        try {
          if (!reader) reader = std::make_unique<TextFileReader>(sitefile, "compute frenkel site");
          char *line;
          while ((n < SITE_CHUNK) && (line = reader->next_line(3))) {
            ValueTokenizer values(line);
            for (int d = 0; d < 3; ++d) buf[3 * n + d] = values.next_double();
            ++n;
          }
        } catch (std::exception &e) {
          errmsg = std::string(": ") + e.what();
          n = -1;
        }
      }
      MPI_Bcast(&n, 1, MPI_INT, 0, world);
      if (n < 0)
        error->all(FLERR, Error::NOLASTLINE, "Cannot read compute frenkel site file {}{}", sitefile,
                   errmsg);
      if (n > 0) MPI_Bcast(buf.data(), 3 * n, MPI_DOUBLE, 0, world);
      for (int i = 0; i < n; ++i) {
        double *x = &buf[3 * i];
        if (region && !region->match(x[0], x[1], x[2])) continue;
        if (in_subdomain(x)) {
          sites.push_back({x[0], x[1], x[2]});
          basis_index.push_back(closest_basis_site(x));
        }
      }
    } while (n == SITE_CHUNK);
  } else {
    // lattice-index bounds covering my subdomain (use the unshrunk subbox)
    double bboxlo[3], bboxhi[3];
    if (triclinic) {
      domain->bbox(domain->sublo_lamda, domain->subhi_lamda, bboxlo, bboxhi);
    } else {
      for (int d = 0; d < 3; ++d) {
        bboxlo[d] = domain->sublo[d];
        bboxhi[d] = domain->subhi[d];
      }
    }
    double lo[3] = {BIG, BIG, BIG}, hi[3] = {-BIG, -BIG, -BIG};
    for (int c = 0; c < 8; ++c) {
      double cx = (c & 1) ? bboxhi[0] : bboxlo[0];
      double cy = (c & 2) ? bboxhi[1] : bboxlo[1];
      double cz = (c & 4) ? bboxhi[2] : bboxlo[2];
      lattice->bbox(1, cx, cy, cz, lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]);
    }
    int ilo = static_cast<int>(lo[0]) - 1;
    int jlo = static_cast<int>(lo[1]) - 1;
    int klo = static_cast<int>(lo[2]) - 1;
    int ihi = static_cast<int>(hi[0]) + 1;
    int jhi = static_cast<int>(hi[1]) + 1;
    int khi = static_cast<int>(hi[2]) + 1;
    if (lo[0] < 0.0) --ilo;
    if (lo[1] < 0.0) --jlo;
    if (lo[2] < 0.0) --klo;
    if (domain->dimension == 2) klo = khi = 0;

    const double *const *const basis = lattice->basis;
    const int nbasis = lattice->nbasis;
    for (int k = klo; k <= khi; ++k)
      for (int j = jlo; j <= jhi; ++j)
        for (int i = ilo; i <= ihi; ++i)
          for (int m = 0; m < nbasis; ++m) {
            double x[3] = {i + basis[m][0], j + basis[m][1], k + basis[m][2]};
            lattice->lattice2box(x[0], x[1], x[2]);
            if (region && !region->match(x[0], x[1], x[2])) continue;
            if (in_subdomain(x)) {
              sites.push_back({x[0], x[1], x[2]});
              basis_index.push_back(m);
            }
          }
  }

  nlatsites = static_cast<int>(sites.size());
  nlatghosts = 0;

  // warn only if *no* process has reference sites.  With a region restriction it
  // is perfectly normal for individual subdomains to contain none of them.
  bigint nsites_local = nlatsites;
  MPI_Allreduce(&nsites_local, &nlatsites_all, 1, MPI_LMP_BIGINT, MPI_SUM, world);
  if ((nlatsites_all == 0) && (comm->me == 0))
    error->warning(FLERR, "Compute frenkel generated no lattice sites");

  memory->destroy(latsites);
  memory->create(latsites, MAX(nlatsites, 1), 3, "ComputeFrenkel:latsites");
  for (int n = 0; n < nlatsites; ++n) {
    latsites[n][0] = sites[n][0];
    latsites[n][1] = sites[n][1];
    latsites[n][2] = sites[n][2];
  }
  memory->destroy(site_basis);
  memory->create(site_basis, MAX(nlatsites, 1), "ComputeFrenkel:site_basis");
  for (int n = 0; n < nlatsites; ++n) site_basis[n] = basis_index[n];

  // give every site a globally unique tag, numbered above the real atom tags
  memory->destroy(site_tag);
  memory->create(site_tag, MAX(nlatsites, 1), "ComputeFrenkel:site_tag");
  tagint nlats = nlatsites;
  first_local_tag = 0;
  MPI_Scan(&nlats, &first_local_tag, 1, MPI_LMP_TAGINT, MPI_SUM, world);
  first_local_tag = first_local_tag - nlatsites + 1 + atom->natoms;
  for (int n = 0; n < nlatsites; ++n) site_tag[n] = first_local_tag + n;

  // keep a pristine copy of the coordinates when rescaling is enabled
  memory->destroy(latsites0);
  if (rescale) {
    memory->create(latsites0, MAX(nlatsites, 1), 3, "ComputeFrenkel:latsites0");
    memcpy(*latsites0, *latsites, nlatsites * 3 * sizeof(double));
  } else
    latsites0 = nullptr;
}

/****************************************************************************/

int ComputeFrenkel::site_tag2index(tagint tag)
{
  int idx = static_cast<int>(tag - this->first_local_tag);
  if (idx >= 0 && idx < nlatsites) return idx;

  // Tag belongs only to a ghost; look it up in the O(1) ghost index
  auto it = ghost_index.find(tag);
  if (it != ghost_index.end()) return it->second;

  // Hmm...this tag doesn't seem to exist!  Why are you looking for it?
  error->warning(FLERR, "(proc {}): Didn't find an index for tag {}\n", comm->me, tag);
  return -1;
}

/****************************************************************************/

// The only ranks that can hold ghost copies of my sites (and vice versa) are
// the up to 26 subdomains around mine in the processor grid.  Collect their
// ranks, deduplicated: small processor grids fold several stencil directions
// onto the same rank, including my own rank for periodic self-images.  The
// stencil is symmetric, so every rank in my list has me in its list, which
// guarantees that all sends and receives of the ghost exchange match up.
void ComputeFrenkel::build_ghost_procs()
{
  ghost_procs.clear();
  for (int ix = -1; ix <= 1; ix++) {
    if (ix == -1 && comm->myloc[0] == 0 && !domain->xperiodic) continue;
    if (ix == 1 && comm->myloc[0] == comm->procgrid[0] - 1 && !domain->xperiodic) continue;
    for (int iy = -1; iy <= 1; iy++) {
      if (iy == -1 && comm->myloc[1] == 0 && !domain->yperiodic) continue;
      if (iy == 1 && comm->myloc[1] == comm->procgrid[1] - 1 && !domain->yperiodic) continue;
      for (int iz = -1; iz <= 1; iz++) {
        if (ix == 0 && iy == 0 && iz == 0) continue;
        if (iz == -1 && comm->myloc[2] == 0 && !domain->zperiodic) continue;
        if (iz == 1 && comm->myloc[2] == comm->procgrid[2] - 1 && !domain->zperiodic) continue;
        const int p = process_neighbor(ix, iy, iz);
        if (std::find(ghost_procs.begin(), ghost_procs.end(), p) == ghost_procs.end())
          ghost_procs.push_back(p);
      }
    }
  }
}

/****************************************************************************/

// Post nonblocking sends of sbuf(q) and matching receives into rbuf(q) for the
// adjacent ranks procs[q] (message length in datatype units = n_send[q]*stride
// on send, n_recv[q]*stride on receive), then wait for all to complete.  The
// caller handles the self (procs[q] == me) copy.  One fixed tag per message
// type keeps the tags well below MPI_TAG_UB; the source rank already
// disambiguates messages.
void ComputeFrenkel::exchange_one(const std::function<void *(int)> &sbuf,
                                  const std::function<void *(int)> &rbuf,
                                  const std::vector<int> &procs, const std::vector<int> &n_send,
                                  const std::vector<int> &n_recv, int stride, MPI_Datatype type,
                                  int tag)
{
  const int me = comm->me;
  const int nexch = (int) procs.size();

  std::vector<MPI_Request> sreq(nexch, MPI_REQUEST_NULL);
  std::vector<MPI_Request> rreq(nexch, MPI_REQUEST_NULL);
  for (int q = 0; q < nexch; q++) {
    if (procs[q] == me) continue;
    if (n_send[q] > 0) MPI_Isend(sbuf(q), n_send[q] * stride, type, procs[q], tag, world, &sreq[q]);
    if (n_recv[q] > 0) MPI_Irecv(rbuf(q), n_recv[q] * stride, type, procs[q], tag, world, &rreq[q]);
  }
  MPI_Waitall(nexch, sreq.data(), MPI_STATUSES_IGNORE);
  MPI_Waitall(nexch, rreq.data(), MPI_STATUSES_IGNORE);
}

/****************************************************************************/

void ComputeFrenkel::exchange_lattice_ghosts()
{
  // Exchange sites within one cutoff distance of the edge of the box with
  // adjacent processes.  Quantities exchanged:  site tag, site coordinates,
  // cluster ID's, and site occupancies.  All buffers and counts are indexed by
  // position in ghost_procs, the list of up to 26 adjacent ranks, so neither
  // the number of messages nor any buffer scales with the total rank count.

  const int me = comm->me;
  build_ghost_procs();
  const int nexch = (int) ghost_procs.size();

  nlatghosts = 0;
  ghost_index.clear();
  ghost_send_counts.assign(nexch, 0);
  ghost_recv_counts.assign(nexch, 0);
  if (nexch == 0) return;    // serial and fully non-periodic: nothing to exchange

  tagint **tag_send;
  tagint **tag_recv;
  tagint **clusterID_send;
  tagint **clusterID_recv;
  double ***x_send;
  double ***x_recv;
  int **occup_send;
  int **occup_recv;
  const int NINCR = 100;
  int max_size = NINCR;

  std::vector<int> n_send(nexch, 0);
  std::vector<int> n_recv(nexch, 0);
  std::vector<int> idx(nexch, 0);
  memory->create(tag_send, nexch, max_size, "ComputeFrenkel:tag_send");
  memory->create(x_send, nexch, max_size, 3, "ComputeFrenkel:x_send");
  memory->create(occup_send, nexch, max_size, "ComputeFrenkel:occup_send");
  memory->create(clusterID_send, nexch, max_size, "ComputeFrenkel:clusterID_send");
  for (int i = 0; i < nexch * max_size; i++) tag_send[0][i] = -1;
  for (int i = 0; i < nexch * max_size * 3; i++) x_send[0][0][i] = 0.0;
  for (int i = 0; i < nexch * max_size; i++) occup_send[0][i] = 0;
  for (int i = 0; i < nexch * max_size; i++) clusterID_send[0][i] = 0;

  // Find out which sites are near the boundaries
  // and which processes those boundaries correspond to.  The distances from the
  // boundaries and the cutoff are compared in the coordinates of the subdomain
  // bounds (fractional coordinates for a triclinic box, see box2bin()).
  const double *const sublo = domain->triclinic ? domain->sublo_lamda : domain->sublo;
  const double *const subhi = domain->triclinic ? domain->subhi_lamda : domain->subhi;
  double cut[3];
  cutoff2bin(cutoff + SMALL, cut);
  double dr[2][3];
  std::vector<bool> already_sent(nexch);
  for (int k = 0; k < nlatsites; k++) {
    double c[3];
    box2bin(latsites[k], c);
    dr[0][0] = c[0] - sublo[0];
    dr[0][1] = c[1] - sublo[1];
    dr[0][2] = c[2] - sublo[2];
    dr[1][0] = subhi[0] - c[0];
    dr[1][1] = subhi[1] - c[1];
    dr[1][2] = subhi[2] - c[2];

    // Prepare list of processes to which we've sent this site to (to avoid
    // duplication)
    for (int q = 0; q < nexch; q++) already_sent[q] = false;

    // Test processes in all 27 directions from this one
    for (int ix = -1; ix <= 1; ix++) {
      // If at the end of the domain, ignore those directions unless
      // box is periodic in that direction
      if (ix == -1 && comm->myloc[0] == 0 && !domain->xperiodic) continue;
      if (ix == 1 && comm->myloc[0] == comm->procgrid[0] - 1 && !domain->xperiodic) continue;
      if (ix == -1 && dr[0][0] > cut[0]) continue;
      if (ix == 1 && dr[1][0] > cut[0]) continue;
      for (int iy = -1; iy <= 1; iy++) {
        if (iy == -1 && comm->myloc[1] == 0 && !domain->yperiodic) continue;
        if (iy == 1 && comm->myloc[1] == comm->procgrid[1] - 1 && !domain->yperiodic) continue;
        if (iy == -1 && dr[0][1] > cut[1]) continue;
        if (iy == 1 && dr[1][1] > cut[1]) continue;
        for (int iz = -1; iz <= 1; iz++) {
          if (ix == 0 && iy == 0 && iz == 0) continue;
          if (iz == -1 && comm->myloc[2] == 0 && !domain->zperiodic) continue;
          if (iz == 1 && comm->myloc[2] == comm->procgrid[2] - 1 && !domain->zperiodic) continue;
          if (iz == -1 && dr[0][2] > cut[2]) continue;
          if (iz == 1 && dr[1][2] > cut[2]) continue;
          // Should only get here when exchanging with an adjacent process
          const int p = process_neighbor(ix, iy, iz);
          int q = 0;
          while (ghost_procs[q] != p) q++;    // always present by construction
          // Don't add site to process multiple times
          if (already_sent[q]) continue;
          n_send[q] += 1;
          if (n_send[q] > max_size) {    // Grow arrays if necessary
            this->reallocate_array(tag_send, nexch, max_size, nexch, max_size + NINCR);
            this->reallocate_array(x_send, nexch, max_size, 3, nexch, max_size + NINCR, 3);
            this->reallocate_array(occup_send, nexch, max_size, nexch, max_size + NINCR);
            this->reallocate_array(clusterID_send, nexch, max_size, nexch, max_size + NINCR);
            max_size += NINCR;
          }
          tag_send[q][idx[q]] = site_tag[k];
          occup_send[q][idx[q]] = noccupants[k];
          if (clusterID) clusterID_send[q][idx[q]] = clusterID[k];
          x_send[q][idx[q]][0] = latsites[k][0];
          x_send[q][idx[q]][1] = latsites[k][1];
          x_send[q][idx[q]][2] = latsites[k][2];
          idx[q] += 1;
          already_sent[q] = true;
        }
      }
    }
  }
  // Exchange the send counts, but only with the adjacent ranks
  std::vector<MPI_Request> send_request(nexch, MPI_REQUEST_NULL);
  std::vector<MPI_Request> recv_request(nexch, MPI_REQUEST_NULL);
  for (int q = 0; q < nexch; q++) {
    if (ghost_procs[q] == me)
      n_recv[q] = n_send[q];
    else {
      MPI_Isend(&n_send[q], 1, MPI_INT, ghost_procs[q], TAG_COUNT, world, &send_request[q]);
      MPI_Irecv(&n_recv[q], 1, MPI_INT, ghost_procs[q], TAG_COUNT, world, &recv_request[q]);
    }
  }
  MPI_Waitall(nexch, send_request.data(), MPI_STATUSES_IGNORE);
  MPI_Waitall(nexch, recv_request.data(), MPI_STATUSES_IGNORE);

  // Remember the per-neighbor message sizes so push_ghost_labels_to_owners()
  // can run the reverse (ghost -> owner) exchange.
  ghost_send_counts = n_send;
  ghost_recv_counts = n_recv;

  // Size the receive buffers.  Even when nothing is received the sends must
  // still be posted: a neighbor may expect this rank's sites although it has
  // none to mirror back (e.g. with region-restricted sites), so returning
  // early based on the receive counts alone would leave that neighbor waiting.
  max_size = 1;
  for (int q = 0; q < nexch; q++) max_size = MAX(max_size, n_recv[q]);
  memory->create(tag_recv, nexch, max_size, "ComputeFrenkel:tag_recv");
  memory->create(x_recv, nexch, max_size, 3, "ComputeFrenkel:x_recv");
  memory->create(occup_recv, nexch, max_size, "ComputeFrenkel:occup_recv");
  memory->create(clusterID_recv, nexch, max_size, "ComputeFrenkel:clusterID_recv");
  for (int i = 0; i < nexch * max_size; i++) tag_recv[0][i] = 0;
  for (int i = 0; i < nexch * max_size; i++) occup_recv[0][i] = 0;
  for (int i = 0; i < nexch * max_size * 3; i++) x_recv[0][0][i] = 0.0;
  for (int i = 0; i < nexch * max_size; i++) clusterID_recv[0][i] = 0;
  // self is just a local copy; the four per-site quantities are then exchanged
  // with the neighbor processes one message type at a time.  A site is sent to
  // this rank itself only as a periodic self-image (procgrid == 1 in a periodic
  // dimension); the ghost occupancy is a verbatim copy of the owner's, exactly
  // like the cross-proc path -- it is only used to classify the ghost as
  // vacancy/normal/interstitial during clustering and never re-counted (real
  // occupancy is tallied on the owning rank in find_defects).  Accumulating
  // (+=) would be equivalent anyway: already_sent[q] sends each owned site to a
  // given proc at most once, so every self slot is written exactly once.
  for (int q = 0; q < nexch; q++) {
    if (ghost_procs[q] != me) continue;
    for (int i = 0; i < n_send[q]; i++) {
      tag_recv[q][i] = tag_send[q][i];
      occup_recv[q][i] = occup_send[q][i];
      clusterID_recv[q][i] = clusterID_send[q][i];
      x_recv[q][i][0] = x_send[q][i][0];
      x_recv[q][i][1] = x_send[q][i][1];
      x_recv[q][i][2] = x_send[q][i][2];
    }
  }
  exchange_one(
      [&](int q) {
        return (void *) tag_send[q];
      },
      [&](int q) {
        return (void *) tag_recv[q];
      },
      ghost_procs, n_send, n_recv, 1, MPI_LMP_TAGINT, TAG_SITE);
  exchange_one(
      [&](int q) {
        return (void *) x_send[q][0];
      },
      [&](int q) {
        return (void *) x_recv[q][0];
      },
      ghost_procs, n_send, n_recv, 3, MPI_DOUBLE, TAG_X);
  exchange_one(
      [&](int q) {
        return (void *) occup_send[q];
      },
      [&](int q) {
        return (void *) occup_recv[q];
      },
      ghost_procs, n_send, n_recv, 1, MPI_INT, TAG_OCCUP);
  exchange_one(
      [&](int q) {
        return (void *) clusterID_send[q];
      },
      [&](int q) {
        return (void *) clusterID_recv[q];
      },
      ghost_procs, n_send, n_recv, 1, MPI_LMP_TAGINT, TAG_CLUST);

  // Reallocate the necessary memory
  nlatghosts = 0;
  for (int q = 0; q < nexch; q++) nlatghosts += n_recv[q];
  memory->grow(latsites, nlatsites + nlatghosts, 3, "ComputeFrenkel:sites2");
  memory->grow(site_tag, nlatsites + nlatghosts, "ComputeFrenkel:site_tag2");
  memory->grow(noccupants, nlatsites + nlatghosts, "ComputeFrenkel:noccupants2");
  if (clusterID) memory->grow(clusterID, nlatsites + nlatghosts, "ComputeFrenkel:clusterID2");

  // Update latsites, site_tag, clusterID, and nlatghosts; the ghosts are
  // appended in ghost_procs order, which push_ghost_labels_to_owners() relies
  // on to slice them back into their per-neighbor groups
  int kk = nlatsites;
  for (int q = 0; q < nexch; q++) {
    for (int i = 0; i < n_recv[q]; i++) {
      site_tag[kk] = tag_recv[q][i];
      latsites[kk][0] = x_recv[q][i][0];
      latsites[kk][1] = x_recv[q][i][1];
      latsites[kk][2] = x_recv[q][i][2];
      ghost_image(latsites[kk]);
      noccupants[kk] = occup_recv[q][i];
      if (clusterID) clusterID[kk] = clusterID_recv[q][i];
      ghost_index[site_tag[kk]] = kk;
      kk++;
    }
  }

  // Clean up
  memory->destroy(tag_send);
  memory->destroy(x_send);
  memory->destroy(occup_send);
  memory->destroy(clusterID_send);
  memory->destroy(tag_recv);
  memory->destroy(x_recv);
  memory->destroy(occup_recv);
  memory->destroy(clusterID_recv);
}

/****************************************************************************/

// Reverse of the cluster-ID part of exchange_lattice_ghosts(): every ghost site
// sends the (possibly lowered) cluster ID it now holds back to the rank that
// owns it, which keeps the smaller of its stored value and the incoming one.
// This is the ghost -> owner half of the union-find label propagation: without
// it a relabelling discovered on the receiver side of a subdomain boundary
// would be discarded by the next exchange instead of reaching the owner.
// Returns nonzero on this rank if any owned label was lowered.
int ComputeFrenkel::push_ghost_labels_to_owners()
{
  const int me = comm->me;
  const int nexch = (int) ghost_procs.size();
  int changed = 0;
  if (nexch == 0) return changed;    // serial and fully non-periodic

  // Slice the ghost range back into the per-neighbor groups it arrived in: the
  // same ghost_procs order used when the ghosts were appended,
  // ghost_recv_counts[q] entries each (a group for this rank itself carries
  // periodic self-images).
  std::vector<std::vector<tagint>> tag_back(nexch), cid_back(nexch);
  int kk = nlatsites;
  for (int q = 0; q < nexch; q++) {
    tag_back[q].reserve(ghost_recv_counts[q]);
    cid_back[q].reserve(ghost_recv_counts[q]);
    for (int i = 0; i < ghost_recv_counts[q]; i++, kk++) {
      tag_back[q].push_back(site_tag[kk]);
      cid_back[q].push_back(clusterID[kk]);
    }
  }

  // self group: this rank is the owner, so apply the MIN locally
  for (int q = 0; q < nexch; q++) {
    if (ghost_procs[q] != me) continue;
    for (std::size_t i = 0; i < tag_back[q].size(); i++) {
      int idx = site_tag2index(tag_back[q][i]);
      if (idx >= 0 && idx < nlatsites && cid_back[q][i] < clusterID[idx]) {
        clusterID[idx] = cid_back[q][i];
        changed = 1;
      }
    }
  }
  if (comm->nprocs == 1) return changed;

  // Reverse exchange: send each held ghost's label back to its owner.  The send
  // counts are ghost_recv_counts (ghosts we hold from that rank) and the receive
  // counts are ghost_send_counts (our owned sites mirrored there, now coming back).
  std::vector<std::vector<tagint>> rtag(nexch), rcid(nexch);
  for (int q = 0; q < nexch; q++) {
    rtag[q].assign(ghost_send_counts[q], 0);
    rcid[q].assign(ghost_send_counts[q], 0);
  }
  exchange_one(
      [&](int q) {
        return (void *) tag_back[q].data();
      },
      [&](int q) {
        return (void *) rtag[q].data();
      },
      ghost_procs, ghost_recv_counts, ghost_send_counts, 1, MPI_LMP_TAGINT, TAG_RTAG);
  exchange_one(
      [&](int q) {
        return (void *) cid_back[q].data();
      },
      [&](int q) {
        return (void *) rcid[q].data();
      },
      ghost_procs, ghost_recv_counts, ghost_send_counts, 1, MPI_LMP_TAGINT, TAG_RCID);

  // owner side: keep the smaller of the stored and incoming cluster IDs
  for (int q = 0; q < nexch; q++) {
    if (ghost_procs[q] == me) continue;
    for (int i = 0; i < ghost_send_counts[q]; i++) {
      int idx = site_tag2index(rtag[q][i]);
      if (idx >= 0 && idx < nlatsites && rcid[q][i] < clusterID[idx]) {
        clusterID[idx] = rcid[q][i];
        changed = 1;
      }
    }
  }
  return changed;
}

/****************************************************************************/

void ComputeFrenkel::construct_site_nlists()
{
  // Builds neighbor lists for every site in the subdomain

  double dx, dy, dz, drsq;
  double cutsq = cutoff * cutoff;
  int ix, iy, iz, i, j, k;
  nlist.assign(nlatsites + nlatghosts, {});
  for (int n = 0; n < nlatsites + nlatghosts; n++) {
    // Loop over all sites in this site's bin and those adjacent
    find_closest_bin(latsites[n], i, j, k);
    for (int ii = i - 1; ii <= i + 1; ii++) {
      ix = ii;
      for (int jj = j - 1; jj <= j + 1; jj++) {
        iy = jj;
        for (int kk = k - 1; kk <= k + 1; kk++) {
          iz = kk;
          bin_pbc(ix, iy, iz);
          for (int l = 0; l < nlatbins[3]; l++) {
            int m = latbins[ix][iy][iz][l];
            if (m < 0) break;
            if (m == n) continue;
            dx = latsites[n][0] - latsites[m][0];
            dy = latsites[n][1] - latsites[m][1];
            dz = latsites[n][2] - latsites[m][2];
            domain->minimum_image(FLERR, dx, dy, dz);
            drsq = dx * dx + dy * dy + dz * dz;
            if (drsq <= cutsq) {
              // Add site m to neighbor list of site n
              nlist[n].push_back(site_tag[m]);
            }
          }
        }
      }
    }
    // Sort neighbor list and remove duplicates
    std::sort(nlist[n].begin(), nlist[n].end());
    nlist[n].erase(std::unique(nlist[n].begin(), nlist[n].end()), nlist[n].end());
  }
}

/****************************************************************************/

double ComputeFrenkel::nearest_neighbor_distance()
{
  // Smallest distance between two reference sites, in distance units.  Scans the
  // sites of the unit cell and of its neighboring cells, i.e. the same set of
  // sites that construct_WS_cell() uses to build the cell faces.  Lattice
  // coordinates are fractional coordinates of the unit cell spanned by a1, a2,
  // a3, so a neighboring cell is offset by whole numbers in each of them.

  Lattice *const lattice = domain->lattice;
  const int nlayer = (domain->dimension == 2) ? 0 : 1;

  double x0 = lattice->basis[0][0];
  double y0 = lattice->basis[0][1];
  double z0 = lattice->basis[0][2];
  lattice->lattice2box(x0, y0, z0);

  double drsq_min = BIG;
  for (int j = 0; j < lattice->nbasis; j++)
    for (int n1 = -1; n1 <= 1; n1++)
      for (int n2 = -1; n2 <= 1; n2++)
        for (int n3 = -nlayer; n3 <= nlayer; n3++) {
          if ((j == 0) && (n1 == 0) && (n2 == 0) && (n3 == 0)) continue;
          double x = lattice->basis[j][0] + n1;
          double y = lattice->basis[j][1] + n2;
          double z = lattice->basis[j][2] + n3;
          lattice->lattice2box(x, y, z);
          const double dx = x - x0;
          const double dy = y - y0;
          const double dz = z - z0;
          const double drsq = dx * dx + dy * dy + dz * dz;
          if ((drsq > SMALL) && (drsq < drsq_min)) drsq_min = drsq;
        }

  if (drsq_min >= BIG)
    error->all(FLERR, Error::NOLASTLINE,
               "Could not determine the nearest neighbor distance of the lattice "
               "used by compute frenkel");

  return sqrt(drsq_min);
}

/****************************************************************************/

void ComputeFrenkel::update_cutoffs(double scale)
{
  // Convert the cluster connection distances from multiples of the nearest
  // neighbor distance to distance units.  The scale factor is 1.0 unless the
  // reference sites have been rescaled with the box.  The search and binning
  // cutoff must cover both of them and is bounded from below, so that small
  // connection distances cannot break the assignment of atoms to sites.

  cut_vac = dr_vac * dnn * scale;
  cut_int = dr_int * dnn * scale;
  cutoff = MAX(MIN_SEARCH_DISTANCE * dnn * scale, MAX(cut_vac, cut_int));
  binwidth = cutoff;
}

/****************************************************************************/

void ComputeFrenkel::put_sites_in_bins()
{
  // Each site is assigned to a unique bin of width cutoff.  Only sites owned by
  // this process are binned: the atom-to-site assignment in find_defects() must
  // never pick a ghost site, because the occupancy of a site is tallied by the
  // process that owns it.  Ghost sites are still connected to nearby local sites
  // through the per-site neighbor lists that construct_site_nlists() builds from
  // these bins.  The bins tile the subdomain in the coordinates of its bounds
  // (fractional coordinates for a triclinic box, see box2bin()) and are at least
  // as wide as the cutoff, so all sites within the cutoff of a point are in its
  // bin or in the adjacent ones.
  const double *const sublo = domain->triclinic ? domain->sublo_lamda : domain->sublo;
  const double *const subhi = domain->triclinic ? domain->subhi_lamda : domain->subhi;
  double cut[3];
  cutoff2bin(binwidth, cut);
  for (int d = 0; d < 3; d++) {
    const double len = subhi[d] - sublo[d];
    nlatbins[d] = MAX(1, static_cast<int>(len / cut[d]));
    binlo[d] = sublo[d];
    binsize[d] = len / nlatbins[d];
  }
  const int nbins = nlatbins[0] * nlatbins[1] * nlatbins[2];

  // Temporary array for counting the sites of each bin
  int ***binindex =
      memory->create(binindex, nlatbins[0], nlatbins[1], nlatbins[2], "ComputeFrenkel:binindex");
  int *const count = binindex[0][0];
  for (int i = 0; i < nbins; i++) count[i] = 0;

  // First pass: count the sites per bin, so that the capacity of the bins is
  // known before they are allocated.  Growing the last dimension of the bin
  // array later is not an option: memory->grow() reallocates the data block and
  // then relinks the pointers using the new stride, which scrambles the bin
  // contents stored so far.
  int i, j, k;
  for (int n = 0; n < nlatsites; n++) {
    find_closest_bin(latsites[n], i, j, k);
    binindex[i][j][k] += 1;
  }
  nlatbins[3] = domain->lattice->nbasis * BIN_GROW_SIZE;
  for (int m = 0; m < nbins; m++) nlatbins[3] = MAX(nlatbins[3], count[m]);

  // Create the bins and mark all their slots as unused
  memory->destroy(latbins);
  memory->create(latbins, nlatbins[0], nlatbins[1], nlatbins[2], nlatbins[3],
                 "ComputeFrenkel:latbins");
  int *const slot = latbins[0][0][0];
  for (int m = 0; m < nbins * nlatbins[3]; m++) slot[m] = -1;

  // Second pass: store the indices of all local lattice sites in their bin
  for (int m = 0; m < nbins; m++) count[m] = 0;
  for (int n = 0; n < nlatsites; n++) {
    find_closest_bin(latsites[n], i, j, k);
    latbins[i][j][k][binindex[i][j][k]++] = n;
  }

  // Deallocate our counting array
  memory->destroy(binindex);

  // remember which box these bins belong to (see find_defects())
  for (int d = 0; d < 3; ++d) {
    bin_boxlo[d] = domain->boxlo[d];
    bin_boxhi[d] = domain->boxhi[d];
  }
  bin_tilt[0] = domain->xy;
  bin_tilt[1] = domain->xz;
  bin_tilt[2] = domain->yz;
}

/****************************************************************************/

void ComputeFrenkel::find_closest_bin(const double *r, int &i, int &j, int &k)
{
  // Returns the bin that contains the point r.  A point outside the subdomain
  // goes to the bin at the edge of the subdomain or, when the subdomain spans
  // the periodic box in that direction, to the bin of its periodic image.

  const int me = comm->me;
  double c[3];
  box2bin(r, c);
  int idx[3];
  for (int d = 0; d < 3; d++) {
    idx[d] = static_cast<int>(std::floor((c[d] - binlo[d]) / binsize[d]));
    if (domain->periodicity[d] && (comm->procneigh[d][0] == me)) {
      idx[d] %= nlatbins[d];
      if (idx[d] < 0) idx[d] += nlatbins[d];
    } else {
      idx[d] = MIN(idx[d], nlatbins[d] - 1);
      idx[d] = MAX(idx[d], 0);
    }
  }
  i = idx[0];
  j = idx[1];
  k = idx[2];
}

/****************************************************************************/

void ComputeFrenkel::bin_pbc(int &i, int &j, int &k)
{
  const int me = comm->me;

  if (i < 0) {
    if (domain->xperiodic && comm->procneigh[0][0] == me)
      i = nlatbins[0] - 1;
    else
      i = 0;
  } else if (i >= nlatbins[0]) {
    if (domain->xperiodic && comm->procneigh[0][1] == me)
      i = 0;
    else
      i = nlatbins[0] - 1;
  }
  if (j < 0) {
    if (domain->yperiodic && comm->procneigh[1][0] == me)
      j = nlatbins[1] - 1;
    else
      j = 0;
  } else if (j >= nlatbins[1]) {
    if (domain->yperiodic && comm->procneigh[1][1] == me)
      j = 0;
    else
      j = nlatbins[1] - 1;
  }
  if (k < 0) {
    if (domain->zperiodic && comm->procneigh[2][0] == me)
      k = nlatbins[2] - 1;
    else
      k = 0;
  } else if (k >= nlatbins[2]) {
    if (domain->zperiodic && comm->procneigh[2][1] == me)
      k = 0;
    else
      k = nlatbins[2] - 1;
  }
}

/****************************************************************************/

int ComputeFrenkel::closest_basis_site(const double *x)
{
  // Index of the basis site of the lattice that is closest to the point x (in
  // box units), considering all unit cells.  This selects the Wigner-Seitz cell
  // for a reference site read from a file.

  Lattice *const lattice = domain->lattice;
  double o[3] = {0.0, 0.0, 0.0};
  lattice->lattice2box(o[0], o[1], o[2]);
  double f[3] = {x[0], x[1], x[2]};
  lattice->box2lattice(f[0], f[1], f[2]);

  int best = 0;
  double bestsq = BIG;
  for (int m = 0; m < lattice->nbasis; m++) {
    // fractional distance to the closest copy of basis site m, converted to box units
    double d[3];
    for (int k = 0; k < 3; k++) {
      d[k] = f[k] - lattice->basis[m][k];
      d[k] -= std::round(d[k]);
    }
    lattice->lattice2box(d[0], d[1], d[2]);
    const double dx = d[0] - o[0];
    const double dy = d[1] - o[1];
    const double dz = d[2] - o[2];
    const double dsq = dx * dx + dy * dy + dz * dz;
    if (dsq < bestsq) {
      bestsq = dsq;
      best = m;
    }
  }
  return best;
}

/****************************************************************************/

void ComputeFrenkel::construct_WS_cell()
{
  // Constructs the Wigner-Seitz cell of every basis site of the lattice in box
  // units.  A face of the cell of site b is the plane that bisects the line
  // from b to another site j, so its normal is half of that line, and a point
  // r (relative to b) is on the same side of the face as b if r.n <= n.n.  The
  // candidate sites j are those of the unit cell and its neighboring cells.
  // Lattice coordinates are fractional coordinates of the unit cell spanned by
  // a1, a2, a3, so a neighboring cell is offset by whole numbers in each of
  // them; converting to box units applies the lengths and angles of a1, a2, a3
  // and the orientation of the lattice.  Sites of the same unit cell can have
  // differently oriented surroundings (e.g. in the hcp and diamond lattices),
  // so each basis site gets its own cell.  With rescale yes, the sites have
  // been stretched with the box, so the cells are built from the stretched
  // positions and remain the Wigner-Seitz cells of the reference sites.

  Lattice *const lattice = domain->lattice;
  const int nbasis = lattice->nbasis;
  const int nlayer = (domain->dimension == 2) ? 0 : 1;
  nnormal = 9 * (2 * nlayer + 1) * nbasis - 1;
  memory->destroy(normal);
  memory->create(normal, nbasis * nnormal, 4, "ComputeFrenkel:normal");

  std::vector<std::array<double, 4>> faces;
  for (int b = 0; b < nbasis; b++) {
    double x0 = lattice->basis[b][0];
    double y0 = lattice->basis[b][1];
    double z0 = lattice->basis[b][2];
    lattice->lattice2box(x0, y0, z0);

    faces.clear();
    for (int j = 0; j < nbasis; j++)
      for (int n1 = -1; n1 <= 1; n1++)
        for (int n2 = -1; n2 <= 1; n2++)
          for (int n3 = -nlayer; n3 <= nlayer; n3++) {
            if ((j == b) && (n1 == 0) && (n2 == 0) && (n3 == 0)) continue;
            double x = lattice->basis[j][0] + n1;
            double y = lattice->basis[j][1] + n2;
            double z = lattice->basis[j][2] + n3;
            lattice->lattice2box(x, y, z);
            const double nx = 0.5 * (x - x0) * ws_scale[0];
            const double ny = 0.5 * (y - y0) * ws_scale[1];
            const double nz = 0.5 * (z - z0) * ws_scale[2];
            faces.push_back({nx, ny, nz, nx * nx + ny * ny + nz * nz});
          }

    // test the closest faces first, since they reject most points
    std::stable_sort(faces.begin(), faces.end(),
                     [](const std::array<double, 4> &a, const std::array<double, 4> &c) {
                       return a[3] < c[3];
                     });
    for (int i = 0; i < nnormal; i++)
      for (int k = 0; k < 4; k++) normal[b * nnormal + i][k] = faces[i][k];
  }
}

/****************************************************************************/

int ComputeFrenkel::owner_site(int n, int k)
{
  // Returns the local site whose Wigner-Seitz cell contains atom n, starting
  // from its closest local site k, or -1 if the atom belongs to a site of
  // another process or to no site at all.  The cells are exact, so they fill
  // space without gaps or overlaps, and an atom that is offered to its closest
  // site on more than one process (as a local atom on one and as a ghost atom
  // on others) is accepted only once.
  //
  // An atom on a face of the cell is equally close to two or more sites.  Like
  // a point on the boundary between two subdomains, it must belong to only one
  // of them, so the faces toward sites that come before the center of the cell
  // in the order of x, then y, then z coordinates are excluded from the cell
  // and the others are included.  The processes owning the sites decide this
  // alike from the directions of the faces.  If the closest local site is not
  // the one that keeps the atom, the atom moves to the equally close site that
  // comes first.  When that site is not local, it is on another process or does
  // not exist (e.g. outside a region), and the atom is not counted here.

  for (int step = 0; step < MAX_SITE_STEPS; ++step) {
    double r[3];
    domain->closest_image(latsites[k], atom->x[n], r);
    const double dx = r[0] - latsites[k][0];
    const double dy = r[1] - latsites[k][1];
    const double dz = r[2] - latsites[k][2];

    // a point r (relative to the site) is inside the face with normal n if
    // r.n <= n.n, and on the face if r.n is equal to n.n within the tolerance
    const double *const *const face = normal + site_basis[k] * nnormal;
    int first = -1;    // face toward the equally close site that comes first
    for (int i = 0; i < nnormal; i++) {
      const double tol = TIE_TOLERANCE * face[i][3];
      const double diff = dx * face[i][0] + dy * face[i][1] + dz * face[i][2] - face[i][3];
      if (diff > tol) return -1;
      if ((diff >= -tol) && face_precedes(face[i]) &&
          ((first < 0) || face_less(face[i], face[first])))
        first = i;
    }
    if (first < 0) return k;

    // the other site is at twice the normal from the center of the cell
    const double x[3] = {latsites[k][0] + 2.0 * face[first][0],
                         latsites[k][1] + 2.0 * face[first][1],
                         latsites[k][2] + 2.0 * face[first][2]};
    k = local_site_at(x, 0.02 * sqrt(face[first][3]));
    if (k < 0) return -1;
  }
  return -1;
}

/****************************************************************************/

int ComputeFrenkel::local_site_at(const double *x, double tol)
{
  // Returns the index of the local site within distance tol of the point x, or
  // -1 if there is none.

  const double tolsq = tol * tol;
  int i, j, k;
  find_closest_bin(x, i, j, k);
  for (int ii = i - 1; ii <= i + 1; ii++)
    for (int jj = j - 1; jj <= j + 1; jj++)
      for (int kk = k - 1; kk <= k + 1; kk++) {
        int bi = ii, bj = jj, bk = kk;
        bin_pbc(bi, bj, bk);
        for (int m = 0; m < nlatbins[3]; m++) {
          const int s = latbins[bi][bj][bk][m];
          if (s < 0) break;
          double dx = latsites[s][0] - x[0];
          double dy = latsites[s][1] - x[1];
          double dz = latsites[s][2] - x[2];
          domain->minimum_image(FLERR, dx, dy, dz);
          if (dx * dx + dy * dy + dz * dz <= tolsq) return s;
        }
      }
  return -1;
}

/****************************************************************************/

bool ComputeFrenkel::tag_is_already_in_occupancy_list(tagint tag, int site)
{

  for (int i = 0; (i < MAX_OCCUPANTS) && (occupant_tag[site][i] > 0); i++)
    if (occupant_tag[site][i] == tag) return true;
  return false;
}

/****************************************************************************/

int ComputeFrenkel::next_free_occupant_tag_index(int s, int linenum)
{
  // Returns the index of the next available occupant tag for site s
  int i;
  for (i = 0; i < MAX_OCCUPANTS && occupant_tag[s][i] > 0;
       i++);    // that is, just increment i until we reach the next available index
  if (i >= MAX_OCCUPANTS)
    error->one(__FILE__, linenum, Error::NOLASTLINE,
               "Greater than {} atoms near a site; incorrect lattice, perhaps?", MAX_OCCUPANTS);
  return i;
}

/****************************************************************************/

void ComputeFrenkel::rescale_lattice_sites()
{
  if (!rescale) return;

  double xprd0, yprd0, zprd0;
  xprd0 = (old_boxhi[0] - old_boxlo[0]);
  yprd0 = (old_boxhi[1] - old_boxlo[1]);
  zprd0 = (old_boxhi[2] - old_boxlo[2]);

  double xcontract, ycontract, zcontract;
  xcontract = domain->xprd / xprd0;
  ycontract = domain->yprd / yprd0;
  zcontract = domain->zprd / zprd0;

  for (int k = 0; k < nlatsites; k++) {
    latsites[k][0] = (latsites0[k][0] - old_boxlo[0]) * xcontract + domain->boxlo[0];
    latsites[k][1] = (latsites0[k][1] - old_boxlo[1]) * ycontract + domain->boxlo[1];
    latsites[k][2] = (latsites0[k][2] - old_boxlo[2]) * zcontract + domain->boxlo[2];
  }

  // rebuild the Wigner-Seitz cells for the stretched sites
  ws_scale[0] = xcontract;
  ws_scale[1] = ycontract;
  ws_scale[2] = zcontract;
  construct_WS_cell();

  // The reference sites and thus their nearest neighbor distance have changed
  // with the box, so the connection distances derived from it must follow.
  const double scale = (domain->dimension == 2) ? sqrt(xcontract * ycontract)
                                                : cbrt(xcontract * ycontract * zcontract);
  update_cutoffs(scale);
}

/****************************************************************************/

template <typename TYPE>
void ComputeFrenkel::reallocate_array(TYPE **&array, int x1, int y1, int x2, int y2)
{
  // Reallocates array[x1][y1] to array[x2][y2].  Both x2 and y2 can differ
  // from x1 and y1.  Note that if y1 == y2, you should use memory->grow.
  TYPE **arr2 = array;    // Now we just need a dee2
  memory->create(array, x2, y2, "ComputeFrenkel:reallocate2");
  for (int i = 0; i < x2; i++)
    for (int j = 0; j < y2; j++)
      if (i < x1 && j < y1)
        array[i][j] = arr2[i][j];
      else
        array[i][j] = TYPE();
  memory->destroy(arr2);
}

/****************************************************************************/

template <typename TYPE>
void ComputeFrenkel::reallocate_array(TYPE ***&array, int x1, int y1, int z1, int x2, int y2,
                                      int z2)
{

  // Reallocates array[x1][y1][z1] to array[x2][y2][z2].  x2, y2, and z2 can
  // differ from x1, y1, and z1.  Note that if y1 == y2 and z1 == z2, you
  // should use memory->grow.
  TYPE ***arr2 = array;    // Now we just need a dee2
  memory->create(array, x2, y2, z2, "ComputeFrenkel:reallocate3");
  for (int i = 0; i < x2; i++)
    for (int j = 0; j < y2; j++)
      for (int k = 0; k < z2; k++)
        if (i < x1 && j < y1 && k < z1)
          array[i][j][k] = arr2[i][j][k];
        else
          array[i][j][k] = TYPE();
  memory->destroy(arr2);
}

/****************************************************************************/

int ComputeFrenkel::process_neighbor(int x, int y, int z)
{
  // Returns the rank of the process with relative coordinates (x,y,z).
  // This process is (0,0,0).
  int rank = MPI_PROC_NULL;
  if (x == 0 && y == 0 && z == 0) return comm->me;

  int a = comm->myloc[0], b = comm->myloc[1], c = comm->myloc[2];
  if (domain->xperiodic) a = (a + comm->procgrid[0] + x) % comm->procgrid[0];
  if (domain->yperiodic) b = (b + comm->procgrid[1] + y) % comm->procgrid[1];
  if (domain->zperiodic) c = (c + comm->procgrid[2] + z) % comm->procgrid[2];
  if (a < 0 || b < 0 || c < 0) {
    rank = MPI_PROC_NULL;
    error->warning(FLERR, "Domain is inconsistent (got MPI_PROC_NULL next door)");
  } else
    rank = comm->grid2proc[a][b][c];
  return rank;
}

/****************************************************************************/

double ComputeFrenkel::memory_usage()
{
  double nbytes = 0.0;
  if (nlatsites == 0) return nbytes;
  nbytes += (atom->nmax) * sizeof(mindist[0]);
  nbytes += nlatsites * sizeof(site_mindist[0]);
  nbytes += (nlatsites + nlatghosts) * sizeof(noccupants[0]);
  nbytes += nlatsites * MAX_OCCUPANTS * sizeof(occupant_tag[0][0]);
  nbytes += (double) nnormal * domain->lattice->nbasis * 4 * sizeof(normal[0][0]);
  nbytes += nlatsites * sizeof(site_basis[0]);
  nbytes += (nlatsites + nlatghosts) * 3 * sizeof(latsites[0][0]);
  nbytes += (nlatsites + nlatghosts) * sizeof(site_tag[0]);
  nbytes +=
      (double) nlatbins[0] * nlatbins[1] * nlatbins[2] * nlatbins[3] * sizeof(latbins[0][0][0][0]);
  nbytes += (nlatsites + nlatghosts) * (nlist.empty() ? 0 : nlist[0].size()) * sizeof(tagint);
  nbytes += nlatsites * sizeof(tagint);          // clusterID
  nbytes += 2.0 * noccupied * sizeof(int);       // cluster_size, cluster_nsites
  nbytes += 3.0 * noccupied * sizeof(double);    // cluster_center
  nbytes += noccupied * sizeof(tagint);          // occupied_cluster_ID;
  return nbytes;
}
