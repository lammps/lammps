/* ----------------------------------------------------------------------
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
   Contributing authors: Jacob Tavenner
------------------------------------------------------------------------- */

#include "fix_neighbor_swap.h"

#include "angle.h"
#include "atom.h"
#include "bond.h"
#include "citeme.h"
#include "comm.h"
#include "compute.h"
#include "dihedral.h"
#include "domain.h"
#include "error.h"
#include "fix.h"
#include "force.h"
#include "graphics.h"
#include "group.h"
#include "improper.h"
#include "kspace.h"
#include "math_extra.h"
#include "math_special.h"
#include "memory.h"
#include "modify.h"
#include "neighbor.h"
#include "pair.h"
#include "random_park.h"
#include "region.h"
#include "suffix.h"
#include "update.h"

#include <cfloat>
#include <cmath>
#include <cstring>
#include <unordered_set>

using namespace LAMMPS_NS;
using namespace FixConst;
using MathExtra::distsq3;
using MathSpecial::square;

static const char cite_fix_neighbor_swap[] =
    "fix neighbor/swap command: https://doi.org/10.1016/j.commatsci.2022.111929\n\n"
    "@Article{Tavenner2023111929,\n"
    " author = {Jacob P. Tavenner and Mikhail I. Mendelev and John W. Lawson},\n"
    " title = {Molecular dynamics based kinetic Monte Carlo simulation for accelerated "
    "diffusion},\n"
    " journal = {Computational Materials Science},\n"
    " year = {2023},\n"
    " volume = {218},\n"
    " pages = {111929}\n"
    " url = {https://dx.doi.org/10.1016/j.commatsci.2022.111929}\n"
    "}\n\n";

/* ---------------------------------------------------------------------- */

FixNeighborSwap::FixNeighborSwap(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), region(nullptr), idregion(nullptr), type_list(nullptr), rate_list(nullptr),
    qtype(nullptr), mtype(nullptr), sqrt_mass_ratio(nullptr), voro_neighbor_list(nullptr),
    local_swap_iatom_list(nullptr), local_swap_neighbor_list(nullptr),
    local_swap_type_list(nullptr), local_swap_probability(nullptr), random_equal(nullptr),
    id_voro(nullptr), c_voro(nullptr), c_pe(nullptr), imgobjs(nullptr), imgparms(nullptr)
{
  if (narg < 10) utils::missing_cmd_args(FLERR, "fix neighbor/swap", error);

  dynamic_group_allow = 1;

  vector_flag = 1;
  size_vector = 2;
  global_freq = 1;
  extvector = 0;
  restart_global = 1;
  time_depend = 1;

  // no visualization without an atom map
  if (atom->map_style == Atom::MAP_NONE) {
    vizsteps = 0;
  } else {
    vizsteps = 1000;
  }

  if (lmp->citeme) lmp->citeme->add(cite_fix_neighbor_swap);

  // required args

  nevery = utils::inumeric(FLERR, arg[3], false, lmp);
  if (nevery <= 0)
    error->all(FLERR, 3, "Illegal fix neighbor/swap command nevery value: {}", nevery);

  ncycles = utils::inumeric(FLERR, arg[4], false, lmp);
  if (ncycles < 0)
    error->all(FLERR, 4, "Illegal fix neighbor/swap command ncycles value: {}", ncycles);

  seed = utils::inumeric(FLERR, arg[5], false, lmp);
  if (seed <= 0) error->all(FLERR, 5, "Illegal fix neighbor/swap command seed value: {}", seed);

  double temperature = utils::numeric(FLERR, arg[6], false, lmp);
  if (temperature <= 0.0)
    error->all(FLERR, 6, "Illegal fix neighbor/swap command temperature value: {}", temperature);

  double r_0 = utils::numeric(FLERR, arg[7], false, lmp);
  if (r_0 <= 0.0) error->all(FLERR, 7, "Illegal fix neighbor/swap command R0 value: {}", r_0);

  beta = 1.0 / (force->boltz * temperature);
  inv_r_0 = 1.0 / r_0;

  // Voro compute check

  id_voro = utils::strdup(arg[8]);
  c_voro = modify->get_compute_by_id(id_voro);
  if (!c_voro) error->all(FLERR, 8, "Could not find voronoi compute ID {}", id_voro);
  if (c_voro->local_flag == 0)
    error->all(FLERR, 8, "Voronoi compute {} does not compute local info", id_voro);
  if (c_voro->size_local_cols != 3)
    error->all(FLERR, "Voronoi compute {} does not give i, j, size as expected", id_voro);

  // defaults and allocations for options

  ke_flag = 1;
  diff_flag = 0;
  rates_flag = 0;
  nswaptypes = 0;

  memory->create(type_list, atom->ntypes, "neighbor/swap:type_list");
  memory->create(rate_list, atom->ntypes, "neighbor/swap:rate_list");

  // read options from end of input line

  options(narg - 9, &arg[9]);

  // random number generator, same for all procs

  random_equal = new RanPark(lmp, seed);

  // set up reneighboring

  force_reneighbor = 1;
  next_reneighbor = update->ntimestep + 1;

  // zero out counters

  nswap_attempts = 0.0;
  nswap_successes = 0.0;
  atom_swap_nmax = 0;

  // set comm size needed by this Fix

  comm_forward = 1;
  if (atom->q_flag) comm_forward++;
  if ((ke_flag != 0) && (atom->rmass_flag != 0)) comm_forward++;
}

/* ---------------------------------------------------------------------- */

FixNeighborSwap::~FixNeighborSwap()
{
  memory->destroy(type_list);
  memory->destroy(rate_list);
  memory->destroy(qtype);
  memory->destroy(mtype);
  memory->destroy(sqrt_mass_ratio);
  memory->destroy(local_swap_iatom_list);
  memory->destroy(local_swap_neighbor_list);
  memory->destroy(local_swap_probability);
  memory->destroy(local_swap_type_list);
  delete[] idregion;
  delete[] id_voro;
  delete random_equal;
  memory->destroy(imgobjs);
  memory->destroy(imgparms);
}

// helper function: detect known keywords
namespace {
// NOLINTNEXTLINE
const std::unordered_set<std::string> known_keywords = {"region", "ke", "types", "diff", "rates"};

bool is_keyword(const std::string &arg)
{
  return known_keywords.find(arg) != known_keywords.end();
}
}    // namespace

/* ----------------------------------------------------------------------
   parse optional parameters at end of input line
------------------------------------------------------------------------- */

void FixNeighborSwap::options(int narg, char **arg)
{
  // either "types" or "diff" option is required

  if (narg < 0) utils::missing_cmd_args(FLERR, "fix neighbor/swap", error);

  int ntypes = atom->ntypes;
  int ioffset = 9;    // first 9 arguments are fixed and handled in constructor
  int iarg = 0;
  while (iarg < narg) {
    if (strcmp(arg[iarg], "region") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix neighbor/swap region", error);
      delete[] idregion;
      idregion = utils::strdup(arg[iarg + 1]);
      region = domain->get_region_by_id(idregion);
      if (!region)
        error->all(FLERR, iarg + 1 + ioffset, "Region ID {} for fix neighbor/swap does not exist",
                   idregion);
      iarg += 2;
    } else if (strcmp(arg[iarg], "ke") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix neighbor/swap ke", error);
      ke_flag = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "types") == 0) {
      const int types_arg = iarg + ioffset;
      if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix neighbor/swap types", error);
      if (diff_flag)
        error->all(FLERR, types_arg, "Cannot use 'diff' and 'types' keywords together");
      if (nswaptypes != 0)
        error->all(FLERR, types_arg, "Cannot use 'types' keyword multiple times");
      iarg++;
      while (iarg < narg) {
        if (is_keyword(arg[iarg])) break;
        if (nswaptypes >= ntypes)
          error->all(FLERR, iarg + ioffset, "Too many arguments to fix neighbor/swap types");
        type_list[nswaptypes] = utils::expand_type_int(FLERR, arg[iarg], Atom::ATOM, lmp);
        nswaptypes++;
        iarg++;
      }
      if (nswaptypes < 2)
        error->all(FLERR, types_arg, "Must specify at least 2 types with fix neighbor/swap types");
    } else if (strcmp(arg[iarg], "diff") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix neighbor/swap diff", error);
      if (diff_flag) error->all(FLERR, iarg + ioffset, "Cannot use 'diff' keyword multiple times");
      if (nswaptypes != 0)
        error->all(FLERR, iarg + ioffset, "Cannot use 'diff' and 'types' keywords together");
      type_list[nswaptypes] = utils::inumeric(FLERR, arg[iarg + 1], false, lmp);
      diff_flag = 1;
      nswaptypes++;
      iarg += 2;
    } else if (strcmp(arg[iarg], "rates") == 0) {
      if (iarg + ntypes >= narg) utils::missing_cmd_args(FLERR, "fix neighbor/swap rates", error);
      iarg++;
      int i = 0;
      while (iarg < narg) {
        if (is_keyword(arg[iarg])) break;
        if (i >= ntypes)
          error->all(FLERR, iarg + ioffset, "Too many values (> {}) for fix neighbor/swap rates",
                     ntypes);
        rate_list[i] = utils::numeric(FLERR, arg[iarg], false, lmp);
        i++;
        iarg++;
      }
      rates_flag = 1;
      if (i != ntypes)
        error->all(FLERR, "Fix neighbor/swap rates keyword must have exactly {} arguments", ntypes);
    } else
      error->all(FLERR, "Unknown fix neighbor/swap keyword: {}", arg[iarg]);
  }

  // checks

  if ((!nswaptypes) && (!diff_flag))
    error->all(FLERR, Error::NOLASTLINE,
               "Must specify either 'types' or 'diff' keyword with fix neighbor/swap");
}

/* ---------------------------------------------------------------------- */

int FixNeighborSwap::modify_param(int narg, char **arg)
{
  if (strcmp(arg[0], "vizsteps") == 0) {
    if (narg < 2) utils::missing_cmd_args(FLERR, "fix_modify neighbor/swap", error);
    vizsteps = utils::inumeric(FLERR, arg[1], false, lmp);
    return 2;
  }

  return 0;
}

/* ---------------------------------------------------------------------- */

int FixNeighborSwap::setmask()
{
  int mask = 0;
  mask |= PRE_EXCHANGE;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixNeighborSwap::init()
{
  if (force->pair && (force->pair->suffix_flag & Suffix::INTEL))
    error->all(FLERR, Error::NOLASTLINE, "Fix {} is not compatible with /intel pair styles", style);

  c_pe = modify->get_compute_by_id("thermo_pe");
  if (!c_pe) error->all(FLERR, Error::NOLASTLINE, "Could not find 'thermo_pe' compute");

  c_voro = modify->get_compute_by_id(id_voro);
  if (!c_voro)
    error->all(FLERR, Error::NOLASTLINE, "Could not find voronoi compute ID {}", id_voro);

  // set index and check validity of region

  if (idregion) {
    region = domain->get_region_by_id(idregion);
    if (!region)
      error->all(FLERR, Error::NOLASTLINE, "Region {} for fix neighbor/swap does not exist",
                 idregion);
  }

  for (int iswaptype = 0; iswaptype < nswaptypes; iswaptype++)
    if (type_list[iswaptype] <= 0 || type_list[iswaptype] > atom->ntypes)
      error->all(FLERR, "Invalid atom type in fix neighbor/swap command");

  // free any per-run arrays from a previous init() call

  memory->destroy(qtype);
  memory->destroy(mtype);
  memory->destroy(sqrt_mass_ratio);
  qtype_valid.clear();
  mtype_valid.clear();

  // refresh comm_forward in case per-atom properties changed before init()

  comm_forward = 1;
  if (atom->q_flag) comm_forward++;
  if ((ke_flag != 0) && (atom->rmass_flag != 0)) comm_forward++;

  const int ntypes = atom->ntypes;
  std::vector<int> check_types;
  if (diff_flag) {
    check_types.reserve(ntypes);
    for (int t = 1; t <= ntypes; t++) check_types.push_back(t);
  } else {
    check_types.assign(type_list, type_list + nswaptypes);
  }

  int *type = atom->type;
  if (atom->q_flag) {
    double qmax, qmin;
    int firstall, first;
    memory->create(qtype, ntypes + 1, "neighbor/swap:qtype");
    qtype_valid.assign(ntypes + 1, 0);
    for (int t = 0; t <= ntypes; t++) qtype[t] = 0.0;

    for (int itype : check_types) {
      first = 1;
      for (int i = 0; i < atom->nlocal; i++) {
        if (atom->mask[i] & groupbit) {
          if (type[i] == itype) {
            if (first > 0) {
              qtype[itype] = atom->q[i];
              first = 0;
            } else if (qtype[itype] != atom->q[i])
              first = -1;
          }
        }
      }
      MPI_Allreduce(&first, &firstall, 1, MPI_INT, MPI_MIN, world);
      if (firstall < 0)
        error->all(FLERR, Error::NOLASTLINE,
                   "All atoms of a swapped type must have the same charge");
      if (firstall > 0) {
        if ((!diff_flag) || (itype == type_list[0]))
          error->all(FLERR, Error::NOLASTLINE,
                     "At least one atom of each swapped type must be present to define charges");
        continue;
      }
      if (first) qtype[itype] = -DBL_MAX;
      MPI_Allreduce(&qtype[itype], &qmax, 1, MPI_DOUBLE, MPI_MAX, world);
      if (first) qtype[itype] = DBL_MAX;
      MPI_Allreduce(&qtype[itype], &qmin, 1, MPI_DOUBLE, MPI_MIN, world);
      if (qmax != qmin)
        error->all(FLERR, Error::NOLASTLINE,
                   "All atoms of a swapped type must have the same charge");
      qtype[itype] = qmax;
      qtype_valid[itype] = 1;
    }
  }

  // if we have per-atom masses and ke_flag is enabled, check that rmass is
  // positive, finite, and consistent with type, and record per-type values
  if ((ke_flag != 0) && (atom->rmass_flag != 0)) {
    double mmax, mmin;
    int firstall, first;
    memory->create(mtype, ntypes + 1, "neighbor/swap:mtype");
    mtype_valid.assign(ntypes + 1, 0);
    for (int t = 0; t <= ntypes; t++) mtype[t] = 0.0;

    for (int itype : check_types) {
      first = 1;
      for (int i = 0; i < atom->nlocal; i++) {
        if (atom->mask[i] & groupbit) {
          if (type[i] == itype) {
            const double mi = atom->rmass[i];
            if ((!(mi > 0.0)) || (!std::isfinite(mi))) {
              first = -2;
            } else if (first > 0) {
              mtype[itype] = mi;
              first = 0;
            } else if ((first == 0) && (mtype[itype] != mi)) {
              first = -1;
            }
          }
        }
      }
      MPI_Allreduce(&first, &firstall, 1, MPI_INT, MPI_MIN, world);
      if (firstall == -2)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix neighbor/swap requires positive finite per-atom masses when ke is enabled");
      if (firstall < 0)
        error->all(FLERR, Error::NOLASTLINE,
                   "All atoms of a swapped type must have the same per-atom mass");
      if (firstall > 0) {
        if ((!diff_flag) || (itype == type_list[0]))
          error->all(FLERR, Error::NOLASTLINE,
                     "At least one atom of each swapped type must be present to define masses");
        continue;
      }
      if (first) mtype[itype] = -DBL_MAX;
      MPI_Allreduce(&mtype[itype], &mmax, 1, MPI_DOUBLE, MPI_MAX, world);
      if (first) mtype[itype] = DBL_MAX;
      MPI_Allreduce(&mtype[itype], &mmin, 1, MPI_DOUBLE, MPI_MIN, world);
      if (mmax != mmin)
        error->all(FLERR, Error::NOLASTLINE,
                   "All atoms of a swapped type must have the same per-atom mass");
      mtype[itype] = mmax;
      mtype_valid[itype] = 1;
    }
  }

  if (ke_flag) {
    memory->create(sqrt_mass_ratio, ntypes + 1, ntypes + 1, "neighbor/swap:sqrt_mass_ratio");
    if (atom->rmass_flag) {
      for (int itype = 1; itype <= ntypes; itype++) {
        for (int jtype = 1; jtype <= ntypes; jtype++) {
          if ((mtype_valid[itype] != 0) && (mtype_valid[jtype] != 0))
            sqrt_mass_ratio[itype][jtype] = sqrt(mtype[itype] / mtype[jtype]);
          else
            sqrt_mass_ratio[itype][jtype] = 1.0;
        }
      }
    } else {
      for (int itype = 1; itype <= ntypes; itype++) {
        for (int jtype = 1; jtype <= ntypes; jtype++) {
          sqrt_mass_ratio[itype][jtype] = sqrt(atom->mass[itype] / atom->mass[jtype]);
        }
      }
    }
  }

  // check to see if itype and jtype cutoffs are the same
  // if not, reneighboring will be needed between swaps

  unequal_cutoffs = false;
  if (force->pair) {
    double **cutsq = force->pair->cutsq;
    const int itype = type_list[0];
    for (int jtype : check_types) {
      for (int ktype = 1; ktype <= ntypes; ktype++) {
        if (cutsq[itype][ktype] != cutsq[jtype][ktype]) {
          unequal_cutoffs = true;
          break;
        }
      }
      if (unequal_cutoffs) break;
    }
  }
}

/* ----------------------------------------------------------------------
   attempt Monte Carlo swaps
------------------------------------------------------------------------- */

void FixNeighborSwap::pre_exchange()
{
  // just return if should not be called on this timestep

  if (next_reneighbor != update->ntimestep) return;

  // ensure current system is ready to compute energy

  if (domain->triclinic) domain->x2lamda(atom->nlocal);
  domain->pbc();
  if (domain->box_change) {
    domain->reset_box();
    comm->setup();
    if (neighbor->style) neighbor->setup_bins();
  }
  comm->exchange();
  comm->borders();
  if (domain->triclinic) domain->lamda2x(atom->nlocal + atom->nghost);
  if (modify->has_fixes(FixConst::PRE_NEIGHBOR)) modify->pre_neighbor();
  neighbor->build(1);

  // energy_stored = energy of current state
  // will be updated after accepted swaps

  energy_stored = energy_full();

  // attempt Ncycle atom swaps

  int nsuccess = 0;
  update_iswap_atoms_list();
  for (int i = 0; i < ncycles; i++) nsuccess += attempt_swap();

  // udpate MC stats

  nswap_attempts += ncycles;
  nswap_successes += nsuccess;

  next_reneighbor = update->ntimestep + nevery;

  // if visualization support is enabled, age vizatoms and remove expired ones
  if (vizsteps > 0) {
    std::vector<tagint> eraseme;
    for (const auto &[key, data] : vizatoms) {
      int idx = atom->map(key);
      if ((idx < 0) || (data.first < 0)) {
        eraseme.push_back(key);
        continue;
      }
      vizatoms[key] = std::make_pair(data.first - nevery, data.second);
    }
    for (const auto &key : eraseme) vizatoms.erase(key);
  }
}

/* ----------------------------------------------------------------------
   attempt a swap of a pair of atoms
   compare before/after energy and accept/reject the swap
------------------------------------------------------------------------- */

int FixNeighborSwap::attempt_swap()
{
  if (niswap == 0) return 0;

  // pre-swap energy

  double energy_before = energy_stored;

  // pick a random atom i

  int i = pick_i_swap_atom();

  // build nearest-neighbor list based on atom i

  build_i_neighbor_list(i);
  if (njswap <= 0) return 0;

  // pick a neighbor atom j based on i neighbor list
  jtype_selected = -1;
  int j = pick_j_swap_neighbor();

  int itype = type_list[0];
  int jtype = jtype_selected;

  // No neighbor was selected (e.g., all neighbor weights vanished)
  if (jtype == -1) return 0;
  if ((jtype < 1) || (jtype > atom->ntypes))
    error->all(FLERR, Error::NOLASTLINE, "Invalid atom type {} selected by fix neighbor/swap",
               jtype);

  // Accept swap if types are equal, no change to system
  if (itype == jtype) {
    // record atoms for which the type was swapped and store the old types
    if (vizsteps > 0) {
      if (i >= 0) vizatoms[atom->tag[i]] = std::make_pair(vizsteps, jtype);
      if (j >= 0) vizatoms[atom->tag[j]] = std::make_pair(vizsteps, itype);
    }
    return 1;
  }

  // error out when pick_i_swap_atom() or pick_j_swap_neighbor() picked invalid indices
  if (i >= atom->nlocal)
    error->one(FLERR, Error::NOLASTLINE, "Invalid i index {} chosen for swap. nlocal = {}", i,
               atom->nlocal);
  if (j >= (atom->nlocal))
    error->one(FLERR, Error::NOLASTLINE, "Invalid j index {} chosen for swap. nall = {}", j,
               atom->nlocal);

  const bool swap_rmass = (ke_flag != 0) && (atom->rmass_flag != 0);

  if ((atom->q_flag != 0) && ((!qtype_valid[itype]) || (!qtype_valid[jtype])))
    error->all(FLERR, Error::NOLASTLINE,
               "Swapped atom type does not have a defined charge in fix neighbor/swap");
  if ((swap_rmass) && ((!mtype_valid[itype]) || (!mtype_valid[jtype])))
    error->all(FLERR, Error::NOLASTLINE,
               "Swapped atom type does not have a defined per-atom mass in fix neighbor/swap");

  // swap their properties
  if (i >= 0) {
    atom->type[i] = jtype;
    if (atom->q_flag) atom->q[i] = qtype[jtype];
    if (swap_rmass) atom->rmass[i] = mtype[jtype];
  }
  if (j >= 0) {
    atom->type[j] = itype;
    if (atom->q_flag) atom->q[j] = qtype[itype];
    if (swap_rmass) atom->rmass[j] = mtype[itype];
  }

  // if unequal_cutoffs, call comm->borders() and rebuild neighbor list
  // else communicate ghost atoms
  // call to comm->exchange() is a no-op but clears ghost atoms

  if (unequal_cutoffs) {
    if (domain->triclinic) domain->x2lamda(atom->nlocal);
    domain->pbc();
    comm->exchange();
    comm->borders();
    if (domain->triclinic) domain->lamda2x(atom->nlocal + atom->nghost);
    if (modify->has_fixes(FixConst::PRE_NEIGHBOR)) modify->pre_neighbor();
    neighbor->build(1);
  } else {
    comm->forward_comm(this);
  }

  // post-swap energy

  double energy_after = energy_full();

  // if swap accepted, return 1
  // if ke_flag, rescale atom velocities first

  if (random_equal->uniform() < exp(beta * (energy_before - energy_after))) {
    update_iswap_atoms_list();
    if (ke_flag) {
      if (i >= 0) {
        atom->v[i][0] *= sqrt_mass_ratio[itype][jtype];
        atom->v[i][1] *= sqrt_mass_ratio[itype][jtype];
        atom->v[i][2] *= sqrt_mass_ratio[itype][jtype];
      }
      if (j >= 0) {
        atom->v[j][0] *= sqrt_mass_ratio[jtype][itype];
        atom->v[j][1] *= sqrt_mass_ratio[jtype][itype];
        atom->v[j][2] *= sqrt_mass_ratio[jtype][itype];
      }
    }
    energy_stored = energy_after;
    // record atoms for which the type was swapped and store the old types
    if (vizsteps > 0) {
      if (i >= 0) vizatoms[atom->tag[i]] = std::make_pair(vizsteps, itype);
      if (j >= 0) vizatoms[atom->tag[j]] = std::make_pair(vizsteps, jtype);
    }
    return 1;
  }

  // swap not accepted, return 0
  // restore the swapped itype & jtype atoms
  // do not need to re-call comm->borders() and rebuild neighbor list
  // since will be done on next cycle or in Verlet when this fix finishes

  if (i >= 0) {
    atom->type[i] = itype;
    if (atom->q_flag) atom->q[i] = qtype[itype];
    if (swap_rmass) atom->rmass[i] = mtype[itype];
  }
  if (j >= 0) {
    atom->type[j] = jtype;
    if (atom->q_flag) atom->q[j] = qtype[jtype];
    if (swap_rmass) atom->rmass[j] = mtype[jtype];
  }

  return 0;
}

/* ----------------------------------------------------------------------
   compute system potential energy
------------------------------------------------------------------------- */

double FixNeighborSwap::energy_full()
{
  // flag that we only need to compute the global energy
  int eflag = ENERGY_GLOBAL | ENERGY_ONLY;
  int vflag = VIRIAL_NONE;

  if (modify->has_fixes(FixConst::PRE_FORCE)) modify->pre_force(vflag);

  if (force->pair) force->pair->compute(eflag, vflag);

  if (atom->molecular != Atom::ATOMIC) {
    if (force->bond) force->bond->compute(eflag, vflag);
    if (force->angle) force->angle->compute(eflag, vflag);
    if (force->dihedral) force->dihedral->compute(eflag, vflag);
    if (force->improper) force->improper->compute(eflag, vflag);
  }

  if (force->kspace) force->kspace->compute(eflag, vflag);

  if (modify->has_fixes(FixConst::POST_FORCE_ANY)) modify->post_force(vflag);

  update->eflag_global = update->ntimestep;
  double total_energy = c_pe->compute_scalar();

  return total_energy;
}

/* ----------------------------------------------------------------------
------------------------------------------------------------------------- */

int FixNeighborSwap::pick_i_swap_atom()
{
  tagint *id = atom->tag;
  int i = -1;
  int root_rank = -1;

  int iwhichglobal = static_cast<int>(niswap * random_equal->uniform());
  if ((iwhichglobal >= niswap_before) && (iwhichglobal < niswap_before + niswap_local)) {

    int iwhichlocal = iwhichglobal - niswap_before;

    i = local_swap_iatom_list[iwhichlocal];
    id_center = id[i];
    root_rank = comm->me;
  }

  MPI_Allreduce(MPI_IN_PLACE, &root_rank, 1, MPI_INT, MPI_MAX, world);

  MPI_Bcast(&id_center, 1, MPI_LMP_TAGINT, root_rank, world);

  return i;
}

/* ----------------------------------------------------------------------
------------------------------------------------------------------------- */

int FixNeighborSwap::pick_j_swap_neighbor()
{
  int j = -1;
  int jtype_selected_local = -1;

  // Generate random double from 0 to maximum global probability
  auto selected_prob = static_cast<double>(global_probability * random_equal->uniform());

  // Find which local swap atom corresponds to probability
  if ((selected_prob >= prev_probability) &&
      (selected_prob < prev_probability + local_probability)) {
    double search_prob = selected_prob - prev_probability;
    for (int n = 0; n < njswap_local; n++) {
      if (search_prob > local_swap_probability[n]) {
        search_prob -= local_swap_probability[n];
      } else {
        j = local_swap_neighbor_list[n];
        jtype_selected_local = local_swap_type_list[n];
        MPI_Allreduce(&jtype_selected_local, &jtype_selected, 1, MPI_INT, MPI_MAX, world);
        return j;
      }
    }
    error->one(FLERR, Error::NOLASTLINE, "Did not select local neighbor swap atom");
  }

  MPI_Allreduce(&jtype_selected_local, &jtype_selected, 1, MPI_INT, MPI_MAX, world);
  return j;
}

/* ----------------------------------------------------------------------
------------------------------------------------------------------------- */

void FixNeighborSwap::build_i_neighbor_list(int i_center)
{
  int nghost = atom->nghost;
  int nlocal = atom->nlocal;
  int *type = atom->type;
  double **x = atom->x;
  tagint *id = atom->tag;

  // Allocate local_swap_neighbor_list size

  memory->destroy(local_swap_neighbor_list);
  atom_swap_nmax = atom->nmax;
  memory->create(local_swap_neighbor_list, atom_swap_nmax, "MCSWAP:local_swap_neighbor_list");

  memory->destroy(local_swap_probability);
  memory->create(local_swap_probability, atom_swap_nmax, "MCSWAP:local_swap_probability_list");

  memory->destroy(local_swap_type_list);
  memory->create(local_swap_type_list, atom_swap_nmax, "MCSWAP:local_swap_type_list");

  // Compute voronoi and access neighbor list

  c_voro->compute_local();

  voro_neighbor_list = c_voro->array_local;
  njswap_local = 0;
  local_probability = 0.0;

  for (int n = 0; n < c_voro->size_local_rows; n++) {

    int temp_j_id = -1;
    int temp_j = -1;

    // Find local voronoi entry with selected central atom
    if ((int) voro_neighbor_list[n][0] == id_center) {
      temp_j_id = voro_neighbor_list[n][1];    // NOLINT
      temp_j = -1;
    } else if (((int) voro_neighbor_list[n][1] == id_center) && (i_center < 0)) {
      temp_j_id = voro_neighbor_list[n][0];    // NOLINT
      temp_j = -1;
    } else {
      continue;
    }

    // Find which local atom corresponds to neighbor
    for (int j = 0; j < nlocal; j++) {
      if (temp_j_id == id[j]) {
        temp_j = j;
        break;
      }
    }

    // If temp_j not on this processor, skip
    if (temp_j < 0) continue;

    if (region) {
      if (region->match(x[temp_j][0], x[temp_j][1], x[temp_j][2]) == 1) {
        if (atom->mask[temp_j] & groupbit) {
          if (diff_flag) {
            // Calculate distance from i to each j, adjust probability of selection

            // Get distance if own center atom
            double r = INFINITY;
            if (i_center >= 0) r = sqrt(distsq3(x[temp_j], x[i_center]));

            // Get local id of ghost center atom when ghost
            for (int i = nlocal; i < nlocal + nghost; i++) {
              double rtmp = sqrt(distsq3(x[temp_j], x[i]));
              if ((id[i] == id_center) && (rtmp < r)) r = rtmp;
            }

            if (rates_flag) {
              local_swap_probability[njswap_local] =
                  rate_list[type[temp_j] - 1] * exp(-square(r * inv_r_0));
            } else {
              local_swap_probability[njswap_local] = exp(-square(r * inv_r_0));
            }
            local_probability += local_swap_probability[njswap_local];
            local_swap_type_list[njswap_local] = type[temp_j];
            local_swap_neighbor_list[njswap_local] = temp_j;
            njswap_local++;
          } else {
            for (int jswaptype = 1; jswaptype < nswaptypes; jswaptype++) {
              if (type[temp_j] == type_list[jswaptype]) {
                // Calculate distance from i to each j, adjust probability of selection
                // Get distance if own center atom
                double r = INFINITY;
                if (i_center >= 0) r = sqrt(distsq3(x[temp_j], x[i_center]));

                // Get local id of ghost center atom when ghost
                for (int i = nlocal; i < nlocal + nghost; i++) {
                  double rtmp = sqrt(distsq3(x[temp_j], x[i]));
                  if ((id[i] == id_center) && (rtmp < r)) r = rtmp;
                }

                if (rates_flag) {
                  local_swap_probability[njswap_local] =
                      rate_list[type[temp_j] - 1] * exp(-square(r * inv_r_0));
                } else {
                  local_swap_probability[njswap_local] = exp(-square(r * inv_r_0));
                }
                local_probability += local_swap_probability[njswap_local];

                local_swap_type_list[njswap_local] = type[temp_j];
                local_swap_neighbor_list[njswap_local] = temp_j;
                njswap_local++;
              }
            }
          }
        }
      }
    } else {
      if (atom->mask[temp_j] & groupbit) {
        if (diff_flag) {
          // Calculate distance from i to each j, adjust probability of selection
          // Get distance if own center atom
          double r = INFINITY;
          if (i_center >= 0) { r = sqrt(distsq3(x[temp_j], x[i_center])); }

          // Get local id of ghost center atoms
          for (int i = nlocal; i < nlocal + nghost; i++) {
            double rtmp = sqrt(distsq3(x[temp_j], x[i]));
            if ((id[i] == id_center) && (rtmp < r)) r = rtmp;
          }

          if (rates_flag) {
            local_swap_probability[njswap_local] =
                rate_list[type[temp_j] - 1] * exp(-square(r * inv_r_0));
          } else {
            local_swap_probability[njswap_local] = exp(-square(r * inv_r_0));
          }
          local_probability += local_swap_probability[njswap_local];

          local_swap_type_list[njswap_local] = type[temp_j];
          local_swap_neighbor_list[njswap_local] = temp_j;
          njswap_local++;
        } else {
          for (int jswaptype = 1; jswaptype < nswaptypes; jswaptype++) {
            if (type[temp_j] == type_list[jswaptype]) {
              // Calculate distance from i to each j, adjust probability of selection
              // Get distance if own center atom
              double r = INFINITY;
              if (i_center >= 0) r = sqrt(distsq3(x[temp_j], x[i_center]));

              // Get local id of ghost center atom when ghost
              for (int i = nlocal; i < nlocal + nghost; i++) {
                double rtmp = sqrt(distsq3(x[temp_j], x[i]));
                if ((id[i] == id_center) && (rtmp < r)) r = rtmp;
              }

              if (rates_flag) {
                local_swap_probability[njswap_local] =
                    rate_list[type[temp_j] - 1] * exp(-square(r * inv_r_0));
              } else {
                local_swap_probability[njswap_local] = exp(-square(r * inv_r_0));
              }
              local_probability += local_swap_probability[njswap_local];

              local_swap_type_list[njswap_local] = type[temp_j];
              local_swap_neighbor_list[njswap_local] = temp_j;
              njswap_local++;
            }
          }
        }
      }
    }
  }

  MPI_Allreduce(&njswap_local, &njswap, 1, MPI_INT, MPI_SUM, world);
  MPI_Scan(&njswap_local, &njswap_before, 1, MPI_INT, MPI_SUM, world);
  njswap_before -= njswap_local;

  MPI_Allreduce(&local_probability, &global_probability, 1, MPI_DOUBLE, MPI_SUM, world);
  MPI_Scan(&local_probability, &prev_probability, 1, MPI_DOUBLE, MPI_SUM, world);
  prev_probability -= local_probability;
}

/* ----------------------------------------------------------------------
   update the list of swap atoms
------------------------------------------------------------------------- */

void FixNeighborSwap::update_iswap_atoms_list()
{
  int nlocal = atom->nlocal;
  int *type = atom->type;
  double **x = atom->x;

  if (atom->nmax > atom_swap_nmax) {
    memory->destroy(local_swap_iatom_list);
    atom_swap_nmax = atom->nmax;
    memory->create(local_swap_iatom_list, atom_swap_nmax, "MCSWAP:local_swap_iatom_list");
  }

  niswap_local = 0;

  if (region) {

    for (int i = 0; i < nlocal; i++) {
      if (region->match(x[i][0], x[i][1], x[i][2]) == 1) {
        if (atom->mask[i] & groupbit) {
          if (type[i] == type_list[0]) {
            local_swap_iatom_list[niswap_local] = i;
            niswap_local++;
          }
        }
      }
    }

  } else {
    for (int i = 0; i < nlocal; i++) {
      if (atom->mask[i] & groupbit) {
        if (type[i] == type_list[0]) {
          local_swap_iatom_list[niswap_local] = i;
          niswap_local++;
        }
      }
    }
  }

  MPI_Allreduce(&niswap_local, &niswap, 1, MPI_INT, MPI_SUM, world);
  MPI_Scan(&niswap_local, &niswap_before, 1, MPI_INT, MPI_SUM, world);
  niswap_before -= niswap_local;
}

/* ---------------------------------------------------------------------- */

int FixNeighborSwap::pack_forward_comm(int n, int *list, double *buf, int /*pbc_flag*/,
                                       int * /*pbc*/)
{
  int i, j, m;

  int *type = atom->type;
  double *q = atom->q;
  double *rmass = atom->rmass;
  const bool comm_q = (atom->q_flag != 0);
  const bool comm_rmass = (ke_flag != 0) && (atom->rmass_flag != 0);

  m = 0;

  for (i = 0; i < n; i++) {
    j = list[i];
    buf[m++] = type[j];
    if (comm_q) buf[m++] = q[j];
    if (comm_rmass) buf[m++] = rmass[j];
  }

  return m;
}

/* ---------------------------------------------------------------------- */

void FixNeighborSwap::unpack_forward_comm(int n, int first, double *buf)
{
  int i, m, last;

  int *type = atom->type;
  double *q = atom->q;
  double *rmass = atom->rmass;
  const bool comm_q = (atom->q_flag != 0);
  const bool comm_rmass = (ke_flag != 0) && (atom->rmass_flag != 0);

  m = 0;
  last = first + n;

  for (i = first; i < last; i++) {
    type[i] = static_cast<int>(buf[m++]);
    if (comm_q) q[i] = buf[m++];
    if (comm_rmass) rmass[i] = buf[m++];
  }
}

/* ----------------------------------------------------------------------
  return acceptance ratio
------------------------------------------------------------------------- */

double FixNeighborSwap::compute_vector(int n)
{
  if (n == 0) return nswap_attempts;
  if (n == 1) return nswap_successes;
  return 0.0;
}

/* ----------------------------------------------------------------------
   memory usage of local atom-based arrays
------------------------------------------------------------------------- */

double FixNeighborSwap::memory_usage()
{
  double bytes = (double) atom_swap_nmax * sizeof(int) * 3;    // local_swap_*list
  bytes += (double) atom_swap_nmax * sizeof(double);           // local_swap_probability_list
  if (qtype) bytes += (double) (atom->ntypes + 1) * sizeof(double);    // qtype
  if (mtype) bytes += (double) (atom->ntypes + 1) * sizeof(double);    // mtype
  bytes += (double) (qtype_valid.capacity() + mtype_valid.capacity()) * sizeof(int);
  if (sqrt_mass_ratio) {
    const double n = atom->ntypes + 1.0;
    bytes += n * n * sizeof(double) + n * sizeof(double *);
  }
  return bytes;
}

/* ----------------------------------------------------------------------
   pack entire state of Fix into one write
------------------------------------------------------------------------- */

void FixNeighborSwap::write_restart(FILE *fp)
{
  int n = 0;
  double list[6];
  list[n++] = random_equal->state();
  list[n++] = ubuf(next_reneighbor).d;
  list[n++] = nswap_attempts;
  list[n++] = nswap_successes;
  list[n++] = ubuf(update->ntimestep).d;

  if (comm->me == 0) {
    int size = n * sizeof(double);
    fwrite(&size, sizeof(int), 1, fp);
    fwrite(list, sizeof(double), n, fp);
  }
}

/* ----------------------------------------------------------------------
   use state info from restart file to restart the Fix
------------------------------------------------------------------------- */

void FixNeighborSwap::restart(char *buf)
{
  int n = 0;
  auto *list = (double *) buf;

  seed = static_cast<int>(list[n++]);
  random_equal->reset(seed);

  next_reneighbor = (bigint) ubuf(list[n++]).i;

  nswap_attempts = static_cast<int>(list[n++]);
  nswap_successes = static_cast<int>(list[n++]);

  bigint ntimestep_restart = (bigint) ubuf(list[n++]).i;
  if (ntimestep_restart != update->ntimestep)
    error->all(FLERR, Error::NOLASTLINE,
               "Must not reset timestep when restarting fix neighbor/swap");
}

/* ----------------------------------------------------------------------
   provide graphics information to dump image to render spheres
   at the location of atoms that were involved in a reaction
------------------------------------------------------------------------- */

int FixNeighborSwap::image(int *&objs, double **&parms)
{
  // no visualization without an atom map
  if (atom->map_style == Atom::MAP_NONE)
    error->all(FLERR, Error::NOLASTLINE,
               "Cannot use fix neighbor/swap in dump image without an atom map");

  memory->destroy(imgobjs);
  memory->destroy(imgparms);

  int numobjs = vizatoms.size();
  int n = 0;
  if (numobjs > 0) {
    memory->create(imgobjs, numobjs, "neighbor/swap:imgobjs");
    memory->create(imgparms, numobjs, 5, "neighbor/swap:imgparms");

    int idx;
    const auto *const *const x = atom->x;
    for (const auto &[key, data] : vizatoms) {
      idx = atom->map(key);
      if (idx < 0) continue;
      imgobjs[n] = Graphics::SPHERE;
      imgparms[n][0] = data.second;    // use stored pre-swap atom type
      imgparms[n][1] = x[idx][0];
      imgparms[n][2] = x[idx][1];
      imgparms[n][3] = x[idx][2];
      imgparms[n][4] = 0.0;    // radius is set with fflag2 in dump image
      ++n;
    }
  }
  objs = imgobjs;
  parms = imgparms;
  return n;
}
