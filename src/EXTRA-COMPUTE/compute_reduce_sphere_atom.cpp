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
   Structure follows compute ave/sphere/atom (Stan Moore, SNL) and
   input handling of fix ave/atom/compute reduce.

   Contributing Author: Jacob R. Gissinger (Stevens Institute of Technology)
------------------------------------------------------------------------- */

#include "compute_reduce_sphere_atom.h"

#include "arg_info.h"
#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "fix.h"
#include "force.h"
#include "group.h"
#include "input.h"
#include "memory.h"
#include "modify.h"
#include "neigh_list.h"
#include "neigh_request.h"
#include "neighbor.h"
#include "pair.h"
#include "update.h"
#include "variable.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;

/* ---------------------------------------------------------------------- */

ComputeReduceSphereAtom::ComputeReduceSphereAtom(LAMMPS *lmp, int narg, char **arg) :
    Compute(lmp, narg, arg), list(nullptr), inval(nullptr), varatom(nullptr), result(nullptr)
{
  if (narg < 5) utils::missing_cmd_args(FLERR, "compute reduce/sphere/atom", error);

  if (strcmp(arg[3], "sum") == 0) mode = SUM;
  else if (strcmp(arg[3], "ave") == 0) mode = AVE;
  else if (utils::is_double(arg[3]))
    error->all(FLERR, "Compute reduce/sphere/atom expects mode sum or ave, got {}: the sphere "
               "radius is set with the optional 'cutoff' keyword", arg[3]);
  else error->all(FLERR, "Unknown compute reduce/sphere/atom mode {}: expected sum or ave", arg[3]);

  // find end of input list = first optional keyword

  const int ioffset = 4;
  int iarg = ioffset;
  while (iarg < narg) {
    if ((strcmp(arg[iarg], "cutoff") == 0) || (strcmp(arg[iarg], "self") == 0) ||
        (strcmp(arg[iarg], "group") == 0)) break;
    iarg++;
  }
  const int nargvalues = iarg - ioffset;
  if (nargvalues < 1) error->all(FLERR, "Compute reduce/sphere/atom requires at least one input");

  // optional keywords

  cutoff_user = 0.0;    // 0.0 = use pair style cutoff
  selfflag = 1;
  nbgroup = 0;
  nbgroup_id = "all";
  while (iarg < narg) {
    if (strcmp(arg[iarg], "cutoff") == 0) {
      if (iarg + 2 > narg)
        utils::missing_cmd_args(FLERR, "compute reduce/sphere/atom cutoff", error);
      cutoff_user = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      if (cutoff_user <= 0.0)
        error->all(FLERR, "Compute reduce/sphere/atom cutoff must be > 0.0");
      iarg += 2;
    } else if (strcmp(arg[iarg], "self") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "compute reduce/sphere/atom self", error);
      selfflag = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "group") == 0) {
      if (iarg + 2 > narg)
        utils::missing_cmd_args(FLERR, "compute reduce/sphere/atom group", error);
      nbgroup_id = arg[iarg + 1];
      nbgroup = group->find(nbgroup_id);
      if (nbgroup < 0)
        error->all(FLERR, "Compute reduce/sphere/atom group {} does not exist", nbgroup_id);
      iarg += 2;
    } else
      error->all(FLERR, "Unknown compute reduce/sphere/atom keyword: {}", arg[iarg]);
  }
  nbgroupbit = group->bitmask[nbgroup];

  // expand wildcards in the input list

  int expand = 0;
  char **earg;
  int *amap = nullptr;
  nvalues = utils::expand_args(FLERR, nargvalues, &arg[ioffset], 1, earg, lmp, &amap);
  if (earg != &arg[ioffset]) expand = 1;

  values.clear();
  for (int i = 0; i < nvalues; i++) {
    value_t val;
    val.id = "";
    val.val.c = nullptr;
    val.iarg = expand ? amap[i] + ioffset : i + ioffset;
    const char *a = earg[i];

    ArgInfo argi(a, ArgInfo::COMPUTE | ArgInfo::FIX | ArgInfo::VARIABLE |
                 ArgInfo::DNAME | ArgInfo::INAME);
    val.which = argi.get_type();
    val.argindex = argi.get_index1();
    val.id = argi.get_name();
    if ((val.which == ArgInfo::UNKNOWN) || (val.which == ArgInfo::NONE) || (argi.get_dim() > 1))
      error->all(FLERR, "Invalid compute reduce/sphere/atom input: {} (expected c_, f_, v_, "
                 "d_, d2_, i_, or i2_ reference)", a);
    if ((val.which == ArgInfo::VARIABLE) && (val.argindex > 0))
      error->all(FLERR, "Compute reduce/sphere/atom does not support indexed variables: {}", a);
    values.push_back(val);
  }

  if (expand) {
    for (int i = 0; i < nvalues; i++) delete[] earg[i];
    memory->sfree(earg);
    memory->sfree(amap);
  }

  // validate inputs now so errors show up at definition time

  lookup_inputs(1);

  peratom_flag = 1;
  size_peratom_cols = (nvalues == 1) ? 0 : nvalues;
  comm_forward = nvalues;

  nmax = 0;
  cutoff = cutsq = 0.0;    // set in init()
  boxwarn = 0;
}

/* ---------------------------------------------------------------------- */

ComputeReduceSphereAtom::~ComputeReduceSphereAtom()
{
  if (copymode) return;
  memory->destroy(inval);
  memory->destroy(varatom);
  memory->destroy(result);
}

/* ----------------------------------------------------------------------
   resolve compute/fix/variable/custom-property references
   full = 1: also perform consistency checks
------------------------------------------------------------------------- */

void ComputeReduceSphereAtom::lookup_inputs(int full)
{
  for (auto &val : values) {
    if (val.which == ArgInfo::COMPUTE) {
      val.val.c = modify->get_compute_by_id(val.id);
      if (!val.val.c)
        error->all(FLERR, "Compute ID {} for compute reduce/sphere/atom does not exist", val.id);
      if (!full) continue;
      if (val.val.c == this)
        error->all(FLERR, "Compute reduce/sphere/atom cannot use itself as input");
      if (val.val.c->peratom_flag == 0)
        error->all(FLERR, "Compute reduce/sphere/atom compute {} does not calculate per-atom values",
                   val.id);
      if (val.argindex == 0 && val.val.c->size_peratom_cols != 0)
        error->all(FLERR, "Compute reduce/sphere/atom compute {} does not calculate a per-atom "
                   "vector (use c_{}[N])", val.id, val.id);
      if (val.argindex && val.val.c->size_peratom_cols == 0)
        error->all(FLERR, "Compute reduce/sphere/atom compute {} does not calculate a per-atom array",
                   val.id);
      if (val.argindex && val.argindex > val.val.c->size_peratom_cols)
        error->all(FLERR, "Compute reduce/sphere/atom compute {} array is accessed out-of-range",
                   val.id);

    } else if (val.which == ArgInfo::FIX) {
      val.val.f = modify->get_fix_by_id(val.id);
      if (!val.val.f)
        error->all(FLERR, "Fix ID {} for compute reduce/sphere/atom does not exist", val.id);
      if (!full) continue;
      if (val.val.f->peratom_flag == 0)
        error->all(FLERR, "Compute reduce/sphere/atom fix {} does not calculate per-atom values",
                   val.id);
      if (val.argindex == 0 && val.val.f->size_peratom_cols != 0)
        error->all(FLERR, "Compute reduce/sphere/atom fix {} does not calculate a per-atom vector "
                   "(use f_{}[N])", val.id, val.id);
      if (val.argindex && val.val.f->size_peratom_cols == 0)
        error->all(FLERR, "Compute reduce/sphere/atom fix {} does not calculate a per-atom array",
                   val.id);
      if (val.argindex && val.argindex > val.val.f->size_peratom_cols)
        error->all(FLERR, "Compute reduce/sphere/atom fix {} array is accessed out-of-range",
                   val.id);

    } else if (val.which == ArgInfo::VARIABLE) {
      val.val.v = input->variable->find(val.id.c_str());
      if (val.val.v < 0)
        error->all(FLERR, "Variable name {} for compute reduce/sphere/atom does not exist", val.id);
      if (input->variable->atomstyle(val.val.v) == 0)
        error->all(FLERR, "Compute reduce/sphere/atom variable {} is not an atom-style variable",
                   val.id);

    } else if ((val.which == ArgInfo::DNAME) || (val.which == ArgInfo::INAME)) {
      int flag, cols;
      val.val.v = atom->find_custom(val.id.c_str(), flag, cols);
      if (val.val.v < 0)
        error->all(FLERR, "Custom per-atom property {} for compute reduce/sphere/atom does not exist",
                   val.id);
      const int want_double = (val.which == ArgInfo::DNAME) ? 1 : 0;
      if (flag != want_double)
        error->all(FLERR, "Compute reduce/sphere/atom custom property {} has wrong data type "
                   "(use d_ for double, i_ for integer)", val.id);
      if (val.argindex == 0 && cols != 0)
        error->all(FLERR, "Compute reduce/sphere/atom custom property {} is an array; use "
                   "d2_/i2_ with an index", val.id);
      if (val.argindex && cols == 0)
        error->all(FLERR, "Compute reduce/sphere/atom custom property {} is not an array", val.id);
      if (val.argindex > cols)
        error->all(FLERR, "Compute reduce/sphere/atom custom property {} column is out-of-range",
                   val.id);
    }
  }
}

/* ---------------------------------------------------------------------- */

void ComputeReduceSphereAtom::init()
{
  lookup_inputs(0);

  nbgroup = group->find(nbgroup_id);
  if (nbgroup < 0)
    error->all(FLERR, "Compute reduce/sphere/atom group {} does not exist", nbgroup_id);
  nbgroupbit = group->bitmask[nbgroup];

  // sphere radius: cutoff keyword if given, else the pair style cutoff
  //   (same default as compute ave/sphere/atom); chosen here so that a
  //   pair style defined or changed after this compute is picked up

  if (cutoff_user > 0.0) cutoff = cutoff_user;
  else if (force->pair) cutoff = force->pair->cutforce;
  else
    error->all(FLERR, "Compute reduce/sphere/atom requires the cutoff keyword or a pair style "
               "to be defined");
  if (cutoff <= 0.0)
    error->all(FLERR, "Compute reduce/sphere/atom cutoff must be > 0.0; the pair style cutoff is "
               "{} - use the cutoff keyword", cutoff);
  cutsq = cutoff * cutoff;
  check_box();

  // the occasional neighbor list is built only on reneighboring steps and
  //   reused until the next one, so like a normal neighbor list it must
  //   reach cutoff + skin to catch atoms that move into the sphere meanwhile
  // ghost atoms are also only refreshed on reneighboring, so the ghost
  //   range must cover cutoff + skin as well (same as compute rdf)

  const double skin = neighbor->skin;
  const double mycutneigh = cutoff + skin;
  double cutghost;
  if (force->pair)
    cutghost = MAX(force->pair->cutforce + skin, comm->cutghostuser);
  else
    cutghost = comm->cutghostuser;

  if (mycutneigh > cutghost)
    error->all(FLERR, "Compute reduce/sphere/atom cutoff plus neighbor skin ({} + {} = {}) "
               "exceeds ghost atom range {} - use comm_modify cutoff {} or larger",
               cutoff, skin, mycutneigh, cutghost, mycutneigh);

  if (neighbor->style == Neighbor::MULTI)
    error->all(FLERR, "Compute reduce/sphere/atom requires neighbor style 'bin' or 'nsq'");

  // occasional full neighbor list
  // always request cutoff + skin; Neighbor decides whether this list can be
  //   copied or trimmed from the pair list or needs to be built separately
  //   (it also accounts for per-type pair cutoffs shorter than this one)

  auto *req = neighbor->add_request(this, NeighConst::REQ_FULL | NeighConst::REQ_OCCASIONAL);
  req->set_cutoff_fixed(mycutneigh);
}

/* ---------------------------------------------------------------------- */

void ComputeReduceSphereAtom::init_list(int /*id*/, NeighList *ptr)
{
  list = ptr;

  // special pairs are dropped from neighbor lists only where special_flag
  //   is 0; KSPACE and some pair styles (e.g. coul/wolf, coul/dsf) force 2,
  //   which keeps them in the list with a zero weight, so they are counted.
  // Neighbor::init() sets special_flag before calling init_list(), but after
  //   init() of this compute, so the check cannot be done in init().
  // for molecule template systems the dropped pairs are not added back

  if ((atom->molecular == Atom::TEMPLATE) && (comm->me == 0) &&
      ((neighbor->special_flag[1] == 0) || (neighbor->special_flag[2] == 0) ||
       (neighbor->special_flag[3] == 0)))
    error->warning(FLERR, "Compute reduce/sphere/atom: special pairs excluded by special_bonds "
                   "are not counted for molecular template systems");
}

/* ----------------------------------------------------------------------
   fill inval[i][m] for all owned atoms i
------------------------------------------------------------------------- */

void ComputeReduceSphereAtom::gather_inputs()
{
  const int nlocal = atom->nlocal;
  int m = 0;

  for (auto &val : values) {
    const int j = val.argindex;

    if (val.which == ArgInfo::COMPUTE) {
      Compute *c = val.val.c;
      if (!(c->invoked_flag & Compute::INVOKED_PERATOM)) {
        c->compute_peratom();
        c->invoked_flag |= Compute::INVOKED_PERATOM;
      }
      if (j == 0) {
        double *vec = c->vector_atom;
        for (int i = 0; i < nlocal; i++) inval[i][m] = vec[i];
      } else {
        double **arr = c->array_atom;
        for (int i = 0; i < nlocal; i++) inval[i][m] = arr[i][j - 1];
      }

    } else if (val.which == ArgInfo::FIX) {
      Fix *f = val.val.f;
      if (update->ntimestep % f->peratom_freq)
        error->all(FLERR, "Fix {} used in compute reduce/sphere/atom not computed at "
                   "compatible time", val.id);
      if (j == 0) {
        double *vec = f->vector_atom;
        for (int i = 0; i < nlocal; i++) inval[i][m] = vec[i];
      } else {
        double **arr = f->array_atom;
        for (int i = 0; i < nlocal; i++) inval[i][m] = arr[i][j - 1];
      }

    } else if (val.which == ArgInfo::VARIABLE) {
      // evaluate for group "all" so every potential neighbor has a value
      input->variable->compute_atom(val.val.v, 0, varatom, 1, 0);
      for (int i = 0; i < nlocal; i++) inval[i][m] = varatom[i];

    } else if (val.which == ArgInfo::DNAME) {
      if (j == 0) {
        double *vec = atom->dvector[val.val.v];
        for (int i = 0; i < nlocal; i++) inval[i][m] = vec[i];
      } else {
        double **arr = atom->darray[val.val.v];
        for (int i = 0; i < nlocal; i++) inval[i][m] = arr[i][j - 1];
      }

    } else if (val.which == ArgInfo::INAME) {
      if (j == 0) {
        int *vec = atom->ivector[val.val.v];
        for (int i = 0; i < nlocal; i++) inval[i][m] = vec[i];
      } else {
        int **arr = atom->iarray[val.val.v];
        for (int i = 0; i < nlocal; i++) inval[i][m] = arr[i][j - 1];
      }
    }
    ++m;
  }
}

/* ---------------------------------------------------------------------- */

void ComputeReduceSphereAtom::compute_peratom()
{
  invoked_peratom = update->ntimestep;

  // the box may have shrunk since init() (e.g. fix npt or fix deform)

  if (!boxwarn) check_box();

  // grow per-atom arrays (input needs room for ghosts)

  if (atom->nmax > nmax) {
    memory->destroy(inval);
    memory->destroy(varatom);
    memory->destroy(result);
    nmax = atom->nmax;
    memory->create(inval, nmax, nvalues, "reduce/sphere/atom:input");
    memory->create(varatom, nmax, "reduce/sphere/atom:varatom");
    memory->create(result, nmax, nvalues, "reduce/sphere/atom:result");
    if (nvalues == 1) vector_atom = result[0];
    else array_atom = result;
  }

  // collect input values on owned atoms, then copy them to ghost atoms

  gather_inputs();
  comm->forward_comm(this);

  // full neighbor list (copied from pair list or built if needed)

  neighbor->build_one(list);

  if (nmax > 0) memset(&result[0][0], 0, sizeof(double) * nmax * nvalues);

  const int inum = list->inum;
  int *ilist = list->ilist;
  int *numneigh = list->numneigh;
  int **firstneigh = list->firstneigh;

  double **x = atom->x;
  int *mask = atom->mask;

  // the neighbor list omits special pairs whose special_bonds weights are
  // both 0.0; they are added back explicitly below so that the result
  // depends only on geometry, not on special_bonds settings

  int addspecial = 0;
  int **nspecial = nullptr;
  tagint **special = nullptr;
  int *sametag = atom->sametag;
  int *type = atom->type;
  tagint *molecule = atom->molecule;
  const int exclude = neighbor->exclude;
  if (atom->molecular == Atom::MOLECULAR) {
    for (int k = 1; k <= 3; k++)
      if (neighbor->special_flag[k] == 0) addspecial = 1;
    nspecial = atom->nspecial;
    special = atom->special;
  }

  for (int ii = 0; ii < inum; ii++) {
    const int i = ilist[ii];
    if (!(mask[i] & groupbit)) continue;

    double *res = result[i];
    int count = 0;

    if (selfflag && (mask[i] & nbgroupbit)) {
      for (int m = 0; m < nvalues; m++) res[m] += inval[i][m];
      count++;
    }

    const double xtmp = x[i][0];
    const double ytmp = x[i][1];
    const double ztmp = x[i][2];
    int *jlist = firstneigh[i];
    const int jnum = numneigh[i];

    for (int jj = 0; jj < jnum; jj++) {
      const int j = jlist[jj] & NEIGHMASK;
      if (!(mask[j] & nbgroupbit)) continue;

      const double delx = xtmp - x[j][0];
      const double dely = ytmp - x[j][1];
      const double delz = ztmp - x[j][2];
      const double rsq = delx * delx + dely * dely + delz * delz;
      if (rsq < cutsq) {
        const double *in = inval[j];
        for (int m = 0; m < nvalues; m++) res[m] += in[m];
        count++;
      }
    }

    // add back special neighbors (1-2, 1-3, 1-4) that special_bonds removed
    // from the neighbor list (weight 0.0); check every periodic copy of each
    // pairs excluded via neigh_modify exclude stay excluded, as in the list

    if (addspecial) {
      const int n12 = nspecial[i][0];
      const int n13 = nspecial[i][1];
      const int n14 = nspecial[i][2];
      for (int s = 0; s < n14; s++) {
        const int level = (s < n12) ? 1 : ((s < n13) ? 2 : 3);
        if (neighbor->special_flag[level] != 0) continue;
        int k = atom->map(special[i][s]);
        while (k >= 0) {
          if ((mask[k] & nbgroupbit) &&
              !(exclude && pair_excluded(i, k, type, mask, molecule))) {
            const double delx = xtmp - x[k][0];
            const double dely = ytmp - x[k][1];
            const double delz = ztmp - x[k][2];
            const double rsq = delx * delx + dely * dely + delz * delz;
            if (rsq < cutsq) {
              const double *in = inval[k];
              for (int m = 0; m < nvalues; m++) res[m] += in[m];
              count++;
            }
          }
          k = sametag[k];
        }
      }
    }

    if (mode == AVE) {
      if (count > 0) {
        const double inv = 1.0 / count;
        for (int m = 0; m < nvalues; m++) res[m] *= inv;
      }
    }
  }
}

/* ----------------------------------------------------------------------
   warn once if the sphere is wider than half the box in a periodic
   dimension: two periodic images of the same atom can then both lie
   inside it, and that atom is counted more than once.  the relevant
   width is the distance between opposite box faces (smaller than the
   edge length for a tilted triclinic box); a cutoff of exactly half
   that width is safe because the inclusion test is r < cutoff
------------------------------------------------------------------------- */

void ComputeReduceSphereAtom::check_box()
{
  if (boxwarn) return;

  double width[3];
  if (domain->triclinic) {
    const double *h_inv = domain->h_inv;
    width[0] = 1.0 / sqrt(h_inv[0] * h_inv[0] + h_inv[5] * h_inv[5] + h_inv[4] * h_inv[4]);
    width[1] = 1.0 / sqrt(h_inv[1] * h_inv[1] + h_inv[3] * h_inv[3]);
    width[2] = 1.0 / h_inv[2];
  } else {
    width[0] = domain->xprd;
    width[1] = domain->yprd;
    width[2] = domain->zprd;
  }

  static const char *dimname[3] = {"x", "y", "z"};
  for (int k = 0; k < domain->dimension; k++) {
    if (!domain->periodicity[k]) continue;
    if (cutoff > 0.5 * width[k]) {
      boxwarn = 1;
      if (comm->me == 0)
        error->warning(FLERR, "Compute reduce/sphere/atom cutoff {} is larger than half the "
                       "periodic box width {} in {} on step {}: periodic images of an atom "
                       "inside the sphere are each counted.  This warning is printed only once",
                       cutoff, 0.5 * width[k], dimname[k], update->ntimestep);
      return;
    }
  }
}

/* ----------------------------------------------------------------------
   test if pair i,j is excluded by neigh_modify exclude type/group/molecule
   mirrors NPair::exclusion() so restored special pairs match the neighbor list
   return 1 if excluded, 0 if included
------------------------------------------------------------------------- */

int ComputeReduceSphereAtom::pair_excluded(int i, int j, const int *type, const int *mask,
                                           const tagint *molecule) const
{
  if (neighbor->nex_type && neighbor->ex_type[type[i]][type[j]]) return 1;

  for (int m = 0; m < neighbor->nex_group; m++) {
    if ((mask[i] & neighbor->ex1_bit[m]) && (mask[j] & neighbor->ex2_bit[m])) return 1;
    if ((mask[i] & neighbor->ex2_bit[m]) && (mask[j] & neighbor->ex1_bit[m])) return 1;
  }

  for (int m = 0; m < neighbor->nex_mol; m++) {
    if (!(mask[i] & neighbor->ex_mol_bit[m]) || !(mask[j] & neighbor->ex_mol_bit[m])) continue;
    // intra: exclude if in same molecule; inter: exclude if in different molecules
    if (neighbor->ex_mol_intra[m]) {
      if (molecule[i] == molecule[j]) return 1;
    } else {
      if (molecule[i] != molecule[j]) return 1;
    }
  }

  return 0;
}

/* ---------------------------------------------------------------------- */

int ComputeReduceSphereAtom::pack_forward_comm(int n, int *list, double *buf,
                                               int /*pbc_flag*/, int * /*pbc*/)
{
  int m = 0;
  for (int i = 0; i < n; ++i) {
    const double *in = inval[list[i]];
    for (int k = 0; k < nvalues; k++) buf[m++] = in[k];
  }
  return m;
}

/* ---------------------------------------------------------------------- */

void ComputeReduceSphereAtom::unpack_forward_comm(int n, int first, double *buf)
{
  int m = 0;
  const int last = first + n;
  for (int i = first; i < last; ++i)
    for (int k = 0; k < nvalues; k++) inval[i][k] = buf[m++];
}

/* ---------------------------------------------------------------------- */

double ComputeReduceSphereAtom::memory_usage()
{
  return (double) nmax * (2.0 * nvalues + 1.0) * sizeof(double);
}
