// clang-format off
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

/* ------------------------------------------------------------------------
   Contributing authors: Julien Tranchida (SNL)
                         Aidan Thompson (SNL)

   Please cite the related publication:
   Tranchida, J., Plimpton, S. J., Thibaudeau, P., & Thompson, A. P. (2018).
   Massively parallel symplectic algorithm for coupled magnetic spin dynamics
   and molecular dynamics. Journal of Computational Physics.
------------------------------------------------------------------------- */

#include "fix_nve_spin.h"

#include "atom.h"
#include "citeme.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "fix_langevin_spin.h"
#include "fix_precession_spin.h"
#include "fix_setforce_spin.h"
#include "force.h"
#include "memory.h"
#include "modify.h"
#include "neighbor.h"
#include "pair_hybrid.h"
#include "pair_spin.h"
#include "update.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;
using namespace FixConst;

static const char cite_fix_nve_spin[] =
  "fix nve/spin command: https://doi.org/10.1016/j.jcp.2018.06.042\n\n"
  "@article{tranchida2018massively,\n"
  "title={Massively Parallel Symplectic Algorithm for Coupled Magnetic Spin "
  "   Dynamics and Molecular Dynamics},\n"
  "author={Tranchida, J and Plimpton, S J and Thibaudeau, P and Thompson, A P},\n"
  "journal={Journal of Computational Physics},\n"
  "volume={372},\n"
  "pages={406--425},\n"
  "year={2018},\n"
  "publisher={Elsevier}\n"
  "doi={10.1016/j.jcp.2018.06.042}\n"
  "}\n\n";

/* ---------------------------------------------------------------------- */

FixNVESpin::FixNVESpin(LAMMPS *lmp, int narg, char **arg) :
  Fix(lmp, narg, arg),
  pair(nullptr), spin_pairs(nullptr), locklangevinspin(nullptr),
  locksetforcespin(nullptr), lockprecessionspin(nullptr),
  sp_old(nullptr), sp_new(nullptr), noise(nullptr),
  rsec(nullptr), stack_head(nullptr), stack_foot(nullptr),
  backward_stacks(nullptr), forward_stacks(nullptr)
{
  if (lmp->citeme) lmp->citeme->add(cite_fix_nve_spin);

  if (narg < 4) error->all(FLERR,"Illegal fix/nve/spin command");

  time_integrate = 1;
  comm_forward = 3;
  lattice_flag = 1;
  nlocal_max = 0;
  npairs = 0;
  npairspin = 0;

  // test nprec
  nprecspin = nlangspin = nsetspin = 0;
  nsectors = 0;
  secdim[0] = secdim[1] = secdim[2] = 0;

  integrator = SEQUENTIAL;
  niter = 1;
  tol = 0.0;
  nmid_max = 0;
  nevals_step = 0;
  resid_local = 0.0;
  nfail_warn = 0;

  // checking if map array or hash is defined

  if (atom->map_style == Atom::MAP_NONE)
    error->all(FLERR,"Fix nve/spin requires an atom map, see atom_modify");

  danger_flag = 0;

  // number of self-consistent iterations: default set below, after the integrator is known

  sciter = -1;

  // defining lattice_flag

  // changing the lattice option, from (yes,no) -> (moving,frozen)
  // for now, (yes,no) still works (to avoid user's confusions).

  int iarg = 3;
  while (iarg < narg) {
    if (strcmp(arg[iarg],"lattice") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix/nve/spin command");
      const std::string latarg = arg[iarg+1];
      if ((latarg == "no") || (latarg == "off") || (latarg == "false") || (latarg == "frozen"))
        lattice_flag = 0;
      else if ((latarg == "yes") || (latarg == "on") || (latarg == "true") || (latarg == "moving"))
        lattice_flag = 1;
      else error->all(FLERR,"Illegal fix/nve/spin command");
      iarg += 2;
    } else if (strcmp(arg[iarg],"integrator") == 0) {
      if (iarg+2 > narg) utils::missing_cmd_args(FLERR, "fix nve/spin integrator", error);
      if (strcmp(arg[iarg+1],"sequential") == 0) integrator = SEQUENTIAL;
      else if (strcmp(arg[iarg+1],"midpoint") == 0) integrator = MIDPOINT;
      else error->all(FLERR, iarg+1, "Unknown fix nve/spin integrator {}", arg[iarg+1]);
      iarg += 2;
    } else if (strcmp(arg[iarg],"tol") == 0) {
      if (iarg+2 > narg) utils::missing_cmd_args(FLERR, "fix nve/spin tol", error);
      tol = utils::numeric(FLERR,arg[iarg+1],false,lmp);
      if (tol < 0.0) error->all(FLERR, iarg+1, "Fix nve/spin tol must not be negative");
      iarg += 2;
    } else if (strcmp(arg[iarg],"selfconsistent") == 0) {
      if (iarg+2 > narg) utils::missing_cmd_args(FLERR, "fix nve/spin selfconsistent", error);
      sciter = utils::inumeric(FLERR,arg[iarg+1],false,lmp);
      if (sciter < 0)
        error->all(FLERR, iarg+1, "Fix nve/spin selfconsistent must be >= 0, not {}", sciter);
      iarg += 2;
    } else error->all(FLERR,"Illegal fix/nve/spin command");
  }

  // self-consistent iterations: of each single spin update (sequential), or of
  //   all spins at once (midpoint); the field is evaluated sciter+1 times per update
  // defaults: the original update (sequential), 4 field evaluations (midpoint)

  if (sciter < 0) sciter = (integrator == MIDPOINT) ? 3 : 0;
  niter = sciter + 1;

  // the sectoring algorithm is only needed for the sequential integrator in parallel

  sector_flag = ((comm->nprocs > 1) && (integrator == SEQUENTIAL)) ? 1 : 0;

  // iteration statistics of the midpoint integrator

  if (integrator == MIDPOINT) {
    vector_flag = 1;
    size_vector = 2;
    global_freq = 1;
    extvector = 0;
  }

  // check if the atom/spin style is defined

  if (!atom->sp_flag)
    error->all(FLERR,"Fix nve/spin requires atom/spin style");

  // initialize the magnetic interaction flags

  pair_spin_flag = 0;
  long_spin_flag = 0;
  precession_spin_flag = 0;
  maglangevin_flag = 0;
  tdamp_flag = temp_flag = 0;
  setforce_spin_flag = 0;
}

/* ---------------------------------------------------------------------- */

FixNVESpin::~FixNVESpin()
{
  memory->destroy(rsec);
  memory->destroy(stack_head);
  memory->destroy(stack_foot);
  memory->destroy(forward_stacks);
  memory->destroy(backward_stacks);
  memory->destroy(sp_old);
  memory->destroy(sp_new);
  memory->destroy(noise);
  delete [] spin_pairs;
  delete [] locklangevinspin;
  delete [] lockprecessionspin;
}

/* ---------------------------------------------------------------------- */

int FixNVESpin::setmask()
{
  int mask = 0;
  mask |= INITIAL_INTEGRATE;
  mask |= PRE_NEIGHBOR;
  mask |= FINAL_INTEGRATE;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixNVESpin::init()
{

  // set timesteps

  dtv = update->dt;
  dtf = 0.5 * update->dt * force->ftm2v;
  dts = 0.25 * update->dt;
  npairs = npairspin = 0;

  // set ptrs on Pair/Spin styles

  // loop 1: obtain # of Pairs, and # of Pair/Spin styles

  npairspin = 0;
  PairHybrid *hybrid = dynamic_cast<PairHybrid *>(force->pair_match("^hybrid",0));
  if (force->pair_match("^spin",0,0)) {        // only one Pair/Spin style
    pair = force->pair_match("^spin",0,0);
    if (hybrid == nullptr) npairs = 1;
    else npairs = hybrid->nstyles;
    npairspin = 1;
  } else if (force->pair_match("^spin",0,1)) { // more than one Pair/Spin style
    pair = force->pair_match("^spin",0,1);
    if (hybrid == nullptr) npairs = 1;
    else npairs = hybrid->nstyles;
    for (int i = 0; i<npairs; i++) {
      if (force->pair_match("^spin",0,i+1)) {
        npairspin ++;
      }
    }
  }

  // init length of vector of ptrs to Pair/Spin styles

  if (npairspin > 0) {
    delete[] spin_pairs;
    spin_pairs = new PairSpin*[npairspin];
  }

  // loop 2: fill vector with ptrs to Pair/Spin styles

  int count1 = 0;
  if (npairspin == 1) {
    count1 = 1;
    spin_pairs[0] = dynamic_cast<PairSpin *>(force->pair_match("^spin",0,0));
  } else if (npairspin > 1) {
    for (int i = 0; i<npairs; i++) {
      if (force->pair_match("^spin",0,i+1)) {
        spin_pairs[count1] = dynamic_cast<PairSpin *>(force->pair_match("^spin",0,i+1));
        count1++;
      }
    }
  }

  if (count1 != npairspin)
    error->all(FLERR,"Incorrect number of spin pair styles");

  // set pair/spin and long/spin flags

  if (npairspin >= 1) pair_spin_flag = 1;

  for (int i = 0; i<npairs; i++) {
    if (force->pair_match("spin/long",0,i)) {
      long_spin_flag = 1;
    }
  }

  // set ptrs for fix precession/spin styles
  // reset flags and cached pointers first, since the fixes
  // may have been deleted since a previous run

  precession_spin_flag = maglangevin_flag = setforce_spin_flag = 0;
  locksetforcespin = nullptr;

  auto precfixes = modify->get_fix_by_style("^precession/spin");
  nprecspin = (int) precfixes.size();
  if (nprecspin > 0) {
    precession_spin_flag = 1;
    delete[] lockprecessionspin;
    lockprecessionspin = new FixPrecessionSpin*[nprecspin];
    for (int i = 0; i < nprecspin; i++)
      lockprecessionspin[i] = dynamic_cast<FixPrecessionSpin *>(precfixes[i]);
  }

  // set ptrs for fix langevin/spin styles

  auto langfixes = modify->get_fix_by_style("^langevin/spin");
  nlangspin = (int) langfixes.size();
  if (nlangspin > 0) {
    maglangevin_flag = 1;
    delete[] locklangevinspin;
    locklangevinspin = new FixLangevinSpin*[nlangspin];
    for (int i = 0; i < nlangspin; i++) {
      locklangevinspin[i] = dynamic_cast<FixLangevinSpin *>(langfixes[i]);

      // the random field would be drawn again at each iteration

      if ((integrator == SEQUENTIAL) && (sciter > 0) && locklangevinspin[i]->temp_flag)
        error->all(FLERR, Error::NOLASTLINE, "Fix nve/spin selfconsistent with the sequential "
                   "integrator cannot be used with fix langevin/spin {} at a non-zero "
                   "temperature", locklangevinspin[i]->id);
    }
  }

  // ptrs FixSetForceSpin classes

  auto setforcefixes = modify->get_fix_by_style("^setforce/spin");
  if (!setforcefixes.empty()) {
    setforce_spin_flag = 1;
    locksetforcespin = dynamic_cast<FixSetForceSpin *>(setforcefixes.back());
  }

  nevals_step = 0;
  resid_local = 0.0;
  nfail_warn = 0;
  memory->destroy(noise);    // the number of fix langevin/spin may have changed

  // setting the sector variables/lists

  nsectors = 0;
  memory->destroy(rsec);
  memory->create(rsec,3,"nve/spin:rsec");

  // perform the sectoring operation

  if (sector_flag) sectoring();

  // the sectoring algorithm requires that atoms move less than half the
  //   neighbor skin between reneighborings, which is only guaranteed if
  //   reneighboring is considered on every step (with check no, lists
  //   are then rebuilt on every step, which is also safe)

  danger_flag = 0;
  if (sector_flag && lattice_flag && (comm->me == 0) &&
      ((neighbor->every > 1) || (neighbor->delay > 0) || neighbor->build_once))
    error->warning(FLERR, "Fix nve/spin with multiple processors and a moving lattice may "
                   "give inaccurate results if atoms move more than half the neighbor skin "
                   "distance between neighbor list builds. This is possible with the "
                   "current settings (neigh_modify every {} delay {} once {}). To avoid "
                   "this, use 'neigh_modify every 1 delay 0 check yes once no'",
                   neighbor->every, neighbor->delay, neighbor->build_once ? "yes" : "no");

  // init. size of stacking lists (sectoring)

  nlocal_max = atom->nlocal;
  memory->grow(stack_head,nsectors,"nve/spin:stack_head");
  memory->grow(stack_foot,nsectors,"nve/spin:stack_foot");
  memory->grow(backward_stacks,nlocal_max,"nve/spin:backward_stacks");
  memory->grow(forward_stacks,nlocal_max,"nve/spin:forward_stacks");
}

/* ---------------------------------------------------------------------- */

void FixNVESpin::initial_integrate(int /*vflag*/)
{
  double dtfm;

  double **x = atom->x;
  double **v = atom->v;
  double **f = atom->f;
  double *rmass = atom->rmass;
  double *mass = atom->mass;
  int nlocal = atom->nlocal;
  if (igroup == atom->firstgroup) nlocal = atom->nfirst;
  int *type = atom->type;
  int *mask = atom->mask;

  // update half v for all atoms

  if (lattice_flag) {
    for (int i = 0; i < nlocal; i++) {
      if (mask[i] & groupbit) {
        if (rmass) dtfm = dtf / rmass[i];
        else dtfm = dtf / mass[type[i]];
        v[i][0] += dtfm * f[i][0];
        v[i][1] += dtfm * f[i][1];
        v[i][2] += dtfm * f[i][2];
      }
    }
  }

  // per-timestep preparation of fix setforce/spin (instead of per spin)

  if (setforce_spin_flag) locksetforcespin->setup_single_setforce_spin();

  // update half s for all atoms
  // sectoring: synchronous sublattice algorithm of Tranchida et al.,
  //   J Comput Phys 372, 406 (2018), Sec. 5, after Shim and Amar,
  //   Phys Rev B 71, 125432 (2005): same-index sectors on different procs
  //   do not interact, so they are updated at the same time
  // communicate ghost positions (and spins) once, since other fixes may have
  //   changed positions or box since the last comm (e.g. fix deform remap x),
  //   then only ghost spins
  // no comm between the forward and the backward update of the last sector:
  //   only ghosts of that sector are out of date then, and atoms of a sector
  //   never interact with ghosts of the same sector on other processors
  //   (derived here from the sector geometry, not taken from the paper)

  nevals_step = 0;
  if (integrator == MIDPOINT) {                 // all spins at once
    MidpointSpinStep(0.5 * update->dt);
  } else if (sector_flag) {                     // sectoring seq. update
    for (int j = 0; j < nsectors; j++) {        // advance quarter s for nlocal
      if (j == 0) comm->forward_comm();
      else comm->forward_comm(this);
      int i = stack_foot[j];
      while (i >= 0) {
        const int next = forward_stacks[i];
        if (mask[i] & groupbit) {
          UpdateSingleSpin(i);
        }
        i = next;
      }
    }
    for (int j = nsectors-1; j >= 0; j--) {     // advance quarter s for nlocal
      if (j < nsectors-1) comm->forward_comm(this);
      int i = stack_head[j];
      while (i >= 0) {
        const int next = backward_stacks[i];
        if (mask[i] & groupbit) {
          UpdateSingleSpin(i);
        }
        i = next;
      }
    }
  } else {                                       // serial seq. update
    comm->forward_comm();                        // comm. positions of ghost atoms
    for (int i = 0; i < nlocal; i++) {           // advance quarter s for nlocal
      if (mask[i] & groupbit) {
        UpdateSingleSpin(i);
      }
    }
    for (int i = nlocal-1; i >= 0; i--) {        // advance quarter s for nlocal
      if (mask[i] & groupbit) {
        UpdateSingleSpin(i);
      }
    }
  }

  // update x for all particles

  if (lattice_flag) {
    for (int i = 0; i < nlocal; i++) {
      if (mask[i] & groupbit) {
        x[i][0] += dtv * v[i][0];
        x[i][1] += dtv * v[i][1];
        x[i][2] += dtv * v[i][2];
      }
    }
  }

  // update half s for all particles
  // ghost positions have changed: communicate them (and spins) once,
  //   then only ghost spins (none before the backward update of the last sector)

  if (integrator == MIDPOINT) {                 // all spins at once
    MidpointSpinStep(0.5 * update->dt);
  } else if (sector_flag) {                     // sectoring seq. update
    for (int j = 0; j < nsectors; j++) {        // advance quarter s for nlocal
      if (j == 0) comm->forward_comm();
      else comm->forward_comm(this);
      int i = stack_foot[j];
      while (i >= 0) {
        const int next = forward_stacks[i];
        if (mask[i] & groupbit) {
          UpdateSingleSpin(i);
        }
        i = next;
      }
    }
    for (int j = nsectors-1; j >= 0; j--) {     // advance quarter s for nlocal
      if (j < nsectors-1) comm->forward_comm(this);
      int i = stack_head[j];
      while (i >= 0) {
        const int next = backward_stacks[i];
        if (mask[i] & groupbit) {
          UpdateSingleSpin(i);
        }
        i = next;
      }
    }
  } else {                                      // serial seq. update
    comm->forward_comm();                       // comm. positions of ghost atoms
    for (int i = 0; i < nlocal; i++) {          // advance quarter s for nlocal-1
      if (mask[i] & groupbit) {
        UpdateSingleSpin(i);
      }
    }
    for (int i = nlocal-1; i >= 0; i--) {       // advance quarter s for nlocal-1
      if (mask[i] & groupbit) {
        UpdateSingleSpin(i);
      }
    }
  }
}

/* ----------------------------------------------------------------------
   setup pre_neighbor()
---------------------------------------------------------------------- */

void FixNVESpin::setup_pre_neighbor()
{
  pre_neighbor();
}

/* ----------------------------------------------------------------------
   store in two linked lists the advance order of the spins (sectoring)
---------------------------------------------------------------------- */

void FixNVESpin::pre_neighbor()
{
  double **x = atom->x;
  int nlocal = atom->nlocal;

  // redo the sectoring, since the sub-domains may have changed
  //   since the last call (changing box, load balancing)

  if (sector_flag) {
    sectoring();
    memory->grow(stack_head,nsectors,"nve/spin:stack_head");
    memory->grow(stack_foot,nsectors,"nve/spin:stack_foot");

    // warn once per run if atoms have moved more than half the skin
    //   between two neighbor list builds (counted by Neighbor)

    if (!danger_flag && (neighbor->ndanger > 0)) {
      danger_flag = 1;
      if (comm->me == 0)
        error->warning(FLERR, "Fix nve/spin: atoms moved more than half the neighbor skin "
                       "distance between neighbor list builds, so spins on different "
                       "processors may have been updated in the wrong order. "
                       "Use 'neigh_modify every 1 delay 0 check yes'");
    }
  }

  if (nlocal_max < nlocal) {                    // grow linked lists if necessary
    nlocal_max = nlocal;
    memory->grow(backward_stacks,nlocal_max,"nve/spin:backward_stacks");
    memory->grow(forward_stacks,nlocal_max,"nve/spin:forward_stacks");
  }

  for (int j = 0; j < nsectors; j++) {
    stack_head[j] = -1;
    stack_foot[j] = -1;
  }

  int nseci;
  for (int j = 0; j < nsectors; j++) {          // stacking backward order
    for (int i = 0; i < nlocal; i++) {
      nseci = coords2sector(x[i]);
      if (j != nseci) continue;
      backward_stacks[i] = stack_head[j];
      stack_head[j] = i;
    }
  }
  for (int j = nsectors-1; j >= 0; j--) {       // stacking forward order
    for (int i = nlocal-1; i >= 0; i--) {
      nseci = coords2sector(x[i]);
      if (j != nseci) continue;
      forward_stacks[i] = stack_foot[j];
      stack_foot[j] = i;
    }
  }

}

/* ----------------------------------------------------------------------
   compute the magnetic torque for the spin ii
---------------------------------------------------------------------- */

void FixNVESpin::ComputeInteractionsSpin(int i)
{
  double spi[3], fmi[3];

  double **sp = atom->sp;
  double **fm = atom->fm;

  // force computation for spin i

  spi[0] = sp[i][0];
  spi[1] = sp[i][1];
  spi[2] = sp[i][2];

  fmi[0] = fmi[1] = fmi[2] = 0.0;

  // update magnetic pair interactions

  if (pair_spin_flag) {
    for (int k = 0; k < npairspin; k++) {
      spin_pairs[k]->compute_single_pair(i,fmi);
    }
  }

  // update magnetic precession interactions

  if (precession_spin_flag) {
    for (int k = 0; k < nprecspin; k++) {
      lockprecessionspin[k]->compute_single_precession(i,spi,fmi);
    }
  }

  // update langevin damping and random force

  if (maglangevin_flag) {               // mag. langevin
    if (integrator == MIDPOINT) {
      for (int k = 0; k < nlangspin; k++)
        locklangevinspin[k]->compute_single_langevin_noise(i,spi,fmi,&noise[i][3*k]);
    } else {
      for (int k = 0; k < nlangspin; k++) {
        locklangevinspin[k]->compute_single_langevin(i,spi,fmi);
      }
    }
  }

  // update setforce of magnetic interactions

  if (setforce_spin_flag) {
    locksetforcespin->single_setforce_spin(i,fmi);
  }

  // replace the magnetic force fm[i] by its new value fmi

  fm[i][0] = fmi[0];
  fm[i][1] = fmi[1];
  fm[i][2] = fmi[2];
}

/* ----------------------------------------------------------------------
   divide each domain into 2, 4, or 8 sectors, by bisecting it in each
   direction divided between several procs (Tranchida et al. 2018, Sec. 5,
   always bisect in all directions and only require sectors wider than
   the cutoff; the skin is added here, see below)
   for triclinic boxes, the sectors are defined in lamda coordinates
---------------------------------------------------------------------- */

void FixNVESpin::sectoring()
{
  // extract larger cutoff from PairSpin styles
  // use the largest per-type cutoff if available, since this is the distance
  //   checked in compute_single_pair(), and it may be smaller than the global one

  double rv, cutoff;
  rv = cutoff = 0.0;
  int dim = 0;
  const int ntypes = atom->ntypes;
  for (int i = 0; i < npairspin ; i++) {
    cutoff = *((double *) spin_pairs[i]->extract("cut",dim));
    auto **cut_spin = (double **) spin_pairs[i]->extract("cut_spin",dim);
    if (cut_spin && (dim == 2)) {
      cutoff = 0.0;
      for (int itype = 1; itype <= ntypes; itype++)
        for (int jtype = itype; jtype <= ntypes; jtype++)
          if (spin_pairs[i]->setflag[itype][jtype])
            cutoff = MAX(cutoff,cut_spin[itype][jtype]);
    }
    rv = MAX(rv,cutoff);
  }

  if (rv == 0.0)
   error->all(FLERR, Error::NOLASTLINE,
              "No suitable cutoff found for sectoring operation: rv = {}", rv);

  // atoms may move up to half the skin distance between reneighborings,
  //   so the sector width must include the skin to keep spins of
  //   same-index sectors on neighboring procs out of interaction range
  //   (derived here from the sector geometry, not taken from the paper)

  rv += neighbor->skin;

  // extent of the subdomain and cutoff in each direction
  // for triclinic boxes, convert the cutoff to the lamda distance
  //   between parallel faces of the box, same as for the ghost cutoff in Comm

  double rs[3], rcut[3];
  if (domain->triclinic) {
    const double *h_inv = domain->h_inv;
    for (int d = 0; d < 3; d++) rs[d] = domain->subhi_lamda[d] - domain->sublo_lamda[d];
    rcut[0] = rv * sqrt(h_inv[0] * h_inv[0] + h_inv[5] * h_inv[5] + h_inv[4] * h_inv[4]);
    rcut[1] = rv * sqrt(h_inv[1] * h_inv[1] + h_inv[3] * h_inv[3]);
    rcut[2] = rv * h_inv[2];
  } else {
    for (int d = 0; d < 3; d++) {
      rs[d] = domain->subhi[d] - domain->sublo[d];
      rcut[d] = rv;
    }
  }

  // split a direction in two sectors only if it is divided between several procs
  // in the other directions, the neighbors of a proc are periodic images of its
  //   own atoms, which are kept up to date via sametag in AdvanceSingleSpin()
  // with a tiled decomposition, split all directions

  const char *dimname[3] = {"x", "y", "z"};
  nsectors = 1;
  for (int d = 0; d < 3; d++) {
    secdim[d] = 0;
    if (d < domain->dimension)
      secdim[d] = (comm->layout == Comm::LAYOUT_TILED) || (comm->procgrid[d] > 1);
    if (secdim[d]) nsectors *= 2;

    // each sector must be at least as wide as cutoff + skin

    if (secdim[d] && (rs[d] < 2.0 * rcut[d]))
      error->all(FLERR, Error::NOLASTLINE,
                 "Processor sub-domain of fix nve/spin is {:.8} wide in {} direction, but "
                 "must be at least {:.8} = 2 x (largest magnetic cutoff + neighbor skin). "
                 "Use fewer processors in this direction (see the processors command)",
                 rs[d] * rv / rcut[d], dimname[d], 2.0 * rv);

    rsec[d] = secdim[d] ? 0.5 * rs[d] : rs[d];
  }
}

/* ----------------------------------------------------------------------
   define sector for an atom at a position x[i]
---------------------------------------------------------------------- */

int FixNVESpin::coords2sector(double *x)
{
  double lamda[3];
  double *xs = x;
  double *sublo = domain->sublo;

  if (domain->triclinic) {
    domain->x2lamda(x, lamda);
    xs = lamda;
    sublo = domain->sublo_lamda;
  }

  // one bit per split direction, in x,y,z order

  int nseci = 0;
  int bit = 1;
  for (int d = 0; d < 3; d++) {
    if (!secdim[d]) continue;
    if (xs[d] > (sublo[d] + rsec[d])) nseci += bit;
    bit *= 2;
  }

  return nseci;
}

/* ----------------------------------------------------------------------
   rotate the spin s about the field fm during a time dts:
   g = s + dts/2 fm x (s + g) (Cayley transform), so that |g| = |s|
   single-spin propagator of Omelyan, Mryglod, and Folk, Phys Rev Lett 86,
   898 (2001), in the form of Eq. (15) of Tranchida et al. (2018)
---------------------------------------------------------------------- */

static void RotateSpin(const double *s, const double *fm, double dts, double *g)
{
  double fm2,energy,dts2;
  double cp[3];

  fm2 = (fm[0]*fm[0])+(fm[1]*fm[1])+(fm[2]*fm[2]);
  energy = (s[0]*fm[0])+(s[1]*fm[1])+(s[2]*fm[2]);
  dts2 = dts*dts;

  cp[0] = fm[1]*s[2] - fm[2]*s[1];
  cp[1] = fm[2]*s[0] - fm[0]*s[2];
  cp[2] = fm[0]*s[1] - fm[1]*s[0];

  g[0] = s[0] + cp[0]*dts;
  g[1] = s[1] + cp[1]*dts;
  g[2] = s[2] + cp[2]*dts;

  g[0] += (fm[0]*energy - 0.5*s[0]*fm2)*0.5*dts2;
  g[1] += (fm[1]*energy - 0.5*s[1]*fm2)*0.5*dts2;
  g[2] += (fm[2]*energy - 0.5*s[2]*fm2)*0.5*dts2;

  g[0] /= (1.0 + 0.25*fm2*dts2);
  g[1] /= (1.0 + 0.25*fm2*dts2);
  g[2] /= (1.0 + 0.25*fm2*dts2);
}

/* ----------------------------------------------------------------------
   compute the field on spin i and advance it of a timestep dts
   with sciter > 0, the field is evaluated at the midpoint (s + s')/2 of
   the update, found by sciter fixed-point iterations; this makes the
   update time-symmetric also when the field on spin i depends on s_i
   (anisotropy, biquadratic exchange, ...)
   with tol > 0, the iterations stop once no component of the new spin
   changes by more than tol between two iterations
---------------------------------------------------------------------- */

void FixNVESpin::UpdateSingleSpin(int i)
{
  int *sametag = atom->sametag;
  double **sp = atom->sp;
  double **fm = atom->fm;
  double s0[3],g[3],gold[3];

  ComputeInteractionsSpin(i);

  if (sciter > 0) {
    s0[0] = sp[i][0];
    s0[1] = sp[i][1];
    s0[2] = sp[i][2];
    for (int k = 0; k < sciter; k++) {
      RotateSpin(s0,fm[i],dts,g);
      if ((tol > 0.0) && (k > 0)) {
        const double resid = MAX(MAX(fabs(g[0] - gold[0]),fabs(g[1] - gold[1])),
                                 fabs(g[2] - gold[2]));
        if (resid < tol) break;    // fm[i] is the field at the converged midpoint
      }
      gold[0] = g[0];
      gold[1] = g[1];
      gold[2] = g[2];
      sp[i][0] = 0.5*(s0[0] + g[0]);
      sp[i][1] = 0.5*(s0[1] + g[1]);
      sp[i][2] = 0.5*(s0[2] + g[2]);

      // periodic images of spin i on this proc, which spin i may interact
      //   with in small boxes, also take the midpoint value
      //   (AdvanceSingleSpin() sets them to the new value afterwards)

      for (int j = sametag[i]; j >= 0; j = sametag[j]) {
        sp[j][0] = sp[i][0];
        sp[j][1] = sp[i][1];
        sp[j][2] = sp[i][2];
      }
      ComputeInteractionsSpin(i);
    }
    sp[i][0] = s0[0];
    sp[i][1] = s0[1];
    sp[i][2] = s0[2];
  }

  AdvanceSingleSpin(i);
}

/* ----------------------------------------------------------------------
   advance the spin i of a timestep dts
---------------------------------------------------------------------- */

void FixNVESpin::AdvanceSingleSpin(int i)
{
  int j=0;
  int *sametag = atom->sametag;
  double **sp = atom->sp;
  double **fm = atom->fm;
  double g[3];

  RotateSpin(sp[i],fm[i],dts,g);

  sp[i][0] = g[0];
  sp[i][1] = g[1];
  sp[i][2] = g[2];

  // comm. sp[i] to atoms with same tag (periodic images on this proc)
  // needed for the serial algo, and for the sectoring algo in directions
  //   that are not split into sectors

  if (sametag[i] >= 0) {
    j = sametag[i];
    while (j >= 0) {
      sp[j][0] = sp[i][0];
      sp[j][1] = sp[i][1];
      sp[j][2] = sp[i][2];
      j = sametag[j];
    }
  }

}

/* ----------------------------------------------------------------------
   advance all spins by a time h with the implicit midpoint rule:
     s_i(h) = s_i(0) + h fm_i(m) x m_i,  m = (s(0) + s(h)) / 2
   written as a rotation of s_i(0) about fm_i(m) (exact spin length),
   and solved by fixed-point iteration, starting from s(h) = s(0).
   Each iteration evaluates the field of all local spins from the
   midpoints of the previous iterate, so all spins can be updated at
   once and only the ghost spins need to be communicated.
   For a spin energy that is a quadratic function of the spins (exchange,
   DMI, anisotropy, ...), the converged scheme conserves it exactly
   (quadratic invariants: Hairer, Lubich, and Wanner, Geometric Numerical
   Integration, 2nd ed., Springer 2006, Chapter IV).  This is the classical
   midpoint rule, which is not symplectic for spin systems in general,
   unlike the spherical midpoint rule of McLachlan, Modin, and Verdier,
   Phys Rev E 89, 061301 (2014), Eq. (2), which evaluates the field at
   normalized midpoints; the fixed-point iteration is the one discussed there.
---------------------------------------------------------------------- */

void FixNVESpin::MidpointSpinStep(double h)
{
  double **sp = atom->sp;
  double **fm = atom->fm;
  int *mask = atom->mask;
  int nlocal = atom->nlocal;
  if (igroup == atom->firstgroup) nlocal = atom->nfirst;

  if (atom->nmax > nmid_max) {
    nmid_max = atom->nmax;
    memory->grow(sp_old,nmid_max,3,"nve/spin:sp_old");
    memory->grow(sp_new,nmid_max,3,"nve/spin:sp_new");
    memory->destroy(noise);
  }

  // random fields of fix langevin/spin: drawn once per spin and step and kept
  //   fixed during the iterations (amplitude for a step of length h), which
  //   corresponds to the Stratonovich interpretation of the stochastic equation
  //   (Garcia-Palacios and Lazaro, Phys Rev B 58, 14937 (1998)), as in the
  //   midpoint schemes of Mentink et al., J Phys Condens Matter 22, 176001 (2010)

  if (maglangevin_flag) {
    if (!noise) memory->create(noise,nmid_max,3*nlangspin,"nve/spin:noise");
    for (int i = 0; i < nlocal; i++)
      if (mask[i] & groupbit)
        for (int k = 0; k < nlangspin; k++)
          locklangevinspin[k]->draw_noise(i,h,&noise[i][3*k]);
  }

  // positions may have changed since the last comm:
  //   communicate positions and spins of ghost atoms

  comm->forward_comm();

  for (int i = 0; i < nlocal; i++) {
    sp_old[i][0] = sp_new[i][0] = sp[i][0];
    sp_old[i][1] = sp_new[i][1] = sp[i][1];
    sp_old[i][2] = sp_new[i][2] = sp[i][2];
  }

  // atom->sp holds the midpoints of the current iterate during the iterations
  //   (sp_old in the first iteration)

  double g[3], resid = 0.0;
  int nevals = 0;
  int converged = 0;
  while (true) {
    resid = 0.0;
    for (int i = 0; i < nlocal; i++) {
      if (mask[i] & groupbit) {
        ComputeInteractionsSpin(i);
        RotateSpin(sp_old[i],fm[i],h,g);
        for (int k = 0; k < 3; k++) {
          resid = MAX(resid,fabs(g[k] - sp_new[i][k]));
          sp_new[i][k] = g[k];
        }
      }
    }
    nevals++;

    if (tol > 0.0) {
      double resid_all;
      MPI_Allreduce(&resid,&resid_all,1,MPI_DOUBLE,MPI_MAX,world);
      if (resid_all < tol) {
        converged = 1;
        break;
      }
    }
    if (nevals >= niter) break;

    for (int i = 0; i < nlocal; i++) {
      if (mask[i] & groupbit) {
        sp[i][0] = 0.5 * (sp_old[i][0] + sp_new[i][0]);
        sp[i][1] = 0.5 * (sp_old[i][1] + sp_new[i][1]);
        sp[i][2] = 0.5 * (sp_old[i][2] + sp_new[i][2]);
      }
    }
    comm->forward_comm(this);
  }

  // final spins of local atoms
  // ghost spins are updated by the next comm of positions and spins

  for (int i = 0; i < nlocal; i++) {
    sp[i][0] = sp_new[i][0];
    sp[i][1] = sp_new[i][1];
    sp[i][2] = sp_new[i][2];
  }

  nevals_step += nevals;
  resid_local = resid;

  if ((tol > 0.0) && !converged && !nfail_warn) {
    nfail_warn = 1;
    if (comm->me == 0)
      error->warning(FLERR, "Fix nve/spin midpoint integrator: the spins did not converge to "
                     "tol = {} with selfconsistent {} at step {}. Increase selfconsistent "
                     "or reduce the timestep", tol, sciter, update->ntimestep);
  }
}

/* ----------------------------------------------------------------------
   output: number of field evaluations per spin in the last timestep, and
   largest change of a spin component in the last iteration of the
   midpoint integrator
---------------------------------------------------------------------- */

double FixNVESpin::compute_vector(int n)
{
  if (n == 0) return (double) nevals_step;
  double resid_all = 0.0;
  MPI_Allreduce(&resid_local,&resid_all,1,MPI_DOUBLE,MPI_MAX,world);
  return resid_all;
}

/* ---------------------------------------------------------------------- */

void FixNVESpin::final_integrate()
{
  double dtfm;

  double **v = atom->v;
  double **f = atom->f;
  double *rmass = atom->rmass;
  double *mass = atom->mass;
  int nlocal = atom->nlocal;
  if (igroup == atom->firstgroup) nlocal = atom->nfirst;
  int *type = atom->type;
  int *mask = atom->mask;

  // update half v for all particles

  if (lattice_flag) {
    for (int i = 0; i < nlocal; i++) {
      if (mask[i] & groupbit) {
        if (rmass) dtfm = dtf / rmass[i];
        else dtfm = dtf / mass[type[i]];
        v[i][0] += dtfm * f[i][0];
        v[i][1] += dtfm * f[i][1];
        v[i][2] += dtfm * f[i][2];
      }
    }
  }

}

/* ----------------------------------------------------------------------
   pack/unpack only the spin direction of ghost atoms (sectoring algo)
---------------------------------------------------------------------- */

int FixNVESpin::pack_forward_comm(int n, int *list, double *buf,
                                  int /*pbc_flag*/, int * /*pbc*/)
{
  double **sp = atom->sp;
  int m = 0;
  for (int i = 0; i < n; i++) {
    const int j = list[i];
    buf[m++] = sp[j][0];
    buf[m++] = sp[j][1];
    buf[m++] = sp[j][2];
  }
  return m;
}

/* ---------------------------------------------------------------------- */

void FixNVESpin::unpack_forward_comm(int n, int first, double *buf)
{
  double **sp = atom->sp;
  int m = 0;
  const int last = first + n;
  for (int i = first; i < last; i++) {
    sp[i][0] = buf[m++];
    sp[i][1] = buf[m++];
    sp[i][2] = buf[m++];
  }
}

/* ---------------------------------------------------------------------- */

double FixNVESpin::memory_usage()
{
  double bytes = (double) nlocal_max * 2 * sizeof(int);     // backward_stacks + forward_stacks
  bytes += (double) nsectors * 2 * sizeof(int);             // stack_head + stack_foot
  return bytes;
}
