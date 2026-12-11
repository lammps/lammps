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
   Contributing author: Joel Clemmer (SNL)
     reading/writing references: Zachary White (Boulder)
------------------------------------------------------------------------- */

#include "bond_bpm.h"

#include "atom.h"
#include "citeme.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "fix.h"
#include "fix_bond_history.h"
#include "fix_store_local.h"
#include "fix_update_special_bonds.h"
#include "force.h"
#include "memory.h"
#include "modify.h"
#include "neighbor.h"
#include "update.h"
#include "table_file_reader.h"

#include <cmath>
#include <cstring>
#include <map>

using namespace LAMMPS_NS;

static const char cite_bpm[] =
    "BPM bond style: https://doi.org/10.1039/D3SM01373A\n\n"
    "@Article{Clemmer2024,\n"
    " author =  {Clemmer, Joel T. and Monti, Joseph M. and Lechman, Jeremy B.},\n"
    " title =   {A soft departure from jamming: the compaction of deformable\n"
    "            granular matter under high pressures},\n"
    " journal = {Soft Matter},\n"
    " year =    2024,\n"
    " volume =  20,\n"
    " number =  8,\n"
    " pages =   {1702--1718}\n"
    "}\n\n";

/* ---------------------------------------------------------------------- */

BondBPM::BondBPM(LAMMPS *_lmp) :
    Bond(_lmp), id_fix_dummy_special(nullptr), id_fix_dummy_history(nullptr),
    id_fix_update_special_bonds(nullptr), id_fix_bond_history(nullptr), id_fix_store_local(nullptr),
    id_fix_property_atom(nullptr), id_fix_write_ref(nullptr), ref_filename(nullptr),
    fix_store_local(nullptr), fix_write_ref(nullptr), fix_bond_history(nullptr),
    fix_update_special_bonds(nullptr), bListdata(nullptr), bHistdata(nullptr),
    pack_choice(nullptr), output_data(nullptr), output_data_ref(nullptr)
{
  overlay_flag = 0;
  property_atom_flag = 0;
  break_flag = 1;
  ignore_special_flag = 0;
  nvalues = 0;
  nvalues_ref = 0;
  writedata = 0;

  nhistory = 0;
  n_histories = 0;
  update_flag = 0;
  hybrid_flag = 0;
  reference_flag = 0;
  restore_flag = 0;
  store_local_freq = 0;
  write_ref_freq = 0;
  nhistory_write = 0;
  nentries = 0;
  nbonddata = 0;

  r0_max_estimate = 0.0;
  max_stretch = 1.0;

  // create dummy fix as placeholder for FixUpdateSpecialBonds & BondHistory
  // this is so final order of Modify:fix will conform to input script
  // BondHistory technically only needs this if updateflag = 1

  id_fix_dummy_special = utils::strdup(fmt::format("BPM_DUMMY_SPECIAL_{}", instance_total));
  modify->add_fix(fmt::format("{} all DUMMY ", id_fix_dummy_special));

  id_fix_dummy_history = utils::strdup(fmt::format("BPM_DUMMY_HISTORY_{}", instance_total));
  modify->add_fix(fmt::format("{} all DUMMY ", id_fix_dummy_history));

  if (lmp->citeme) lmp->citeme->add(cite_bpm);
}

/* ---------------------------------------------------------------------- */

BondBPM::~BondBPM()
{
  delete[] pack_choice;

  if (id_fix_dummy_special) modify->delete_fix(id_fix_dummy_special);
  if (id_fix_dummy_history) modify->delete_fix(id_fix_dummy_history);
  if (id_fix_update_special_bonds) modify->delete_fix(id_fix_update_special_bonds);
  if (fix_bond_history) modify->delete_fix(id_fix_bond_history);
  if (id_fix_store_local) modify->delete_fix(id_fix_store_local);
  // the write/history fix may have been removed with unfix
  if (id_fix_write_ref && modify->get_fix_by_id(id_fix_write_ref))
    modify->delete_fix(id_fix_write_ref);
  if (id_fix_property_atom) modify->delete_fix(id_fix_property_atom);

  delete[] id_fix_update_special_bonds;
  delete[] id_fix_bond_history;
  delete[] id_fix_store_local;
  delete[] id_fix_write_ref;
  delete[] id_fix_property_atom;

  memory->destroy(output_data);
  memory->destroy(output_data_ref);
  memory->destroy(bListdata);
  memory->destroy(bHistdata);
}

/* ---------------------------------------------------------------------- */

void BondBPM::init_style()
{
  if (id_fix_store_local) {
    auto *ifix = modify->get_fix_by_id(id_fix_store_local);
    if (!ifix) error->all(FLERR, "Cannot find fix STORE/LOCAL id {}", id_fix_store_local);
    if (strcmp(ifix->style, "STORE/LOCAL") != 0)
      error->all(FLERR, "Incorrect fix style matched, not STORE/LOCAL: {}", ifix->style);
    fix_store_local = dynamic_cast<FixStoreLocal *>(ifix);
    fix_store_local->nvalues = nvalues;
  }

  if (overlay_flag) {
    // With break no, overlay/pair doesn't really do anything
    // Only double checks that special weights are unity
    if (force->special_lj[1] != 1.0 || force->special_lj[2] != 1.0 ||
        force->special_lj[3] != 1.0 || force->special_coul[1] != 1.0 ||
        force->special_coul[2] != 1.0 || force->special_coul[3] != 1.0)
      error->all(FLERR,
                 "With overlay/pair yes, BPM bond styles require a value of 1.0 for all "
                 "special_bonds weights");
  }

  if (!ignore_special_flag && break_flag) {
    if (overlay_flag) {
      if (id_fix_update_special_bonds) {
        modify->delete_fix(id_fix_update_special_bonds);
        delete[] id_fix_update_special_bonds;
        id_fix_update_special_bonds = nullptr;
      }
    } else {
      // Require atoms know about all of their bonds and if they break
      if (force->newton_bond)
        error->all(FLERR,
                   "With overlay/pair no and break yes, BPM bond styles require Newton bond off");

      // special lj must be 0 1 1 to exclude pair forces between bonded particles
      if (force->special_lj[1] != 0.0 || force->special_lj[2] != 1.0 || force->special_lj[3] != 1.0)
        error->all(FLERR,
                   "With overlay/pair no, BPM bond styles require special LJ weights = 0,1,1");
      // special coulomb must be 1 1 1 to ensure all pairs are included in the
      //    neighbor list and 1-3 and 1-4 special bond lists are skipped
      if (force->special_coul[1] != 1.0 || force->special_coul[2] != 1.0 ||
           force->special_coul[3] != 1.0)
        error->all(FLERR,
                   "With overlay/pair no and break yes, BPM bond styles requires special Coulomb "
                   "weights = 1,1,1");

      if (id_fix_dummy_special) {
        // check if an update fix already exists, if so use it
        auto fixes = modify->get_fix_by_style("UPDATE_SPECIAL_BONDS");
        if (!fixes.empty() ) {
          fix_update_special_bonds = dynamic_cast<FixUpdateSpecialBonds *>(fixes[0]);
        } else {
          id_fix_update_special_bonds = utils::strdup("BPM_UPDATE_SPECIAL_BONDS");
          auto *newfix = modify->replace_fix(
            id_fix_dummy_special,
            fmt::format("{} all UPDATE_SPECIAL_BONDS", id_fix_update_special_bonds), 1);
          fix_update_special_bonds = dynamic_cast<FixUpdateSpecialBonds *>(newfix);
        }
        delete[] id_fix_dummy_special;
        id_fix_dummy_special = nullptr;
      }
    }

    // special 1-3 and 1-4 weights must be 1 to prevent building 1-3 and 1-4 special bond lists
    if (force->special_lj[2] != 1.0 || force->special_lj[3] != 1.0 ||
        force->special_coul[2] != 1.0 || force->special_coul[3] != 1.0)
      error->all(FLERR, "Bond style bpm requires 1-3 and 1-4 special weights of 1.0");

    if (force->angle || force->dihedral || force->improper)
      error->all(FLERR, "Bond style bpm cannot break with 3,4-body interactions");
    if (atom->molecular == 2)
      error->all(FLERR, "Bond style bpm cannot break with atom style template");
  } else {
    if (id_fix_update_special_bonds) {
      modify->delete_fix(id_fix_update_special_bonds);
      delete[] id_fix_update_special_bonds;
      id_fix_update_special_bonds = nullptr;
    }
  }

  // If a bond type isn't set, must be using bond style hybrid
  hybrid_flag = 0;
  for (int i = 1; i <= atom->nbondtypes; i++)
    if (!setflag[i]) hybrid_flag = 1;

  // Set up necessary history fix
  if (!fix_bond_history) {
    auto *newfix = modify->replace_fix(
        id_fix_dummy_history,
        fmt::format("{} all BOND_HISTORY {} {}", id_fix_bond_history, update_flag, nhistory), 1);
    fix_bond_history = dynamic_cast<FixBondHistory *>(newfix);
    delete[] id_fix_dummy_history;
    id_fix_dummy_history = nullptr;
  }

  fix_bond_history->setflag = setflag;

  // the write/history fix is created in settings() so it can be used before the first run

  if (id_fix_write_ref) {
    auto *ifix = modify->get_fix_by_id(id_fix_write_ref);
    if (!ifix)
      error->all(FLERR, Error::NOLASTLINE, "Cannot find fix {} for bond style {} write/history",
                 id_fix_write_ref, force->bond_style);
    if (strcmp(ifix->style, "STORE/LOCAL") != 0)
      error->all(FLERR, Error::NOLASTLINE, "Incorrect fix style matched, not STORE/LOCAL: {}",
                 ifix->style);
    fix_write_ref = dynamic_cast<FixStoreLocal *>(ifix);
    if (nvalues_ref < nhistory + 2)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix {} for bond style {} write/history has {} columns, needs at least {}",
                 id_fix_write_ref, force->bond_style, nvalues_ref, nhistory + 2);
  }

  // find all instances of bond history to delete/shift data
  // (bond hybrid may create multiple)
  histories = modify->get_fix_by_style("BOND_HISTORY");
  n_histories = histories.size();
}

/* ----------------------------------------------------------------------
   global settings
   All args before store/local command are saved for potential args
     for specific bond BPM substyles
   All args after optional stode/local command are variables stored
     in the compute store/local
------------------------------------------------------------------------- */

void BondBPM::settings(int narg, char **arg)
{
  leftover_iarg.clear();

  int iarg = 0;
  while (iarg < narg) {
    if (strcmp(arg[iarg], "store/local") == 0) {
      nvalues = 0;
      id_fix_store_local = utils::strdup(arg[iarg + 1]);
      store_local_freq = utils::inumeric(FLERR, arg[iarg + 2], false, lmp);
      pack_choice = new FnPtrPack[narg - iarg - 1];
      iarg += 3;
      while (iarg < narg) {
        if (strcmp(arg[iarg], "id1") == 0) {
          pack_choice[nvalues++] = &BondBPM::pack_id1;
        } else if (strcmp(arg[iarg], "id2") == 0) {
          pack_choice[nvalues++] = &BondBPM::pack_id2;
        } else if (strcmp(arg[iarg], "time") == 0) {
          pack_choice[nvalues++] = &BondBPM::pack_time;
        } else if (strcmp(arg[iarg], "x") == 0) {
          pack_choice[nvalues++] = &BondBPM::pack_x;
        } else if (strcmp(arg[iarg], "y") == 0) {
          pack_choice[nvalues++] = &BondBPM::pack_y;
        } else if (strcmp(arg[iarg], "z") == 0) {
          pack_choice[nvalues++] = &BondBPM::pack_z;
        } else if (strcmp(arg[iarg], "x/ref") == 0) {
          pack_choice[nvalues++] = &BondBPM::pack_x_ref;
          property_atom_flag = 1;
        } else if (strcmp(arg[iarg], "y/ref") == 0) {
          pack_choice[nvalues++] = &BondBPM::pack_y_ref;
          property_atom_flag = 1;
        } else if (strcmp(arg[iarg], "z/ref") == 0) {
          pack_choice[nvalues++] = &BondBPM::pack_z_ref;
          property_atom_flag = 1;
        } else {
          break;
        }
        iarg++;
      }
    } else if (strcmp(arg[iarg], "overlay/pair") == 0) {
      if (iarg + 1 > narg)
        utils::missing_cmd_args(FLERR, "bond/bpm overlay/pair", error);
      overlay_flag = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "break") == 0) {
      if (iarg + 1 > narg)
        utils::missing_cmd_args(FLERR, "bond/bpm break", error);
      break_flag = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "read/history") == 0) {
      if (iarg + 1 > narg)
        utils::missing_cmd_args(FLERR, "bond/bpm read/history", error);
      reference_flag = 1;
      ref_filename = arg[iarg + 1];
      iarg += 2;
    } else if (strcmp(arg[iarg], "write/history") == 0) {
      if (iarg + 2 > narg)
        utils::missing_cmd_args(FLERR, "bond/bpm write/history", error);
      id_fix_write_ref = utils::strdup(arg[iarg + 1]);
      write_ref_freq = utils::inumeric(FLERR, arg[iarg + 2], false, lmp);
      if (write_ref_freq <= 0)
        error->all(FLERR, "Invalid write frequency {}", write_ref_freq);
      iarg += 3;
    } else {
      leftover_iarg.push_back(iarg);
      iarg++;
    }
  }

  if (id_fix_store_local) {

    if (nvalues == 0)
      error->all(FLERR, "Storing local data requires specifying at least one value to output");
    memory->create(output_data, nvalues, "bond/bpm:output_data");

    auto *ifix = modify->get_fix_by_id(id_fix_store_local);
    if (!ifix)
      ifix = modify->add_fix(
          fmt::format("{} all STORE/LOCAL {} {}", id_fix_store_local, store_local_freq, nvalues));
    fix_store_local = dynamic_cast<FixStoreLocal *>(ifix);

    // Use property/atom to save reference positions as it can transfer to ghost atoms
    // This won't work for instances where bonds are added (e.g. fix pour) but in those cases
    // a reference state isn't well defined
    if (property_atom_flag == 1) {

      id_fix_property_atom = utils::strdup("BPM_property_atom");
      char *x_ref_id = utils::strdup("BPM_X_REF");
      char *y_ref_id = utils::strdup("BPM_Y_REF");
      char *z_ref_id = utils::strdup("BPM_Z_REF");

      ifix = modify->get_fix_by_id(id_fix_property_atom);
      if (!ifix)
        ifix = modify->add_fix(fmt::format("{} all property/atom d_{} d_{} d_{} ghost yes",
                                           id_fix_property_atom, x_ref_id, y_ref_id, z_ref_id));

      int type_flag;
      int col_flag;
      index_x_ref = atom->find_custom(x_ref_id, type_flag, col_flag);
      index_y_ref = atom->find_custom(y_ref_id, type_flag, col_flag);
      index_z_ref = atom->find_custom(z_ref_id, type_flag, col_flag);

      delete[] x_ref_id;
      delete[] y_ref_id;
      delete[] z_ref_id;

      if (ifix->restart_reset) {
        ifix->restart_reset = 0;
      } else {
        double *x_ref = atom->dvector[index_x_ref];
        double *y_ref = atom->dvector[index_y_ref];
        double *z_ref = atom->dvector[index_z_ref];

        double **x = atom->x;
        for (int i = 0; i < atom->nlocal; i++) {
          x_ref[i] = x[i][0];
          y_ref[i] = x[i][1];
          z_ref[i] = x[i][2];
        }
      }
    }
  }

  // If bonds don't break and there's no overlay, can ignore special requirements
  if (break_flag == 0 && overlay_flag == 0)
    ignore_special_flag = 1;

  // read ref file (if enabled)
  if (reference_flag) {

    if (comm->me == 0) read_reference(ref_filename);

    // broadcast data to other processors
    MPI_Bcast(&nentries, 1, MPI_INT, 0, world);
    MPI_Bcast(&nbonddata, 1, MPI_INT, 0, world);

    int me;
    MPI_Comm_rank(world, &me);
    if (me > 0) {
      if (bListdata) memory->destroy(bListdata);
      if (bHistdata) memory->destroy(bHistdata);
      memory->create(bListdata, 2 * nentries, "bond/bpm:bListdata");
      memory->create(bHistdata, nentries * (nbonddata - 2), "bond/bpm:bHistdata");
    }

    MPI_Bcast(bListdata, 2 * nentries, MPI_INT, 0, world);
    MPI_Bcast(bHistdata, nentries * (nbonddata - 2), MPI_DOUBLE, 0, world);
  }
}

/* ----------------------------------------------------------------------
   create the STORE/LOCAL fix for write/history, if requested
   must be called at the end of the settings() method of each bond style,
   after nhistory is known, so that the fix exists for a dump local command
   columns: two atom IDs followed by MAX(nhistory, nhistory_write) history values
------------------------------------------------------------------------- */

void BondBPM::create_write_reference_fix()
{
  if (!id_fix_write_ref) return;

  nvalues_ref = 2 + MAX(nhistory, nhistory_write);

  memory->destroy(output_data_ref);
  memory->create(output_data_ref, nvalues_ref, "bond/bpm:output_data_ref");

  auto *ifix = modify->get_fix_by_id(id_fix_write_ref);
  if (!ifix) {
    ifix = modify->add_fix(
        fmt::format("{} all STORE/LOCAL {} {}", id_fix_write_ref, write_ref_freq, nvalues_ref));
  } else if (strcmp(ifix->style, "STORE/LOCAL") != 0) {
    error->all(FLERR, "Incorrect fix style matched, not STORE/LOCAL: {}", ifix->style);
  }
  fix_write_ref = dynamic_cast<FixStoreLocal *>(ifix);
  if (fix_write_ref->nvalues != nvalues_ref)
    error->all(FLERR, "Fix {} for bond style {} write/history has {} columns instead of {}",
               id_fix_write_ref, force->bond_style, fix_write_ref->nvalues, nvalues_ref);
}

/* ----------------------------------------------------------------------
   used to check bond communiction cutoff - not perfect, estimates based on local-local only
------------------------------------------------------------------------- */

double BondBPM::equilibrium_distance(int /*i*/)
{
  // Ghost atoms may not yet be communicated, this may only be an estimate
  if (r0_max_estimate == 0) {
    if (!fix_bond_history->restart_reset) {
      int type, j;
      double delx, dely, delz, r;
      double **x = atom->x;
      for (int i = 0; i < atom->nlocal; i++) {
        for (int m = 0; m < atom->num_bond[i]; m++) {
          type = atom->bond_type[i][m];
          if (type == 0) continue;

          j = atom->map(atom->bond_atom[i][m]);
          if (j == -1) continue;

          delx = x[i][0] - x[j][0];
          dely = x[i][1] - x[j][1];
          delz = x[i][2] - x[j][2];
          domain->minimum_image(FLERR, delx, dely, delz);

          r = sqrt(delx * delx + dely * dely + delz * delz);
          if (r > r0_max_estimate) r0_max_estimate = r;
        }
      }
    } else {
      int type, j;
      double r;
      for (int i = 0; i < atom->nlocal; i++) {
        for (int m = 0; m < atom->num_bond[i]; m++) {
          type = atom->bond_type[i][m];
          if (type == 0) continue;

          j = atom->map(atom->bond_atom[i][m]);
          if (j == -1) continue;

          // First value must always be reference length
          r = fix_bond_history->get_atom_value(i, m, 0);
          if (r > r0_max_estimate) r0_max_estimate = r;
        }
      }
    }

    double temp;
    MPI_Allreduce(&r0_max_estimate, &temp, 1, MPI_DOUBLE, MPI_MAX, world);
    r0_max_estimate = temp;
  }

  double dist = r0_max_estimate;

  // Add stretch and remove heuristic prefactor (added in comm class)
  if (break_flag)
    dist *= max_stretch / 1.5;

  return dist;
}

/* ----------------------------------------------------------------------
   proc 0 writes to restart file
 ------------------------------------------------------------------------- */

void BondBPM::write_restart(FILE *fp)
{
  fwrite(&overlay_flag, sizeof(int), 1, fp);
  fwrite(&break_flag, sizeof(int), 1, fp);
}

/* ----------------------------------------------------------------------
    proc 0 reads from restart file, bcasts
 ------------------------------------------------------------------------- */

void BondBPM::read_restart(FILE *fp)
{
  if (comm->me == 0) {
    utils::sfread(FLERR, &overlay_flag, sizeof(int), 1, fp, nullptr, error);
    utils::sfread(FLERR, &break_flag, sizeof(int), 1, fp, nullptr, error);
  }
  MPI_Bcast(&overlay_flag, 1, MPI_INT, 0, world);
  MPI_Bcast(&break_flag, 1, MPI_INT, 0, world);
}

/* ----------------------------------------------------------------------
    read bond data from reference file
 ------------------------------------------------------------------------- */

void BondBPM::read_reference(char *file)
{

  utils::print(screen, fmt::format("Reading BPM bond reference file {}", file));

  TableFileReader reader(lmp, file, "bond/bpm");
  std::string keyword = "ENTRIES";

  // find first keyword
  char *line = nullptr;
  int got_line = 0;
  while ((line = reader.next_line())) {
    ValueTokenizer values(line);

    int nwords = utils::count_words(line);
    for (int t = 0; t < nwords; t++) {
      std::string word = values.next_string();
      if (word == keyword) {
        // matching keyword
        got_line = 1;
        break;
      }
    }
    if (got_line) break;
  }

  if (!line) error->one(FLERR, "Did not find keyword {} in reference file", keyword);

  line = reader.next_line();
  ValueTokenizer values(line);
  nentries = values.next_int();

  // Find the next line with keyword
  got_line = 0;
  while ((line = reader.next_line())) {
    ValueTokenizer values(line);

    int nwords = utils::count_words(line);
    for (int t = 0; t < nwords; t++) {
      std::string word = values.next_string();
      if (word == keyword) {
        // matching keyword
        got_line = 1;
        break;
      }
    }
    if (got_line) break;
  }

  int nwords = utils::count_words(line);
  nbonddata = nwords - 2; // number of history variables found in ref file
  if (nbonddata <= 0)
    error->one(FLERR, "Invalid number of columns {}, must be greater than 2", nwords);

  // allocate memory
  if (bListdata) memory->destroy(bListdata);
  if (bHistdata) memory->destroy(bHistdata);
  memory->create(bListdata, 2 * nentries, "bond/bpm:bListdata");
  memory->create(bHistdata, nentries * (nbonddata - 2), "bond/bpm:bHistdata");

  // Parse bond data
  for (int t = 0; t < nentries; t++) {
    line = reader.next_line();

    if (!line)
      error->one(FLERR, "Data missing when parsing file '{}' line {} of {}.", file, t + 1,
                 nentries);
    try {
      ValueTokenizer values(line);

      int ncol = utils::count_words(line);
      if (ncol != nbonddata)
        error->one(FLERR, "Data missing when parsing file '{}' line {} of {}.", file, t + 1,
                   nentries);

      bListdata[2 * t] = values.next_int();
      bListdata[2 * t + 1] = values.next_int();
      for (int d = 0; d < nbonddata - 2; d++) {
        double hvar = values.next_double();
        bHistdata[t * (nbonddata - 2) + d] = hvar;
      }

    } catch (TokenizerException &e) {
      error->one(FLERR, "Error parsing reference file '{}' line {} of {}. {}\nLine was: {}", file,
                 t + 1, nentries, e.what(), line);
    }
  }

  utils::print(screen,
               fmt::format("  Read {} history variables for {} bonds", nbonddata - 2, nentries));
}

/* ----------------------------------------------------------------------
   transfer bond history to the write/history fix
   called from post_compute() so that the bond list (or sublist if hybrid)
     and bondstore[] use the same index
------------------------------------------------------------------------- */

void BondBPM::write_reference()
{
  int i1, i2, ilow, type;
  tagint *tag = atom->tag;
  const int nlocal = atom->nlocal;
  int **bondlist = neighbor->bondlist;
  const int nbondlist = neighbor->nbondlist;
  double **bondstore = fix_bond_history->bondstore;

  fix_write_ref->clear_data();

  for (int n = 0; n < nbondlist; n++) {
    type = bondlist[n][2];
    if ((type <= 0) || !setflag[type]) continue;

    i1 = bondlist[n][0];
    i2 = bondlist[n][1];

    // with newton bond off a bond may be listed on two procs
    //  if so, only the copy with the atom with the lower ID owned is used
    if (!force->newton_bond) {
      ilow = (tag[i1] < tag[i2]) ? i1 : i2;
      if (ilow >= nlocal) continue;
    }

    output_data_ref[0] = MIN(tag[i1], tag[i2]);
    output_data_ref[1] = MAX(tag[i1], tag[i2]);
    for (int h = 0; h < nhistory; h++) output_data_ref[2 + h] = bondstore[n][h];
    for (int h = 2 + nhistory; h < nvalues_ref; h++) output_data_ref[h] = 0.0;

    fix_write_ref->add_data(output_data_ref, i1, i2);
  }
}

/* ----------------------------------------------------------------------
   delete and process a given bond
------------------------------------------------------------------------- */

void BondBPM::process_broken(int i, int j)
{
  if (!break_flag) error->one(FLERR, "BPM bond broke with break no option");

  int nlocal = atom->nlocal;
  // Only performed once per bond
  //   If newton off, bond can break on two procs so only record if proc owns lower tag
  //    (BPM bond styles should sort so i -> atom with lower tag)
  if (force->newton_bond || (i < nlocal)) {
    nbroken += 1;
    if (fix_store_local) {
      for (int n = 0; n < nvalues; n++) (this->*pack_choice[n])(n, i, j);
      fix_store_local->add_data(output_data, i, j);
    }
  }

  if (fix_update_special_bonds) {
    // If this processor owns two copies of the bond (i.e. if the domain is periodic and 1 proc thick),
    //   skip instance where larger tag (j) owned
    int check = 1;
    if (i >= nlocal) {
      int imap = atom->map(atom->tag[i]);
      if (imap < nlocal) check = 0;
    }
    if (check) fix_update_special_bonds->add_broken_bond(i, j);
  }

  // Manually search and remove from atom arrays
  // need to remove in case special bonds arrays rebuilt

  int m, n;
  tagint *tag = atom->tag;
  tagint **bond_atom = atom->bond_atom;
  int **bond_type = atom->bond_type;
  int *num_bond = atom->num_bond;

  // If there's a PBC with 1 processor across, could break bond with ghost but both atoms owned
  //   If so, find index of target to delete

  int id = i;
  int jd = j;
  if (i >= nlocal)
    id = atom->map(tag[i]);
  if (j >= nlocal)
    jd = atom->map(tag[j]);

  if (id != -1) {
    for (m = 0; m < num_bond[id]; m++) {
      if (bond_atom[id][m] == tag[j] && setflag[bond_type[id][m]]) {
        n = num_bond[id];
        bond_type[id][m] = bond_type[id][n - 1];
        bond_atom[id][m] = bond_atom[id][n - 1];
        for (auto &ihistory : histories) {
          auto *fix_bond_history2 = dynamic_cast<FixBondHistory *>(ihistory);
          fix_bond_history2->shift_history(id, m, n - 1);
          fix_bond_history2->delete_history(id, n - 1);
        }
        num_bond[id]--;
        break;
      }
    }
  }

  if (jd != -1) {
    for (m = 0; m < num_bond[jd]; m++) {
      if (bond_atom[jd][m] == tag[i] && setflag[bond_type[jd][m]]) {
        n = num_bond[jd];
        bond_type[jd][m] = bond_type[jd][n - 1];
        bond_atom[jd][m] = bond_atom[jd][n - 1];
        for (auto &ihistory : histories) {
          auto *fix_bond_history2 = dynamic_cast<FixBondHistory *>(ihistory);
          fix_bond_history2->shift_history(jd, m, n - 1);
          fix_bond_history2->delete_history(jd, n - 1);
        }
        num_bond[jd]--;
        break;
      }
    }
  }
}

/* ----------------------------------------------------------------------
   copy bondstore array data into atom arrays for a new bond
------------------------------------------------------------------------- */

void BondBPM::process_new(int n, int i, int j)
{
  int m, a;
  tagint *tag = atom->tag;
  int *num_bond = atom->num_bond;
  tagint **bond_atom = atom->bond_atom;
  double **bondstore = fix_bond_history->bondstore;

  if (i < atom->nlocal)
    for (m = 0; m < num_bond[i]; m++)
      if (bond_atom[i][m] == tag[j])
        for (a = 0; a < nhistory; a++)
          fix_bond_history->update_atom_value(i, m, a, bondstore[n][a]);

  if (j < atom->nlocal)
    for (m = 0; m < num_bond[j]; m++)
      if (bond_atom[j][m] == tag[i])
        for (a = 0; a < nhistory; a++)
          fix_bond_history->update_atom_value(j, m, a, bondstore[n][a]);
}

/* ----------------------------------------------------------------------
   standard processes performed prior to substyle's compute method
------------------------------------------------------------------------- */

void BondBPM::pre_compute()
{
  if (!fix_bond_history->stored_flag) {
    fix_bond_history->stored_flag = true;

    // Calculate substyle-specific bond history data and save to atom arrays
    // always needed: store_data() may also set other per-atom data (e.g. bpm/peri)
    store_data();

    // Rebuild bondstore array
    fix_bond_history->post_neighbor();
  }

  // Override bond history (also from a restart) with data from file, done once
  if (reference_flag && !restore_flag) {
    restore_flag = 1;
    restore_data();

    // Rebuild bondstore array
    fix_bond_history->post_neighbor();
  }

  if (hybrid_flag) fix_bond_history->compress_history();

  nbroken = 0;
}

/* ----------------------------------------------------------------------
   standard processes performed after substyle's compute method
------------------------------------------------------------------------- */

void BondBPM::post_compute()
{
  // output history after this step's update, before uncompress_history()
  if (fix_write_ref && (update->ntimestep % write_ref_freq == 0)) write_reference();

  if (hybrid_flag) fix_bond_history->uncompress_history();

  int nbroken_total;
  MPI_Allreduce(&nbroken, &nbroken_total, 1, MPI_INT,MPI_SUM, world);
  atom->nbonds -= nbroken_total;
}

/* ----------------------------------------------------------------------
  Restores bond data from a reference file
------------------------------------------------------------------------- */

void BondBPM::restore_data()
{
  int i, j, n, m, type;
  double hvar;
  int tagi, tagj, itag, jtag;
  int **bond_type = atom->bond_type;
  long int natoms = atom->natoms;
  long int key, searchkey;

  double **bondstore = fix_bond_history->bondstore;

  // error checks
  // the file may have more values than used, e.g. for bpm/peri (see nhistory_write)
  if ((nbonddata - 2) != MAX(nhistory, nhistory_write))
    error->one(FLERR, "Incorrect number of history variables for {} expected {}",
               force->bond_style, MAX(nhistory, nhistory_write));
  if (nentries != atom->nbonds)
    error->one(FLERR, "Incorrect number of bond entries in reference file {} expected {}",
               ref_filename, atom->nbonds);

  // Need to store location of bond data in hash table for fast retrieval when restoring
  std::map<long int,long int> hashmap;

  for (int t = 0; t < nentries; t++) {
    itag = bListdata[2 * t];
    jtag = bListdata[2 * t + 1];

    // Skip storing a key if atoms not owned
    if (atom->map(itag) == -1 && atom->map(jtag) == -1)
      continue;

    key = std::min(itag, jtag) * natoms + std::max(itag, jtag);
    hashmap[key] = t;
  }

  // restore data to bondstore and atom arrays
  for (i = 0; i < atom->nlocal; i++) {
    for (m = 0; m < atom->num_bond[i]; m++) {
      type = bond_type[i][m];

      // Skip if bond was turned off
      if (type < 0) continue;

      // map to find index n
      j = atom->map(atom->bond_atom[i][m]);
      if (j == -1) error->one(FLERR, "Atom missing in BPM bond");

      tagi = atom->tag[i];
      tagj = atom->tag[j];

      searchkey = std::min(tagi, tagj) * natoms + std::max(tagi, tagj);
      if (hashmap.find(searchkey) != hashmap.end()) {
        n = hashmap[searchkey];
      } else {
        error->one(FLERR, "Cannot find data for bond between atoms {} and {}", tagi, tagj);
      }

      // restore history
      for (int h = 0; h < nhistory; h++) {
        hvar = bHistdata[n * (nbonddata - 2) + h];
        fix_bond_history->update_atom_value(i, m, h, hvar);
        bondstore[m][h] = hvar;
      }
    }
  }

  if (comm->me == 0)
    utils::print(screen, "All reference file bond info was assigned\n");
}

/* ----------------------------------------------------------------------
   one method for every keyword bond bpm can output
   the atom property is packed into array or vector
------------------------------------------------------------------------- */

void BondBPM::pack_id1(int n, int i, int /*j*/)
{
  tagint *tag = atom->tag;
  output_data[n] = tag[i];
}

/* ---------------------------------------------------------------------- */

void BondBPM::pack_id2(int n, int /*i*/, int j)
{
  tagint *tag = atom->tag;
  output_data[n] = tag[j];
}

/* ---------------------------------------------------------------------- */

void BondBPM::pack_time(int n, int /*i*/, int /*j*/)
{
  bigint time = update->ntimestep;
  output_data[n] = time;
}

/* ---------------------------------------------------------------------- */

void BondBPM::pack_x(int n, int i, int j)
{
  double **x = atom->x;
  output_data[n] = (x[i][0] + x[j][0]) * 0.5;
}

/* ---------------------------------------------------------------------- */

void BondBPM::pack_y(int n, int i, int j)
{
  double **x = atom->x;
  output_data[n] = (x[i][1] + x[j][1]) * 0.5;
}

/* ---------------------------------------------------------------------- */

void BondBPM::pack_z(int n, int i, int j)
{
  double **x = atom->x;
  output_data[n] = (x[i][2] + x[j][2]) * 0.5;
}

/* ---------------------------------------------------------------------- */

void BondBPM::pack_x_ref(int n, int i, int j)
{
  double *x = atom->dvector[index_x_ref];
  output_data[n] = (x[i] + x[j]) * 0.5;
}

/* ---------------------------------------------------------------------- */

void BondBPM::pack_y_ref(int n, int i, int j)
{
  double *y = atom->dvector[index_y_ref];
  output_data[n] = (y[i] + y[j]) * 0.5;
}

/* ---------------------------------------------------------------------- */

void BondBPM::pack_z_ref(int n, int i, int j)
{
  double *z = atom->dvector[index_z_ref];
  output_data[n] = (z[i] + z[j]) * 0.5;
}
