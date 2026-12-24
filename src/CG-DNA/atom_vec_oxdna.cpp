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

#include "atom_vec_oxdna.h"
#include "constants_oxdna.h"

#include "atom.h"
#include "error.h"
#include "force.h"

using namespace LAMMPS_NS;

/* ---------------------------------------------------------------------- */
AtomVecOxdna::AtomVecOxdna(LAMMPS *lmp) : AtomVec(lmp)
{
  // bond topology, molecule IDs, and orientations are provided by
  // the bond and ellipsoid sub-styles of the required hybrid atom style

  mass_type = PER_TYPE;

  // strings with peratom variables to include in each AtomVec method
  // strings cannot contain fields in corresponding AtomVec default strings
  // order of fields in a string does not matter
  // except: fields_data_atom & fields_data_vel must match data file

  fields_grow = {"id3p", "id5p", "qeff"};
  fields_copy = {"id3p", "id5p", "qeff"};
  fields_border = {"id3p", "id5p", "qeff"};
  fields_border_vel = {"id3p", "id5p", "qeff"};
  fields_exchange = {"id3p", "id5p", "qeff"};
  fields_restart = {"id3p", "id5p", "qeff"};
  fields_data_atom = {"id", "type", "x"};
  fields_data_vel = {"id", "v"};

  setup_fields();

  if (!force->newton_bond)
    error->warning(FLERR, "Write_data command requires newton on to preserve 3'->5' bond polarity");

  // initialize oxDNA units
  ConstantsOxdna constants(lmp);
}

/* ---------------------------------------------------------------------- */

void AtomVecOxdna::init()
{
  AtomVec::init();

  if (!atom->num_bond || !atom->ellipsoid)
    error->all(FLERR, Error::NOLASTLINE,
               "Atom style oxdna must be used in atom style hybrid together with a style "
               "providing bonds and with style ellipsoid");
}

/* ----------------------------------------------------------------------
   set local copies of all grow ptrs used by this class, except defaults
   needed in replicate when 2 atom classes exist and it calls pack_restart()
------------------------------------------------------------------------- */

void AtomVecOxdna::grow_pointers()
{
  id3p = atom->id3p;
  id5p = atom->id5p;
  qeff = atom->qeff;
}

/* ----------------------------------------------------------------------
   initialize atom quantity 5' partner
------------------------------------------------------------------------- */

void AtomVecOxdna::data_atom_post(int ilocal)
{
  tagint *id3p = atom->id3p;
  tagint *id5p = atom->id5p;
  double *qeff = atom->qeff;
  id3p[ilocal] = -1;
  id5p[ilocal] = -1;
  qeff[ilocal] = -1;
}

/* ----------------------------------------------------------------------
   process bond information as per data file
   store 5' partner to inform 3'->5' bond directionality
------------------------------------------------------------------------- */

void AtomVecOxdna::data_bonds_post(int /*m*/, int /*num_bond*/, tagint atom1, tagint atom2,
                                   tagint /*id_offset*/)
{
  int n;
  tagint *id3p = atom->id3p;
  tagint *id5p = atom->id5p;

  // atom1 and atom2 already include the ID offset of read_data add

  if ((n = atom->map(atom1)) >= 0) { id5p[n] = atom2; }
  if ((n = atom->map(atom2)) >= 0) { id3p[n] = atom1; }
}
