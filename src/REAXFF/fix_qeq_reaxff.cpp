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

/* ----------------------------------------------------------------------
   Contributing author: Hasan Metin Aktulga, Purdue University
   (now at Lawrence Berkeley National Laboratory, hmaktulga@lbl.gov)

     Hybrid and sub-group capabilities: Ray Shan (Sandia)

     QTPIE (fix qtpie/reaxff):
       Efstratios M Kritikos, California Institute of Technology
       (Implemented original version in LAMMMPS Aug 2019)
       Navraj S Lalli, Imperial College London (navrajsinghlalli@gmail.com)
       (Reimplemented QTPIE as a new fix in LAMMPS Aug 2024 and extended functionality)
     QEq with relative electric potentials (fix qeq/rel/reaxff):
       Navraj S Lalli, Imperial College London (navrajsinghlalli@gmail.com)
------------------------------------------------------------------------- */

#include "fix_qeq_reaxff.h"

#include "atom.h"
#include "citeme.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "fix_efield.h"
#include "force.h"
#include "group.h"
#include "memory.h"
#include "modify.h"
#include "neigh_list.h"
#include "neigh_request.h"
#include "neighbor.h"
#include "pair.h"
#include "region.h"
#include "respa.h"
#include "text_file_reader.h"
#include "update.h"

#include "pair_reaxff.h"
#include "reaxff_api.h"

#include <cmath>
#include <cstring>
#include <exception>

using namespace LAMMPS_NS;
using namespace FixConst;

static constexpr double EV_TO_KCAL_PER_MOL = 14.4;
static constexpr double SMALL = 1.0e-14;
static constexpr double QSUMSMALL = 0.00001;
static constexpr double ANGSTROM_TO_BOHRRADIUS_SQ = 3.571064831;

static const char cite_fix_qeq_reaxff[] =
  "fix qeq/reaxff command: https://doi.org/10.1016/j.parco.2011.08.005\n\n"
  "@Article{Aktulga12,\n"
  " author = {H. M. Aktulga and J. C. Fogarty and S. A. Pandit and A. Y. Grama},\n"
  " title = {Parallel Reactive Molecular Dynamics: {N}umerical Methods and Algorithmic Techniques},\n"
  " journal = {Parallel Computing},\n"
  " year =    2012,\n"
  " volume =  38,\n"
  " pages =   {245--259}\n"
  "}\n\n";

static const char cite_fix_qtpie_reaxff[] =
  "fix qtpie/reaxff command: \n\n"
  "@Article{Kritikos20,\n"
  " author = {E. Kritikos and A. Giusti},\n"
  " title = {Reactive Molecular Dynamics Investigation of Toluene Oxidation under Electrostatic Fields: Effect of the Modeling of Local Charge Distribution},\n"
  " journal = {The Journal of Physical Chemistry A},\n"
  " volume = {124},\n"
  " number = {51},\n"
  " pages = {10705--10716},\n"
  " year = {2020},\n"
  " publisher = {ACS Publications}\n"
  "}\n\n";

/* ---------------------------------------------------------------------- */

FixQEqReaxFF::FixQEqReaxFF(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), matvecs(0), list(nullptr), list_olap(nullptr), efield(nullptr), ilist(nullptr),
    numneigh(nullptr), firstneigh(nullptr), chi(nullptr), eta(nullptr), gamma(nullptr),
    chi_eff(nullptr), pertype_option(nullptr), gauss_file(nullptr), gauss_exp(nullptr),
    prefactor(nullptr), expfactor(nullptr)
{
  scalar_flag = 1;
  extscalar = 0;
  imax = 200;
  maxwarn = 1;
  cg_resid = xl_resid = 0.0;
  scale = 1.0;
  dist_cutoff_sq = 0.0;

  // the fix style selects how the electronegativities are determined.  the
  // QTPIE and QEQREL modes need a file with gaussian orbital exponents and
  // provide the effective electronegativities as a per-atom vector

  if (utils::strmatch(style, "^qtpie/reax"))
    chi_mode = QTPIE;
  else if (utils::strmatch(style, "^qeq/rel/reax"))
    chi_mode = QEQREL;
  else
    chi_mode = QEQ;
  const int nfixed = (chi_mode == QEQ) ? 8 : 9;

  if (narg < nfixed) utils::missing_cmd_args(FLERR, std::string("fix ") + style, error);

  // charges are also accessed in post_constructor(), so check here and not only in init()

  if (!atom->q) error->all(FLERR, "Fix {} requires atom attribute q", style);

  nevery = utils::inumeric(FLERR,arg[3],false,lmp);
  if (nevery <= 0) error->all(FLERR, 3, "Illegal fix {} command", style);

  swa = utils::numeric(FLERR,arg[4],false,lmp);
  swb = utils::numeric(FLERR,arg[5],false,lmp);
  tolerance = utils::numeric(FLERR,arg[6],false,lmp);
  pertype_option = utils::strdup(arg[7]);

  if (chi_mode != QEQ) {
    gauss_file = utils::strdup(arg[8]);
    peratom_flag = 1;
    size_peratom_cols = 0;
  }

  // dual CG support only available for OPENMP variant
  // check for compatibility is in Fix::post_constructor()

  dual_enabled = dual_supported = 0;
  matvecs_s = matvecs_t = 0;

  // matrix-free support only available for Kokkos backend
  matrix_free = 0; // default to false

  int iarg = nfixed;
  int xl_keyword = 0;
  while (iarg < narg) {
    int n = 0;
    if (strcmp(arg[iarg],"dual") == 0) dual_enabled = 1;
    else if (strcmp(arg[iarg],"xlmd") == 0) {
      if (iarg+1 > narg-1)
        utils::missing_cmd_args(FLERR, std::string("fix ") + style + " xlmd", error);
      xl.flag = utils::logical(FLERR,arg[iarg+1],false,lmp);
      iarg++;
    } else if ((n = xl.parse_keyword(lmp, style, narg, arg, iarg)) > 0) {
      xl_keyword = 1;
      iarg += n-1;
    }
    else if (strcmp(arg[iarg],"nowarn") == 0) maxwarn = 0;
    else if (strcmp(arg[iarg],"matfree") == 0) matrix_free = 1;
    else if (strcmp(arg[iarg],"maxiter") == 0) {
      if (iarg+1 > narg-1)
        error->all(FLERR, iarg, "Illegal fix {} command", style);
      imax = utils::inumeric(FLERR,arg[iarg+1],false,lmp);
      iarg++;
    } else if ((chi_mode != QEQ) && (strcmp(arg[iarg],"scale") == 0)) {
      if (iarg+1 > narg-1)
        error->all(FLERR, iarg, "Illegal fix {} command", style);
      scale = utils::numeric(FLERR,arg[iarg+1],false,lmp);
      iarg++;
    } else error->all(FLERR, iarg, "Illegal fix {} command", style);
    iarg++;
  }
  shld = nullptr;

  // extended-Lagrangian propagation of the fictitious charges

  if (xl_keyword && !xl.flag)
    error->all(FLERR, "Fix {} keywords xlcg, xldamp, and xlkappa require xlmd yes", style);
  if (xl.flag) xl.finalize(lmp, style, nevery);
  xl_active = 0;
  xls_hist = xlt_hist = nullptr;

  nn = n_cap = 0;
  nmax = 0;
  m_fill = m_cap = 0;
  pack_flag = 0;
  s = nullptr;
  t = nullptr;
  nprev = 4;
  maxexchange = 2*nprev + 2*xl.nhist;

  // initialize the per-atom history of atoms created during a run
  create_attribute = 1;

  Hdia_inv = nullptr;
  b_s = nullptr;
  chi_field = nullptr;
  b_t = nullptr;
  b_prc = nullptr;
  b_prm = nullptr;

  // CG

  p = nullptr;
  q = nullptr;
  r = nullptr;
  d = nullptr;

  // H matrix

  H.firstnbr = nullptr;
  H.numnbrs = nullptr;
  H.jlist = nullptr;
  H.val = nullptr;

  // dual CG support
  // Update comm sizes for this fix

  if (dual_enabled) comm_forward = comm_reverse = 2;
  else comm_forward = comm_reverse = 1;

  // perform initial allocation of atom-based arrays
  // register with Atom class

  reaxff = nullptr;
  reaxflag = 0;
  nlevels_respa = 1;

  s_hist = t_hist = nullptr;
  ilist = jlist = numneigh = nullptr;
  firstneigh = nullptr;
  H.n = H.m = 0;
  H.firstnbr = H.numnbrs = H.jlist = nullptr;
  H.val = nullptr;
  atom->add_callback(this, Atom::GROW);
}

/* ---------------------------------------------------------------------- */

FixQEqReaxFF::~FixQEqReaxFF()
{
  if (copymode) return;

  delete[] pertype_option;
  delete[] gauss_file;

  // unregister callbacks to this fix from Atom class

  atom->delete_callback(this, Atom::GROW);

  memory->destroy(s_hist);
  memory->destroy(t_hist);
  memory->destroy(xls_hist);
  memory->destroy(xlt_hist);

  FixQEqReaxFF::deallocate_storage();
  FixQEqReaxFF::deallocate_matrix();

  memory->destroy(shld);
  memory->destroy(gauss_exp);
  memory->destroy(prefactor);
  memory->destroy(expfactor);

  if (!reaxflag) {
    memory->destroy(chi);
    memory->destroy(eta);
    memory->destroy(gamma);
  }
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::post_constructor()
{
  if (lmp->citeme) {
    if (chi_mode == QEQ) lmp->citeme->add(cite_fix_qeq_reaxff);
    else if (chi_mode == QTPIE) lmp->citeme->add(cite_fix_qtpie_reaxff);
  }

  grow_arrays(atom->nmax);
  for (int i = 0; i < atom->nmax; i++)
    for (int j = 0; j < nprev; ++j)
      s_hist[i][j] = t_hist[i][j] = 0;

  // the XL history is filled with converged solutions during the warm-up,
  // so the initial values only need to be defined

  if (xl.flag) {
    for (int i = 0; i < atom->nmax; i++) {
      xl.fill(xls_hist[i], atom->q[i]);
      xl.fill(xlt_hist[i], 0.0);
    }
  }

  if (chi_mode != QEQ) read_gauss_file();
  pertype_parameters(pertype_option);
  if (dual_enabled && !dual_supported)
    error->all(FLERR, Error::NOLASTLINE, "Dual keyword only supported with fix qeq/reaxff/omp");
  if (matrix_free && !kokkosable && (comm->me == 0))
    error->warning(FLERR, "Keyword matfree is only supported by fix qeq/reaxff/kk and is ignored");
}

/* ---------------------------------------------------------------------- */

int FixQEqReaxFF::setmask()
{
  int mask = 0;
  mask |= PRE_FORCE;
  mask |= PRE_FORCE_RESPA;
  mask |= MIN_PRE_FORCE;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::pertype_parameters(char *arg)
{
  const int nlocal = atom->nlocal;
  const int *mask = atom->mask;
  const int *type = atom->type;

  if (utils::strmatch(arg,"^reaxff")) {
    reaxflag = 1;
    Pair *pair = force->pair_match("^reaxff",0);
    if (!pair) error->all(FLERR, Error::NOLASTLINE, "No reaxff pair style for fix {}", style);

    int tmp, tmp_all;
    chi = (double *) pair->extract("chi",tmp);
    eta = (double *) pair->extract("eta",tmp);
    gamma = (double *) pair->extract("gamma",tmp);
    if ((chi == nullptr) || (eta == nullptr) || (gamma == nullptr))
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix {} could not extract all QEq parameters from pair reaxff", style);
    tmp = tmp_all = 0;
    for (int i = 0; i < nlocal; ++i) {
      if (mask[i] & groupbit) {
        if ((chi[type[i]] == 0.0) && (eta[type[i]] == 0.0) && (gamma[type[i]] == 0.0))
          tmp = type[i];
      }
    }
    MPI_Allreduce(&tmp, &tmp_all, 1, MPI_INT, MPI_MAX, world);
    if (tmp_all)
      error->all(FLERR, Error::NOLASTLINE, "No QEq parameters for atom type {} provided by pair reaxff", tmp_all);
    return;
  } else if (utils::strmatch(arg,"^reax/c")) {
    error->all(FLERR, Error::NOLASTLINE, "Fix {} keyword 'reax/c' is obsolete; please use 'reaxff'",
               style);
  } else {
    if (comm->me == 0) { // file is only read on MPI rank 0
      if (!platform::file_is_readable(arg))
        error->one(FLERR, Error::NOLASTLINE, "Fix {} parameter file {} is not readable", style,
                   arg);
    }
  }

  reaxflag = 0;

  const int ntypes = atom->ntypes;
  memory->create(chi,ntypes+1,"qeq/reaxff:chi");
  memory->create(eta,ntypes+1,"qeq/reaxff:eta");
  memory->create(gamma,ntypes+1,"qeq/reaxff:gamma");

  if (comm->me == 0) {
    chi[0] = eta[0] = gamma[0] = 0.0;
    try {
      TextFileReader reader(arg, fmt::format("{} parameter", style));
      reader.ignore_comments = false;
      for (int i = 1; i <= ntypes; i++) {
        const char *line = reader.next_line();
        if (!line)
          throw TokenizerException(fmt::format("Fix {}: Invalid param file format", style), "");
        ValueTokenizer values(line);

        if (values.count() != 4)
          throw TokenizerException(fmt::format("Fix {}: Incorrect format of param file", style), "");

        int itype = values.next_int();
        if ((itype < 1) || (itype > ntypes))
          throw TokenizerException(fmt::format("Fix {}: invalid atom type in param file", style),
                                   std::to_string(itype));

        chi[itype] = values.next_double();
        eta[itype] = values.next_double();
        gamma[itype] = values.next_double();
      }
    } catch (std::exception &e) {
      error->one(FLERR, Error::NOLASTLINE, e.what());
    }
  }

  MPI_Bcast(chi,ntypes+1,MPI_DOUBLE,0,world);
  MPI_Bcast(eta,ntypes+1,MPI_DOUBLE,0,world);
  MPI_Bcast(gamma,ntypes+1,MPI_DOUBLE,0,world);
}

/* ----------------------------------------------------------------------
   read the gaussian orbital exponents for the QTPIE and QEQREL modes
------------------------------------------------------------------------- */

void FixQEqReaxFF::read_gauss_file()
{
  const int ntypes = atom->ntypes;

  memory->create(gauss_exp,ntypes+1,"qeq/reaxff:gauss_exp");
  if (comm->me == 0) {
    gauss_exp[0] = 0.0;
    try {
      FILE *fp = utils::open_potential(gauss_file, lmp, nullptr);
      if (!fp)
        throw TokenizerException(fmt::format("Fix {}: could not open gauss file", style),
                                 gauss_file);
      TextFileReader reader(fp, fmt::format("{} gaussian exponents", style));
      reader.ignore_comments = true;
      for (int i = 1; i <= ntypes; i++) {
        const char *line = reader.next_line();
        if (!line)
          throw TokenizerException(
              fmt::format("Fix {}: Incorrect number of atom types in gauss file", style), "");
        ValueTokenizer values(line);

        if (values.count() != 2)
          throw TokenizerException(
              fmt::format("Fix {}: Incorrect number of values per line in gauss file", style),
              std::to_string(values.count()));

        int itype = values.next_int();
        if ((itype < 1) || (itype > ntypes))
          throw TokenizerException(fmt::format("Fix {}: Invalid atom type in gauss file", style),
                                   std::to_string(itype));

        double exp = values.next_double();
        if (exp < 0)
          throw TokenizerException(
              fmt::format("Fix {}: Invalid orbital exponent in gauss file", style),
              std::to_string(exp));
        gauss_exp[itype] = exp * ANGSTROM_TO_BOHRRADIUS_SQ;
      }
      fclose(fp);
    } catch (std::exception &e) {
      error->one(FLERR, Error::NOLASTLINE, e.what());
    }
  }

  MPI_Bcast(gauss_exp,ntypes+1,MPI_DOUBLE,0,world);

  // calculate a cutoff distance to neglect overlap integrals in calc_chi_eff()
  // when less than pow(10, -olap_cut)

  double exp_min = gauss_exp[1];
  for (int i = 2; i <= ntypes; i++)
    if (gauss_exp[i] < exp_min) exp_min = gauss_exp[i];
  const int olap_cut = 10;
  dist_cutoff_sq = 2 * olap_cut * log(10.0) / exp_min;
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::allocate_storage()
{
  nmax = atom->nmax;

  memory->create(s,nmax,"qeq:s");
  memory->create(t,nmax,"qeq:t");

  memory->create(Hdia_inv,nmax,"qeq:Hdia_inv");
  memory->create(b_s,nmax,"qeq:b_s");
  memory->create(chi_field,nmax,"qeq:chi_field");
  if (chi_mode != QEQ) {
    memory->create(chi_eff,nmax,"qeq:chi_eff");
    vector_atom = chi_eff;
  }
  memory->create(b_t,nmax,"qeq:b_t");
  memory->create(b_prc,nmax,"qeq:b_prc");
  memory->create(b_prm,nmax,"qeq:b_prm");

  // dual CG support
  int size = nmax;
  if (dual_enabled) size*= 2;

  memory->create(p,size,"qeq:p");
  memory->create(q,size,"qeq:q");
  memory->create(r,size,"qeq:r");
  memory->create(d,size,"qeq:d");
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::deallocate_storage()
{
  memory->destroy(s);
  memory->destroy(t);

  memory->destroy(Hdia_inv);
  memory->destroy(b_s);
  memory->destroy(b_t);
  memory->destroy(b_prc);
  memory->destroy(b_prm);
  memory->destroy(chi_field);
  memory->destroy(chi_eff);

  memory->destroy(p);
  memory->destroy(q);
  memory->destroy(r);
  memory->destroy(d);
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::reallocate_storage()
{
  deallocate_storage();
  allocate_storage();
  init_storage();
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::allocate_matrix()
{
  int i,ii;
  bigint m;

  int mincap;
  double safezone;

  if (reaxflag && reaxff) {
    mincap = reaxff->api->system->mincap;
    safezone = reaxff->api->system->safezone;
  } else {
    mincap = REAX_MIN_CAP;
    safezone = REAX_SAFE_ZONE;
  }

  n_cap = MAX((int)(atom->nlocal * safezone), mincap);

  // determine the total space for the H matrix

  m = 0;
  for (ii = 0; ii < nn; ii++) {
    i = ilist[ii];
    m += numneigh[i];
  }
  auto m_cap_big = (bigint)MAX(m * safezone, mincap * REAX_MIN_NBRS);
  if (m_cap_big > MAXSMALLINT)
    error->one(FLERR, Error::NOLASTLINE, "Too many neighbors in fix {}",style);
  m_cap = m_cap_big;

  H.n = n_cap;
  H.m = m_cap;
  memory->create(H.firstnbr,n_cap,"qeq:H.firstnbr");
  memory->create(H.numnbrs,n_cap,"qeq:H.numnbrs");
  memory->create(H.jlist,m_cap,"qeq:H.jlist");
  memory->create(H.val,m_cap,"qeq:H.val");
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::deallocate_matrix()
{
  memory->destroy(H.firstnbr);
  memory->destroy(H.numnbrs);
  memory->destroy(H.jlist);
  memory->destroy(H.val);
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::reallocate_matrix()
{
  deallocate_matrix();
  allocate_matrix();
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::init()
{
  if (!atom->q_flag)
    error->all(FLERR, Error::NOLASTLINE, "Fix {} requires atom attribute q", style);

  if (group->count(igroup) == 0)
    error->all(FLERR, Error::NOLASTLINE, "Fix {} group has no atoms", style);

  // look up pair reaxff and its parameters here and not in the constructor,
  // since the pair style may have been redefined in the meantime

  if (reaxflag) pertype_parameters(pertype_option);

  // this fix borrows the neighbor list of pair reaxff when it can, to avoid
  // building a second one.  The KOKKOS version of pair reaxff builds its list
  // on the device, where the plain ilist, numneigh and firstneigh are not
  // filled in, so use the list this fix requests for itself instead.

  reaxff = dynamic_cast<PairReaxFF *>(force->pair_match("^reaxff",0));
  if (reaxff && reaxff->kokkosable) reaxff = nullptr;

  // compute net charge and print warning if too large

  double qsum_local = 0.0, qsum = 0.0;
  for (int i = 0; i < atom->nlocal; i++) {
    if (atom->mask[i] & groupbit)
      qsum_local += atom->q[i];
  }
  MPI_Allreduce(&qsum_local,&qsum,1,MPI_DOUBLE,MPI_SUM,world);

  if ((comm->me == 0) && (fabs(qsum) > QSUMSMALL))
    error->warning(FLERR, "Fix {} group is not charge neutral, net charge = {:.8}" + utils::errorurl(29), style, qsum);

  // get pointer to fix efield if present. there may be at most one instance of fix efield in use.

  efield = nullptr;
  auto fixes = modify->get_fix_by_style("^efield");
  if (fixes.size() == 1) efield = dynamic_cast<FixEfield *>(fixes.front());
  else if (fixes.size() > 1)
    error->all(FLERR, Error::NOLASTLINE, "There may be only one fix efield instance used with fix {}", style);

  // ensure that fix efield is properly initialized before accessing its data and check some settings
  if (efield) {
    efield->init();
    if (strcmp(update->unit_style,"real") != 0)
      error->all(FLERR, Error::NOLASTLINE, "Must use unit_style real with fix {} and external fields", style);

    if (efield->varflag == FixEfield::ATOM && efield->pstyle != FixEfield::ATOM)
      error->all(FLERR, Error::NOLASTLINE, "Atom-style external electric field requires atom-style "
                 "potential variable when used with fix {}", style);

    if (chi_mode == QEQ) {
      if (((efield->xstyle != FixEfield::CONSTANT) && domain->xperiodic) ||
           ((efield->ystyle != FixEfield::CONSTANT) && domain->yperiodic) ||
           ((efield->zstyle != FixEfield::CONSTANT) && domain->zperiodic))
        error->all(FLERR, Error::NOLASTLINE, "Must not have electric field component in direction of periodic "
                         "boundary when using charge equilibration with ReaxFF.");
      if (((fabs(efield->ex) > SMALL) && domain->xperiodic) ||
           ((fabs(efield->ey) > SMALL) && domain->yperiodic) ||
           ((fabs(efield->ez) > SMALL) && domain->zperiodic))
        error->all(FLERR, Error::NOLASTLINE, "Must not have electric field component in direction of periodic "
                         "boundary when using charge equilibration with ReaxFF.");
    } else {

      // the effective electronegativities need the electric potential of all atoms

      if (efield->groupbit != 1)
        error->all(FLERR, Error::NOLASTLINE, "Must use group id all for fix efield when using fix {}", style);
      if (efield->region)
        error->all(FLERR, Error::NOLASTLINE, "Keyword region not supported for fix efield when using fix {}", style);
    }
  } else if ((chi_mode == QEQREL) && (comm->me == 0)) {
    error->warning(FLERR, "Use fix qeq/reaxff instead of fix {} when not using fix efield\n", style);
  }

  // we need a half neighbor list w/ Newton off
  // built whenever re-neighboring occurs

  neighbor->add_request(this, NeighConst::REQ_NEWTON_OFF);

  // the effective electronegativities need a full neighbor list of all atoms
  // with non-negligible overlap integrals.  check that the ghost atoms cover
  // that distance including the neighbor list skin, so the generic error
  // about the neighbor list cutoff is avoided

  if (chi_mode != QEQ) {
    const double cut_olap = sqrt(dist_cutoff_sq);
    double cutghost = comm->cutghostuser;
    if (force->pair) cutghost = MAX(cutghost, force->pair->cutforce + neighbor->skin);
    if (cutghost < cut_olap + neighbor->skin)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix {} needs a communication cutoff of at least {:.8} for the overlap "
                 "integrals, but it is {:.8}.  Increase it with comm_modify cutoff", style,
                 cut_olap + neighbor->skin, cutghost);
    auto *req = neighbor->add_request(this, NeighConst::REQ_FULL);
    req->set_id(1);
    req->set_cutoff_fixed(cut_olap);
  }

  init_shielding();
  init_taper();
  if (chi_mode != QEQ) init_olap();

  if (utils::strmatch(update->integrate_style,"^respa"))
    nlevels_respa = (dynamic_cast<Respa *>(update->integrate))->nlevels;
}

/* ---------------------------------------------------------------------- */

double FixQEqReaxFF::compute_scalar()
{
  return matvecs/2.0;
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::init_list(int id, NeighList *ptr)
{
  if (id == 1) list_olap = ptr;
  else list = ptr;
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::init_shielding()
{
  int i,j;
  int ntypes;

  ntypes = atom->ntypes;
  if (shld == nullptr)
    memory->create(shld,ntypes+1,ntypes+1,"qeq:shielding");

  for (i = 1; i <= ntypes; ++i)
    for (j = 1; j <= ntypes; ++j)
      shld[i][j] = pow(gamma[i] * gamma[j], -1.5);
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::init_taper()
{
  double d7, swa2, swa3, swb2, swb3;

  if (fabs(swa) > 0.01 && comm->me == 0)
    error->warning(FLERR,"Fix {} has non-zero lower Taper radius cutoff", style);
  if (swb < 0)
    error->all(FLERR, Error::NOLASTLINE, "Fix {} has negative upper Taper radius cutoff", style);
  else if (swb < 5 && comm->me == 0)
    error->warning(FLERR,"Fix {} has very low Taper radius cutoff", style);

  d7 = pow(swb - swa, 7);
  swa2 = SQR(swa);
  swa3 = CUBE(swa);
  swb2 = SQR(swb);
  swb3 = CUBE(swb);

  Tap[7] =  20.0 / d7;
  Tap[6] = -70.0 * (swa + swb) / d7;
  Tap[5] =  84.0 * (swa2 + 3.0*swa*swb + swb2) / d7;
  Tap[4] = -35.0 * (swa3 + 9.0*swa2*swb + 9.0*swa*swb2 + swb3) / d7;
  Tap[3] = 140.0 * (swa3*swb + 3.0*swa2*swb2 + swa*swb3) / d7;
  Tap[2] =-210.0 * (swa3*swb2 + swa2*swb3) / d7;
  Tap[1] = 140.0 * swa3 * swb3 / d7;
  Tap[0] = (-35.0*swa3*swb2*swb2 + 21.0*swa2*swb3*swb2 -
            7.0*swa*swb3*swb3 + swb3*swb3*swb) / d7;
}

/* ----------------------------------------------------------------------
   factors for the overlap integrals of normalized 1s gaussian orbitals
------------------------------------------------------------------------- */

void FixQEqReaxFF::init_olap()
{
  int i,j;
  int ntypes;
  double expa,expb,expsum,expnorm;

  ntypes = atom->ntypes;
  if (prefactor == nullptr)
    memory->create(prefactor,ntypes+1,ntypes+1,"qeq/reaxff:overlap_prefactor");
  if (expfactor == nullptr)
    memory->create(expfactor,ntypes+1,ntypes+1,"qeq/reaxff:overlap_expfactor");

  for (i = 1; i <= ntypes; ++i)
    for (j = 1; j <= ntypes; ++j) {
      expa = gauss_exp[i];
      expb = gauss_exp[j];
      expsum = expa + expb;
      expnorm = expa * expb / expsum;
      prefactor[i][j] = pow((4.0 * expnorm / expsum), 0.75);
      expfactor[i][j] = expnorm;
    }
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::setup_pre_force(int vflag)
{
  if (reaxff) {
    nn = reaxff->list->inum;
    ilist = reaxff->list->ilist;
    numneigh = reaxff->list->numneigh;
    firstneigh = reaxff->list->firstneigh;
  } else {
    nn = list->inum;
    ilist = list->ilist;
    numneigh = list->numneigh;
    firstneigh = list->firstneigh;
  }

  deallocate_storage();
  allocate_storage();

  init_storage();

  deallocate_matrix();
  allocate_matrix();

  // restart the extended-Lagrangian warm-up at the beginning of every run, so
  // that stale or uninitialized auxiliary history (after read_restart, minimize,
  // replicate, delete_atoms, ...) is never used for the charge propagation

  xl.nseed = 0;
  xl.bypass = 1;
  pre_force(vflag);
  xl.bypass = 0;
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::setup_pre_force_respa(int vflag, int ilevel)
{
  if (ilevel < nlevels_respa-1) return;
  setup_pre_force(vflag);
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::min_setup_pre_force(int vflag)
{
  setup_pre_force(vflag);
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::init_storage()
{
  update_chi();

  for (int ii = 0; ii < nn; ii++) {
    int i = ilist[ii];
    if (atom->mask[i] & groupbit) {
      Hdia_inv[i] = 1. / eta[atom->type[i]];
      b_s[i] = rhs_s(i);
      b_t[i] = -1.0;
      b_prc[i] = 0;
      b_prm[i] = 0;
      s[i] = t[i] = 0;
    }
  }
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::pre_force(int /*vflag*/)
{
  if (update->ntimestep % nevery) return;

  int n = atom->nlocal;

  if (reaxff) {
    nn = reaxff->list->inum;
    ilist = reaxff->list->ilist;
    numneigh = reaxff->list->numneigh;
    firstneigh = reaxff->list->firstneigh;
  } else {
    nn = list->inum;
    ilist = list->ilist;
    numneigh = list->numneigh;
    firstneigh = list->firstneigh;
  }

  // grow arrays if necessary
  // need to be atom->nmax in length

  if (atom->nmax > nmax) reallocate_storage();
  if (n > n_cap*DANGER_ZONE || m_fill > m_cap*DANGER_ZONE)
    reallocate_matrix();

  update_chi();

  // in extended-Lagrangian mode, solve with a fixed small number of CG
  // iterations seeded from the auxiliary variables, once they are available

  xl_active = xl.ready(lmp) ? 1 : 0;

  init_matvec();

  if (xl_active) {
    const int imax_save = imax;
    const int maxwarn_save = maxwarn;
    imax = xl.ncg + 1;
    maxwarn = 0;
    solve_st();
    imax = imax_save;
    maxwarn = maxwarn_save;

    // complete the solve from the current solution and restart the propagation
    // when the truncated solve indicates that it became unstable

    if (xl.unstable(xl_resid)) {
      const double resid = xl_resid;
      const int matvecs_xl = matvecs;
      pack_flag = 2;
      comm->forward_comm(this);
      pack_flag = 3;
      comm->forward_comm(this);
      solve_st();
      matvecs += matvecs_xl;
      xl.fallback(lmp, style, resid, maxwarn);
      xl_active = 0;
    }
  } else {
    solve_st();
  }
  if (xl.flag) xl_update();

  calculate_Q();
}

/* ----------------------------------------------------------------------
   advance the auxiliary variables theta_s and theta_t with the time-reversible
   (dissipative) Verlet propagation following Nomura et al., CPC 192, 91 (2015)
   and Niklasson et al., JCP 130, 214109 (2009) during the XL solves, otherwise
   (re-)seed the history from the fully converged solution
------------------------------------------------------------------------- */

void FixQEqReaxFF::xl_update()
{
  const int *mask = atom->mask;
  const bool restart = !xl_active && xl.restart(lmp);

  for (int ii = 0; ii < nn; ++ii) {
    const int i = ilist[ii];
    if (mask[i] & groupbit) {
      if (xl_active) {
        const double ths = xl.propagate(s[i], xls_hist[i]);
        const double tht = xl.propagate(t[i], xlt_hist[i]);
        xl.push(xls_hist[i], ths);
        xl.push(xlt_hist[i], tht);
      } else if (restart) {
        xl.fill(xls_hist[i], s[i]);
        xl.fill(xlt_hist[i], t[i]);
      } else {
        xl.push(xls_hist[i], s[i]);
        xl.push(xlt_hist[i], t[i]);
      }
    }
  }
  xl.advance(lmp, xl_active, restart);
}

/* ----------------------------------------------------------------------
   solve the linear equations for the s and t vectors
------------------------------------------------------------------------- */

void FixQEqReaxFF::solve_st()
{
  matvecs_s = CG(b_s, s);       // CG on s - parallel
  xl_resid = cg_resid;
  matvecs_t = CG(b_t, t);       // CG on t - parallel
  xl_resid = MAX(xl_resid, cg_resid);
  matvecs = matvecs_s + matvecs_t;
}

/* ----------------------------------------------------------------------
   right-hand side of the equations for s: the negative electronegativity
------------------------------------------------------------------------- */

double FixQEqReaxFF::rhs_s(int i) const
{
  if (chi_mode != QEQ) return -chi_eff[i];
  if (efield) return -chi[atom->type[i]] - chi_field[i];
  return -chi[atom->type[i]];
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::pre_force_respa(int vflag, int ilevel, int /*iloop*/)
{
  if (ilevel == nlevels_respa-1) pre_force(vflag);
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::min_pre_force(int vflag)
{
  pre_force(vflag);
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::init_matvec()
{
  /* fill-in H matrix */
  compute_H();

  int ii, i;

  for (ii = 0; ii < nn; ++ii) {
    i = ilist[ii];
    if (atom->mask[i] & groupbit) {

      /* init pre-conditioner for H and init solution vectors */
      Hdia_inv[i] = 1. / eta[atom->type[i]];
      b_s[i]      = rhs_s(i);
      b_t[i]      = -1.0;

      if (xl_active) {

        /* initial guess from the auxiliary variables of the XL propagation */
        s[i] = xls_hist[i][0];
        t[i] = xlt_hist[i][0];
      } else {

        /* quadratic extrapolation for s & t from previous solutions */
        t[i] = t_hist[i][2] + 3 * (t_hist[i][0] - t_hist[i][1]);

        /* cubic extrapolation for s & t from previous solutions */
        s[i] = 4*(s_hist[i][0]+s_hist[i][2])-(6*s_hist[i][1]+s_hist[i][3]);
      }
    } else {

      /* atoms outside the group act as fixed charges on the s-solution only */
      s[i] = atom->q[i];
      t[i] = 0.0;
    }
  }

  pack_flag = 2;
  comm->forward_comm(this); //Dist_vector(s);
  pack_flag = 3;
  comm->forward_comm(this); //Dist_vector(t);
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::compute_H()
{
  compute_H_offsets();
  for (int ii = 0; ii < nn; ii++) compute_H_row(ii);
}

/* ----------------------------------------------------------------------
   the rows of the H matrix start at offsets from the number of neighbors,
   so that they can be filled independently from each other.  reallocate
   the matrix when the neighbor lists have grown beyond its capacity.
------------------------------------------------------------------------- */

void FixQEqReaxFF::compute_H_offsets()
{
  bigint total = 0;
  for (int ii = 0; ii < nn; ii++) total += numneigh[ilist[ii]];
  if (total >= H.m) reallocate_matrix();
  if (total >= H.m)
    error->one(FLERR, Error::NOLASTLINE, "Fix {} H matrix size has been exceeded: m_fill={} H.m={}\n",
               style, total, H.m);

  int offset = 0;
  for (int ii = 0; ii < nn; ii++) {
    const int i = ilist[ii];
    H.firstnbr[i] = offset;
    offset += numneigh[i];
  }
  m_fill = offset;
}

/* ----------------------------------------------------------------------
   fill in the row of the H matrix for atom ilist[ii].  atoms outside the fix
   group keep their charge, but contribute to the electrostatic potential at
   the atoms in the group.  with a half neighbor list, a pair of a group atom
   and a non-group atom may be listed with either one, so rows are also built
   for non-group atoms, but only with their neighbors in the group.
------------------------------------------------------------------------- */

void FixQEqReaxFF::compute_H_row(int ii)
{
  constexpr double EPSILON = 0.0001;

  const int *type = atom->type;
  const tagint *tag = atom->tag;
  const double *const *x = atom->x;
  const int *mask = atom->mask;
  const int nlocal = atom->nlocal;

  const int i = ilist[ii];
  const bool igroup = mask[i] & groupbit;
  const int *jlist_i = firstneigh[i];
  const int jnum = numneigh[i];
  int mfill = H.firstnbr[i];

  for (int jj = 0; jj < jnum; jj++) {
    const int j = jlist_i[jj] & NEIGHMASK;
    if (!igroup && !(mask[j] & groupbit)) continue;

    const double dx = x[j][0] - x[i][0];
    const double dy = x[j][1] - x[i][1];
    const double dz = x[j][2] - x[i][2];
    const double r_sqr = SQR(dx) + SQR(dy) + SQR(dz);

    int flag = 0;
    if (r_sqr <= SQR(swb)) {
      if (j < nlocal) flag = 1;
      else if (tag[i] < tag[j]) flag = 1;
      else if (tag[i] == tag[j]) {
        if (dz > EPSILON) flag = 1;
        else if (fabs(dz) < EPSILON) {
          if (dy > EPSILON) flag = 1;
          else if (fabs(dy) < EPSILON && dx > EPSILON)
            flag = 1;
        }
      }
    }

    if (flag) {
      H.jlist[mfill] = j;
      H.val[mfill] = calculate_H(sqrt(r_sqr), shld[type[i]][type[j]]);
      mfill++;
    }
  }
  H.numnbrs[i] = mfill - H.firstnbr[i];
}

/* ---------------------------------------------------------------------- */

double FixQEqReaxFF::calculate_H(double r, double gamma)
{
  double Taper, denom;

  Taper = Tap[7] * r + Tap[6];
  Taper = Taper * r + Tap[5];
  Taper = Taper * r + Tap[4];
  Taper = Taper * r + Tap[3];
  Taper = Taper * r + Tap[2];
  Taper = Taper * r + Tap[1];
  Taper = Taper * r + Tap[0];

  denom = r * r * r + gamma;
  denom = pow(denom,1.0/3.0);

  return Taper * EV_TO_KCAL_PER_MOL / denom;
}

/* ---------------------------------------------------------------------- */

int FixQEqReaxFF::CG(double *b, double *x)
{
  int  i, j;
  double tmp, alpha, beta, b_norm;
  double sig_old, sig_new;

  int jj;

  pack_flag = 1;
  sparse_matvec(&H, x, q);
  comm->reverse_comm(this); //Coll_Vector(q);

  vector_sum(r , 1.,  b, -1., q, nn);

  for (jj = 0; jj < nn; ++jj) {
    j = ilist[jj];
    if (atom->mask[j] & groupbit)
      d[j] = r[j] * Hdia_inv[j]; //pre-condition
    else
      d[j] = 0.0;  // atoms outside the group have fixed charges
  }

  b_norm = parallel_norm(b, nn);

  // use the absolute residual when the right-hand side vanishes, e.g. for
  // QTPIE with only one element.  the relative residual is undefined then.
  if (b_norm == 0.0) b_norm = 1.0;
  sig_new = parallel_dot(r, d, nn);

  for (i = 1; i < imax && sqrt(sig_new) / b_norm > tolerance; ++i) {
    comm->forward_comm(this); //Dist_vector(d);
    sparse_matvec(&H, d, q);
    comm->reverse_comm(this); //Coll_vector(q);

    tmp = parallel_dot(d, q, nn);
    alpha = sig_new / tmp;

    vector_add(x, alpha, d, nn);
    vector_add(r, -alpha, q, nn);

    // pre-conditioning
    for (jj = 0; jj < nn; ++jj) {
      j = ilist[jj];
      if (atom->mask[j] & groupbit)
        p[j] = r[j] * Hdia_inv[j];
    }

    sig_old = sig_new;
    sig_new = parallel_dot(r, p, nn);

    beta = sig_new / sig_old;
    vector_sum(d, 1., p, beta, d, nn);
  }

  cg_resid = sqrt(sig_new) / b_norm;
  if ((i >= imax) && maxwarn && (comm->me == 0))
    error->warning(FLERR, "Fix {} CG convergence failed after {} iterations at step {}",
                   style, i, update->ntimestep);
  return i;
}


/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::sparse_matvec(sparse_matrix *A, double *x, double *b)
{
  int i, j, itr_j;
  int ii;

  for (ii = 0; ii < nn; ++ii) {
    i = ilist[ii];
    if (atom->mask[i] & groupbit)
      b[i] = eta[atom->type[i]] * x[i];
    else
      b[i] = 0.0;
  }

  int nall = atom->nlocal + atom->nghost;
  for (i = atom->nlocal; i < nall; ++i)
      b[i] = 0;

  // the rows of atoms outside the fix group only contain neighbors in the group

  for (ii = 0; ii < nn; ++ii) {
    i = ilist[ii];
    const double x_i = x[i];
    double bi = b[i];
    const int end_j = A->firstnbr[i] + A->numnbrs[i];
    for (itr_j = A->firstnbr[i]; itr_j < end_j; itr_j++) {
      j = A->jlist[itr_j];
      const double val = A->val[itr_j];
      bi += val * x[j];
      b[j] += val * x_i;
    }
    b[i] = bi;
  }

}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::calculate_Q()
{
  int i, k;
  double u, s_sum, t_sum;
  double *q = atom->q;

  int ii;

  s_sum = parallel_vector_acc(s, nn);
  t_sum = parallel_vector_acc(t, nn);
  u = s_sum / t_sum;

  for (ii = 0; ii < nn; ++ii) {
    i = ilist[ii];
    if (atom->mask[i] & groupbit) {
      q[i] = s[i] - u * t[i];

      /* backup s & t */
      for (k = nprev-1; k > 0; --k) {
        s_hist[i][k] = s_hist[i][k-1];
        t_hist[i][k] = t_hist[i][k-1];
      }
      s_hist[i][0] = s[i];
      t_hist[i][0] = t[i];
    }
  }

  pack_flag = 4;
  comm->forward_comm(this); //Dist_vector(atom->q);
}

/* ---------------------------------------------------------------------- */

int FixQEqReaxFF::pack_forward_comm(int n, int *list, double *buf,
                                  int /*pbc_flag*/, int * /*pbc*/)
{
  int m;

  if (pack_flag == 1)
    for (m = 0; m < n; m++) buf[m] = d[list[m]];
  else if (pack_flag == 2)
    for (m = 0; m < n; m++) buf[m] = s[list[m]];
  else if (pack_flag == 3)
    for (m = 0; m < n; m++) buf[m] = t[list[m]];
  else if (pack_flag == 4)
    for (m = 0; m < n; m++) buf[m] = atom->q[list[m]];
  else if (pack_flag == 6)
    for (m = 0; m < n; m++) buf[m] = chi_field[list[m]];
  else if (pack_flag == 5) {
    m = 0;
    for (int i = 0; i < n; i++) {
      int j = 2 * list[i];
      buf[m++] = d[j];
      buf[m++] = d[j+1];
    }
    return m;
  }
  return n;
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::unpack_forward_comm(int n, int first, double *buf)
{
  int i, m;

  if (pack_flag == 1)
    for (m = 0, i = first; m < n; m++, i++) d[i] = buf[m];
  else if (pack_flag == 2)
    for (m = 0, i = first; m < n; m++, i++) s[i] = buf[m];
  else if (pack_flag == 3)
    for (m = 0, i = first; m < n; m++, i++) t[i] = buf[m];
  else if (pack_flag == 4)
    for (m = 0, i = first; m < n; m++, i++) atom->q[i] = buf[m];
  else if (pack_flag == 6)
    for (m = 0, i = first; m < n; m++, i++) chi_field[i] = buf[m];
  else if (pack_flag == 5) {
    int last = first + n;
    m = 0;
    for (i = first; i < last; i++) {
      int j = 2 * i;
      d[j] = buf[m++];
      d[j+1] = buf[m++];
    }
  }
}

/* ---------------------------------------------------------------------- */

int FixQEqReaxFF::pack_reverse_comm(int n, int first, double *buf)
{
  int i, m;
  if (pack_flag == 5) {
    m = 0;
    int last = first + n;
    for (i = first; i < last; i++) {
      int indxI = 2 * i;
      buf[m++] = q[indxI];
      buf[m++] = q[indxI+1];
    }
    return m;
  } else {
    for (m = 0, i = first; m < n; m++, i++) buf[m] = q[i];
    return n;
  }
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::unpack_reverse_comm(int n, int *list, double *buf)
{
  if (pack_flag == 5) {
    int m = 0;
    for (int i = 0; i < n; i++) {
      int indxI = 2 * list[i];
      q[indxI] += buf[m++];
      q[indxI+1] += buf[m++];
    }
  } else {
    for (int m = 0; m < n; m++) q[list[m]] += buf[m];
  }
}

/* ----------------------------------------------------------------------
   memory usage of local atom-based arrays
------------------------------------------------------------------------- */

double FixQEqReaxFF::memory_usage()
{
  double bytes;

  bytes = (double)atom->nmax*nprev*2 * sizeof(double); // s_hist & t_hist
  bytes += (double)atom->nmax*11 * sizeof(double); // storage
  bytes += (double)n_cap*2 * sizeof(int); // matrix...
  bytes += (double)m_cap * sizeof(int);
  bytes += (double)m_cap * sizeof(double);

  if (dual_enabled)
    bytes += (double)atom->nmax*4 * sizeof(double); // double size for q, d, r, and p
  bytes += (double)atom->nmax*xl.nhist*2 * sizeof(double); // xls_hist & xlt_hist

  return bytes;
}

/* ----------------------------------------------------------------------
   allocate fictitious charge arrays
------------------------------------------------------------------------- */

void FixQEqReaxFF::grow_arrays(int nmax)
{
  memory->grow(s_hist,nmax,nprev,"qeq:s_hist");
  memory->grow(t_hist,nmax,nprev,"qeq:t_hist");
  if (xl.nhist) {
    memory->grow(xls_hist,nmax,xl.nhist,"qeq:xls_hist");
    memory->grow(xlt_hist,nmax,xl.nhist,"qeq:xlt_hist");
  }
}

/* ----------------------------------------------------------------------
   copy values within fictitious charge arrays
------------------------------------------------------------------------- */

void FixQEqReaxFF::copy_arrays(int i, int j, int /*delflag*/)
{
  for (int m = 0; m < nprev; m++) {
    s_hist[j][m] = s_hist[i][m];
    t_hist[j][m] = t_hist[i][m];
  }
  for (int m = 0; m < xl.nhist; m++) {
    xls_hist[j][m] = xls_hist[i][m];
    xlt_hist[j][m] = xlt_hist[i][m];
  }
}

/* ----------------------------------------------------------------------
   initialize history for an atom created during the run. grow_arrays()
   leaves the new storage uninitialized, which would feed garbage into
   the initial guess extrapolation
------------------------------------------------------------------------- */

void FixQEqReaxFF::set_arrays(int i)
{
  for (int m = 0; m < nprev; m++) s_hist[i][m] = t_hist[i][m] = 0.0;
  for (int m = 0; m < xl.nhist; m++) xls_hist[i][m] = xlt_hist[i][m] = 0.0;
}

/* ----------------------------------------------------------------------
   pack values in local atom-based array for exchange with another proc
------------------------------------------------------------------------- */

int FixQEqReaxFF::pack_exchange(int i, double *buf)
{
  int n = 0;
  for (int m = 0; m < nprev; m++) buf[n++] = s_hist[i][m];
  for (int m = 0; m < nprev; m++) buf[n++] = t_hist[i][m];
  for (int m = 0; m < xl.nhist; m++) buf[n++] = xls_hist[i][m];
  for (int m = 0; m < xl.nhist; m++) buf[n++] = xlt_hist[i][m];
  return n;
}

/* ----------------------------------------------------------------------
   unpack values in local atom-based array from exchange with another proc
------------------------------------------------------------------------- */

int FixQEqReaxFF::unpack_exchange(int nlocal, double *buf)
{
  int n = 0;
  for (int m = 0; m < nprev; m++) s_hist[nlocal][m] = buf[n++];
  for (int m = 0; m < nprev; m++) t_hist[nlocal][m] = buf[n++];
  for (int m = 0; m < xl.nhist; m++) xls_hist[nlocal][m] = buf[n++];
  for (int m = 0; m < xl.nhist; m++) xlt_hist[nlocal][m] = buf[n++];
  return n;
}

/* ---------------------------------------------------------------------- */

double FixQEqReaxFF::parallel_norm(double *v, int n)
{
  int  i;
  double my_sum, norm_sqr;

  int ii;

  my_sum = 0.0;
  norm_sqr = 0.0;
  for (ii = 0; ii < n; ++ii) {
    i = ilist[ii];
    if (atom->mask[i] & groupbit)
      my_sum += SQR(v[i]);
  }

  MPI_Allreduce(&my_sum, &norm_sqr, 1, MPI_DOUBLE, MPI_SUM, world);

  return sqrt(norm_sqr);
}

/* ---------------------------------------------------------------------- */

double FixQEqReaxFF::parallel_dot(double *v1, double *v2, int n)
{
  int  i;
  double my_dot, res;

  int ii;

  my_dot = 0.0;
  res = 0.0;
  for (ii = 0; ii < n; ++ii) {
    i = ilist[ii];
    if (atom->mask[i] & groupbit)
      my_dot += v1[i] * v2[i];
  }

  MPI_Allreduce(&my_dot, &res, 1, MPI_DOUBLE, MPI_SUM, world);

  return res;
}

/* ---------------------------------------------------------------------- */

double FixQEqReaxFF::parallel_vector_acc(double *v, int n)
{
  int  i;
  double my_acc, res;

  int ii;

  my_acc = 0.0;
  res = 0.0;
  for (ii = 0; ii < n; ++ii) {
    i = ilist[ii];
    if (atom->mask[i] & groupbit)
      my_acc += v[i];
  }

  MPI_Allreduce(&my_acc, &res, 1, MPI_DOUBLE, MPI_SUM, world);

  return res;
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::vector_sum(double* dest, double c, double* v,
                                double d, double* y, int k)
{
  int kk;

  for (--k; k>=0; --k) {
    kk = ilist[k];
    if (atom->mask[kk] & groupbit)
      dest[kk] = c * v[kk] + d * y[kk];
  }
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::vector_add(double* dest, double c, double* v, int k)
{
  int kk;

  for (--k; k>=0; --k) {
    kk = ilist[k];
    if (atom->mask[kk] & groupbit)
      dest[kk] += c * v[kk];
  }
}

/* ---------------------------------------------------------------------- */

void FixQEqReaxFF::get_chi_field()
{
  memset(&chi_field[0],0,atom->nmax*sizeof(double));
  if (!efield) return;

  const auto *const x = (const double * const *)atom->x;
  const int *mask = atom->mask;
  const imageint *image = atom->image;
  const int nlocal = atom->nlocal;


  // update electric field region if necessary

  Region *region = efield->region;
  if (region) region->prematch();

  // efield energy is in real units of kcal/mol/angstrom, need to convert to eV

  const double qe2f = force->qe2f;
  const double factor = -1.0/qe2f;


  if (efield->varflag != FixEfield::CONSTANT)
    efield->update_efield_variables();

  // atom selection is for the group of fix efield

  double unwrap[3];
  const double ex = efield->ex;
  const double ey = efield->ey;
  const double ez = efield->ez;
  const int efgroupbit = efield->groupbit;

    // charge interactions
    // force = qE, potential energy = F dot x in unwrapped coords
  if (efield->varflag != FixEfield::ATOM) {
    for (int i = 0; i < nlocal; i++) {
      if (mask[i] & efgroupbit) {
        if (region && !region->match(x[i][0],x[i][1],x[i][2])) continue;
        domain->unmap(x[i],image[i],unwrap);
        chi_field[i] = factor*(ex*unwrap[0] + ey*unwrap[1] + ez*unwrap[2]);
      }
    }
  } else { // must use atom-style potential from FixEfield
    for (int i = 0; i < nlocal; i++) {
      if (mask[i] & efgroupbit) {
        if (region && !region->match(x[i][0],x[i][1],x[i][2])) continue;
        chi_field[i] = efield->efield[i][3];
      }
    }
  }
}

/* ----------------------------------------------------------------------
   update the electronegativity contributions for the current step
------------------------------------------------------------------------- */

void FixQEqReaxFF::update_chi()
{
  if (chi_mode == QEQ) {
    if (efield) get_chi_field();
  } else {
    calc_chi_eff();
  }
}

/* ----------------------------------------------------------------------
   compute the effective electronegativities of the local atoms from
   averages over neighboring atoms weighted by the overlap integrals of
   their gaussian orbitals: of the electronegativity differences and the
   relative potential of an external electric field (QTPIE), or of the
   relative potential of the external electric field only (QEQREL).
   the sums include the overlap of the orbital of an atom with itself.
------------------------------------------------------------------------- */

void FixQEqReaxFF::calc_chi_eff()
{
  memset(&chi_eff[0],0,atom->nmax*sizeof(double));

  const int inum = list_olap->inum;
  const int *const ilist_olap = list_olap->ilist;

  if ((chi_mode == QEQREL) && !efield) {
    for (int ii = 0; ii < inum; ++ii) {
      const int i = ilist_olap[ii];
      chi_eff[i] = chi[atom->type[i]];
    }
    return;
  }

  prepare_efield_phi();

  for (int ii = 0; ii < inum; ++ii) {
    const int i = ilist_olap[ii];
    chi_eff[i] = chi_eff_one(i);
  }
}

/* ----------------------------------------------------------------------
   electric potential of the external field in eV.  the potential from an
   atom-style variable is only available for local atoms, so it is
   communicated to the ghost atoms.  otherwise it is computed from the
   positions, so that the potential differences are continuous across
   periodic boundaries.
------------------------------------------------------------------------- */

void FixQEqReaxFF::prepare_efield_phi()
{
  set_efield_phi();
  if (phi_atomstyle) {
    pack_flag = 6;
    comm->forward_comm(this);
  }
}

/* ----------------------------------------------------------------------
   update the external electric field and store the potential of the local
   atoms, if it is given by an atom-style variable
------------------------------------------------------------------------- */

void FixQEqReaxFF::set_efield_phi()
{
  phi_ex = phi_ey = phi_ez = 0.0;
  phi_atomstyle = false;
  if (!efield) return;

  if (efield->varflag != FixEfield::CONSTANT) efield->update_efield_variables();
  phi_ex = efield->ex;
  phi_ey = efield->ey;
  phi_ez = efield->ez;
  if (efield->varflag == FixEfield::ATOM) {
    phi_atomstyle = true;
    for (int i = 0; i < atom->nlocal; ++i) chi_field[i] = efield->efield[i][3];
  }
}

/* ----------------------------------------------------------------------
   true if the external electric field is given by variables, which are
   evaluated with the per-atom data on the host
------------------------------------------------------------------------- */

bool FixQEqReaxFF::efield_has_variables() const
{
  return efield && (efield->varflag != FixEfield::CONSTANT);
}

/* ---------------------------------------------------------------------- */

double FixQEqReaxFF::efield_phi(int i) const
{
  if (phi_atomstyle) return chi_field[i];
  // efield energy is in real units of kcal/mol, factor needed for conversion to eV
  const double factor = 1.0/force->qe2f;
  const double *const xi = atom->x[i];
  return -factor * (xi[0] * phi_ex + xi[1] * phi_ey + xi[2] * phi_ez);
}

/* ----------------------------------------------------------------------
   effective electronegativity of local atom i.  the sums include the
   overlap of the orbital of the atom with itself.
------------------------------------------------------------------------- */

double FixQEqReaxFF::chi_eff_one(int i) const
{
  const auto *const x = (const double * const *)atom->x;
  const int *type = atom->type;
  const int itype = type[i];
  const double chia = chi[itype];
  const double phia = efield ? efield_phi(i) : 0.0;

  // overlap integral of the orbital with itself
  double sum_d = prefactor[itype][itype];
  double sum_n = (chi_mode == QEQREL) ? phia * sum_d : 0.0;

  const int *const jlist_olap = list_olap->firstneigh[i];
  const int jnum = list_olap->numneigh[i];
  for (int jj = 0; jj < jnum; ++jj) {
    const int j = jlist_olap[jj] & NEIGHMASK;
    const double dx = x[i][0] - x[j][0];
    const double dy = x[i][1] - x[j][1];
    const double dz = x[i][2] - x[j][2];
    const double dist_sq = dx*dx + dy*dy + dz*dz;

    if (dist_sq < dist_cutoff_sq) {
      const int jtype = type[j];

      // overlap integral of two normalised 1s Gaussian type orbitals
      const double overlap = prefactor[itype][jtype] * exp(-expfactor[itype][jtype] * dist_sq);

      if (chi_mode == QEQREL)
        sum_n += efield_phi(j) * overlap;
      else if (efield)
        sum_n += (chia - chi[jtype] + scale * (phia - efield_phi(j))) * overlap;
      else
        sum_n += (chia - chi[jtype]) * overlap;
      sum_d += overlap;
    }
  }

  if (chi_mode == QEQREL) return chia + scale * (phia - sum_n / sum_d);
  return sum_n / sum_d;
}
