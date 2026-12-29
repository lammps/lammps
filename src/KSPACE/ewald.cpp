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
   Contributing authors: Roy Pollock (LLNL), Paul Crozier (SNL)
     per-atom energy/virial added by German Samolyuk (ORNL), Stan Moore (BYU)
     group/group energy/force added by Stan Moore (BYU)
     triclinic added by Stan Moore (SNL)
------------------------------------------------------------------------- */

#include "ewald.h"

#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "math_const.h"
#include "memory.h"
#include "pair.h"

#include <cmath>

using namespace LAMMPS_NS;
using namespace MathConst;

static constexpr double SMALL = 0.00001;
static constexpr int EWALD_TILE = 128;

namespace {

// SIMD-friendly reduction helpers for eik_dot_r().

inline void ewald_dot_2d(int nt, const double *qa, const double *qb,
                         const double *cb, const double *sb,
                         double &cc_out, double &ss_out, double &sc_out, double &cs_out)
{
  double cc = 0.0, ss = 0.0, sc = 0.0, cs_ = 0.0;
#if defined(_OPENMP)
#pragma omp simd reduction(+ : cc, ss, sc, cs_)
#endif
  for (int t = 0; t < nt; t++) {
    const double a = qa[t];
    const double b = qb[t];
    const double c = cb[t];
    const double s = sb[t];
    cc += a * c;
    ss += b * s;
    sc += b * c;
    cs_ += a * s;
  }
  cc_out = cc;
  ss_out = ss;
  sc_out = sc;
  cs_out = cs_;
}

inline void ewald_dot_3d(int nt, const double *qcp, const double *qsp,
                         const double *qcm, const double *qsm,
                         const double *cz, const double *sz,
                         double &ccp, double &ssp, double &scp, double &csp,
                         double &ccm, double &ssm, double &scm, double &csm)
{
  double r_ccp = 0.0, r_ssp = 0.0, r_scp = 0.0, r_csp = 0.0;
  double r_ccm = 0.0, r_ssm = 0.0, r_scm = 0.0, r_csm = 0.0;
#if defined(_OPENMP)
#pragma omp simd reduction(+ : r_ccp, r_ssp, r_scp, r_csp, r_ccm, r_ssm, r_scm, r_csm)
#endif
  for (int t = 0; t < nt; t++) {
    const double c = cz[t];
    const double s = sz[t];
    const double cp = qcp[t];
    const double sp = qsp[t];
    const double cm = qcm[t];
    const double sm = qsm[t];
    r_ccp += cp * c;
    r_ssp += sp * s;
    r_scp += sp * c;
    r_csp += cp * s;
    r_ccm += cm * c;
    r_ssm += sm * s;
    r_scm += sm * c;
    r_csm += cm * s;
  }
  ccp = r_ccp;
  ssp = r_ssp;
  scp = r_scp;
  csp = r_csp;
  ccm = r_ccm;
  ssm = r_ssm;
  scm = r_scm;
  csm = r_csm;
}

inline void ewald_accum_plane(int nt, int k_beg, int k_end, int dim_in, int i0,
                              const int *kvecs_in, double *const *eg,
                              int comp_a, int comp_b,
                              const double *sfacrl_all, const double *sfacim_all,
                              double *const *const *cs, double *const *const *sn,
                              const double *cs_out, const double *sn_out,
                              double *ek_a, double *ek_b)
{
  alignas(64) double us[EWALD_TILE], uc[EWALD_TILE], vs[EWALD_TILE], vc[EWALD_TILE];

  for (int km = k_beg; km < k_end; km += 2) {
    const int k_in = kvecs_in[km];
    const double ega = eg[km][comp_a], egb = eg[km][comp_b];
    const double sr0 = sfacrl_all[km],     si0 = sfacim_all[km];
    const double sr1 = sfacrl_all[km + 1], si1 = sfacim_all[km + 1];
    const double sp = sr0 + sr1, sm = sr0 - sr1;
    const double ip = si0 + si1, im = si0 - si1;
    const double aa = ega * sp,  ba = ega * im;
    const double ca = -ega * ip, da = ega * sm;
    const double ab = egb * sm,  bb = egb * ip;
    const double cb = -egb * im, db = egb * sp;
    const double *c_in = cs[k_in][dim_in] + i0;
    const double *s_in = sn[k_in][dim_in] + i0;
    if (km == k_beg) {
      for (int t = 0; t < nt; t++) {
        const double c1 = c_in[t], s1 = s_in[t];
        us[t] = aa * c1 + ba * s1;
        uc[t] = ca * c1 + da * s1;
        vs[t] = ab * c1 + bb * s1;
        vc[t] = cb * c1 + db * s1;
      }
    } else {
      for (int t = 0; t < nt; t++) {
        const double c1 = c_in[t], s1 = s_in[t];
        us[t] += aa * c1 + ba * s1;
        uc[t] += ca * c1 + da * s1;
        vs[t] += ab * c1 + bb * s1;
        vc[t] += cb * c1 + db * s1;
      }
    }
  }
  for (int t = 0; t < nt; t++) {
    ek_a[t] += sn_out[t] * us[t] + cs_out[t] * uc[t];
    ek_b[t] += sn_out[t] * vs[t] + cs_out[t] * vc[t];
  }
}

}    // namespace

/* ---------------------------------------------------------------------- */

Ewald::Ewald(LAMMPS *lmp) : KSpace(lmp),
  kxvecs(nullptr), kyvecs(nullptr), kzvecs(nullptr), ug(nullptr), eg(nullptr), vg(nullptr),
  ek(nullptr), sfacrl(nullptr), sfacim(nullptr), sfacrl_all(nullptr), sfacim_all(nullptr),
  cs(nullptr), sn(nullptr), sfacrl_A(nullptr), sfacim_A(nullptr), sfacrl_A_all(nullptr),
  sfacim_A_all(nullptr), sfacrl_B(nullptr), sfacim_B(nullptr), sfacrl_B_all(nullptr),
  sfacim_B_all(nullptr)
{
  group_allocate_flag = 0;
  kmax_created = 0;
  ewaldflag = 1;
  group_group_enable = 1;

  accuracy_relative = 0.0;

  kmax = 0;
  kxvecs = kyvecs = kzvecs = nullptr;
  ug = nullptr;
  eg = vg = nullptr;
  sfacrl = sfacim = sfacrl_all = sfacim_all = nullptr;

  nmax = 0;
  ek = nullptr;
  cs = sn = nullptr;

  kcount = 0;
}

/* ---------------------------------------------------------------------- */

void Ewald::settings(int narg, char **arg)
{
  if (narg != 1) error->all(FLERR,"Illegal kspace_style {} command", force->kspace_style);

  accuracy_relative = fabs(utils::numeric(FLERR,arg[0],false,lmp));
  if (accuracy_relative > 1.0)
    error->all(FLERR, "Invalid relative accuracy {:g} for kspace_style {}",
               accuracy_relative, force->kspace_style);
}

/* ----------------------------------------------------------------------
   free all memory
------------------------------------------------------------------------- */

Ewald::~Ewald()
{
  Ewald::deallocate();
  if (group_allocate_flag) deallocate_groups();
  memory->destroy(ek);
  memory->destroy3d_offset(cs,-kmax_created);
  memory->destroy3d_offset(sn,-kmax_created);
}

/* ---------------------------------------------------------------------- */

void Ewald::init()
{
  if (comm->me == 0) utils::logmesg(lmp,"Ewald initialization ...\n");

  // error check

  triclinic_check();
  if (domain->dimension == 2)
    error->all(FLERR,"Cannot use Ewald with 2d simulation");

  if (require_q && !atom->q_flag) error->all(FLERR,"Kspace style requires atom attribute q");

  if (slabflag == 0 && domain->nonperiodic > 0)
    error->all(FLERR,"Cannot use non-periodic boundaries with Ewald");
  if (slabflag) {
    if (domain->xperiodic != 1 || domain->yperiodic != 1 ||
        domain->boundary[2][0] != 1 || domain->boundary[2][1] != 1)
      error->all(FLERR,"Incorrect boundaries with slab Ewald");
    if (domain->triclinic && slabflag != 1)
      error->all(FLERR,"Triclinic boxes only support the 'kspace_modify slab "
                 "<volfactor>' correction, not 'slab nozforce' or 'slab ew2d'");
    if (domain->triclinic && slabflag == 1 && (domain->yz != 0.0 || domain->xz != 0.0))
      error->all(FLERR,"Triclinic slab (EW3DC) correction requires xz = yz = 0 "
                 "(the slab normal must be the z axis); xy tilt is allowed");
  }

  // compute two charge force

  two_charge();

  // extract short-range Coulombic cutoff from pair style

  triclinic = domain->triclinic;
  pair_check();

  int itmp;
  auto *p_cutoff = (double *) force->pair->extract("cut_coul",itmp);
  if (p_cutoff == nullptr)
    error->all(FLERR,"KSpace style is incompatible with Pair style");
  double cutoff = *p_cutoff;

  // compute qsum & qsqsum and warn if not charge-neutral

  scale = 1.0;
  qqrd2e = force->qqrd2e;
  qsum_qsq();
  natoms_original = atom->natoms;

  // set accuracy (force units) from accuracy_relative or accuracy_absolute

  if (accuracy_absolute >= 0.0) accuracy = accuracy_absolute;
  else accuracy = accuracy_relative * two_charge_force;

  // setup K-space resolution

  bigint natoms = atom->natoms;
  if (natoms == 0) natoms = 1;

  // use xprd,yprd,zprd even if triclinic so grid size is the same
  // adjust z dimension for 2d slab Ewald
  // 3d Ewald just uses zprd since slab_volfactor = 1.0

  double xprd = domain->xprd;
  double yprd = domain->yprd;
  double zprd = domain->zprd;

  // make initial g_ewald estimate
  // based on desired accuracy and real space cutoff
  // fluid-occupied volume used to estimate real-space error
  // zprd used rather than zprd_slab

  if (!gewaldflag) {
    if (accuracy <= 0.0)
      error->all(FLERR,"KSpace accuracy must be > 0");
    if (q2 == 0.0)
      error->all(FLERR,"Must use 'kspace_modify gewald' for uncharged system");
    g_ewald = accuracy*sqrt(natoms*cutoff*xprd*yprd*zprd) / (2.0*q2);
    if (g_ewald >= 1.0) g_ewald = (1.35 - 0.15*log(accuracy))/cutoff;
    else g_ewald = sqrt(-log(g_ewald)) / cutoff;
  }
  if (slabflag == 1 && slab_auto) {
    if (g_ewald <= 0.0)
      error->all(FLERR,"kspace_modify slab auto requires a positive gewald");

    const double force_tolerance = accuracy / two_charge_force;
    if (!(force_tolerance > 0.0 && force_tolerance < 1.0))
      error->all(FLERR,
                 "kspace_modify slab auto requires a normalized force tolerance between 0 and 1");

    const double logeps = log(1.0 / force_tolerance);
    const double lateral = MAX(xprd,yprd) * logeps / MY_2PI;
    const double reciprocal = sqrt(logeps) / g_ewald;
    slab_volfactor = MAX((zprd + MAX(lateral, reciprocal)) / zprd, 1.0);
  }
  double zprd_slab = zprd*slab_volfactor;

  // setup Ewald coefficients so can print stats

  setup();

  // final RMS accuracy

  double lprx = rms(kxmax_orig,xprd,natoms,q2);
  double lpry = rms(kymax_orig,yprd,natoms,q2);
  double lprz = rms(kzmax_orig,zprd_slab,natoms,q2);
  double lpr = sqrt(lprx*lprx + lpry*lpry + lprz*lprz) / sqrt(3.0);
  double q2_over_sqrt = q2 / sqrt(natoms*cutoff*xprd*yprd*zprd_slab);
  double spr = 2.0 *q2_over_sqrt * exp(-g_ewald*g_ewald*cutoff*cutoff);
  double tpr = estimate_table_accuracy(q2_over_sqrt,spr);
  double estimated_accuracy = sqrt(lpr*lpr + spr*spr + tpr*tpr);

  // stats

  if (comm->me == 0) {
    std::string mesg = fmt::format("  G vector (1/distance) = {:.8g}\n",g_ewald);
    if (slabflag == 1 && slab_auto) {
      mesg += fmt::format("  auto slab volfactor = {:.8g}\n", slab_volfactor);
      mesg += fmt::format("  auto slab extended z = {:.8g}\n", zprd_slab);
    }
    mesg += fmt::format("  estimated absolute RMS force accuracy = {:.8g}\n",
                       estimated_accuracy);
    mesg += fmt::format("  estimated relative force accuracy = {:.8g}\n",
                       estimated_accuracy/two_charge_force);
    mesg += fmt::format("  KSpace vectors: actual max1d max3d = {} {} {}\n",
                        kcount,kmax,kmax3d);
    mesg += fmt::format("                  kxmax kymax kzmax  = {} {} {}\n",
                        kxmax,kymax,kzmax);
    utils::logmesg(lmp,mesg);
  }
}

/* ----------------------------------------------------------------------
   adjust Ewald coeffs, called initially and whenever volume has changed
------------------------------------------------------------------------- */

void Ewald::setup()
{
  // volume-dependent factors

  double xprd = domain->xprd;
  double yprd = domain->yprd;
  double zprd = domain->zprd;

  // adjustment of z dimension for 2d slab Ewald
  // 3d Ewald just uses zprd since slab_volfactor = 1.0

  double zprd_slab = zprd*slab_volfactor;
  volume = xprd * yprd * zprd_slab;

  unitk[0] = 2.0*MY_PI/xprd;
  unitk[1] = 2.0*MY_PI/yprd;
  unitk[2] = 2.0*MY_PI/zprd_slab;

  int kmax_old = kmax;

  if (kewaldflag == 0) {

    // determine kmax
    // function of current box size, accuracy, G_ewald (short-range cutoff)

    bigint natoms = atom->natoms;
    double err;
    kxmax = 1;
    kymax = 1;
    kzmax = 1;

    err = rms(kxmax,xprd,natoms,q2);
    while (err > accuracy) {
      kxmax++;
      err = rms(kxmax,xprd,natoms,q2);
    }

    err = rms(kymax,yprd,natoms,q2);
    while (err > accuracy) {
      kymax++;
      err = rms(kymax,yprd,natoms,q2);
    }

    err = rms(kzmax,zprd_slab,natoms,q2);
    while (err > accuracy) {
      kzmax++;
      err = rms(kzmax,zprd_slab,natoms,q2);
    }

    kmax = MAX(kxmax,kymax);
    kmax = MAX(kmax,kzmax);
    kmax3d = 4*kmax*kmax*kmax + 6*kmax*kmax + 3*kmax;

    double gsqxmx = unitk[0]*unitk[0]*kxmax*kxmax;
    double gsqymx = unitk[1]*unitk[1]*kymax*kymax;
    double gsqzmx = unitk[2]*unitk[2]*kzmax*kzmax;
    gsqmx = MAX(gsqxmx,gsqymx);
    gsqmx = MAX(gsqmx,gsqzmx);

    kxmax_orig = kxmax;
    kymax_orig = kymax;
    kzmax_orig = kzmax;

    // scale lattice vectors for triclinic skew

    if (triclinic) {
      double tmp[3];
      tmp[0] = kxmax/xprd;
      tmp[1] = kymax/yprd;
      tmp[2] = kzmax/zprd;
      lamda2xT(&tmp[0],&tmp[0]);
      kxmax = MAX(1,static_cast<int>(tmp[0]));
      kymax = MAX(1,static_cast<int>(tmp[1]));
      kzmax = MAX(1,static_cast<int>(tmp[2]));

      kmax = MAX(kxmax,kymax);
      kmax = MAX(kmax,kzmax);
      kmax3d = 4*kmax*kmax*kmax + 6*kmax*kmax + 3*kmax;
    }

  } else {

    kxmax = kx_ewald;
    kymax = ky_ewald;
    kzmax = kz_ewald;

    kxmax_orig = kxmax;
    kymax_orig = kymax;
    kzmax_orig = kzmax;

    kmax = MAX(kxmax,kymax);
    kmax = MAX(kmax,kzmax);
    kmax3d = 4*kmax*kmax*kmax + 6*kmax*kmax + 3*kmax;

    double gsqxmx = unitk[0]*unitk[0]*kxmax*kxmax;
    double gsqymx = unitk[1]*unitk[1]*kymax*kymax;
    double gsqzmx = unitk[2]*unitk[2]*kzmax*kzmax;
    gsqmx = MAX(gsqxmx,gsqymx);
    gsqmx = MAX(gsqmx,gsqzmx);
  }

  gsqmx *= 1.00001;

  // if size has grown, reallocate k-dependent and nlocal-dependent arrays

  if (kmax > kmax_old) {
    deallocate();
    allocate();
    group_allocate_flag = 0;

    memory->destroy(ek);
    memory->destroy3d_offset(cs,-kmax_created);
    memory->destroy3d_offset(sn,-kmax_created);
    nmax = atom->nmax;
    memory->create(ek,nmax,3,"ewald:ek");
    memory->create3d_offset(cs,-kmax,kmax,3,nmax,"ewald:cs");
    memory->create3d_offset(sn,-kmax,kmax,3,nmax,"ewald:sn");
    kmax_created = kmax;
  }

  // pre-compute Ewald coefficients

  if (triclinic == 0)
    coeffs();
  else
    coeffs_triclinic();
}

/* ----------------------------------------------------------------------
   compute RMS accuracy for a dimension
------------------------------------------------------------------------- */

double Ewald::rms(int km, double prd, bigint natoms, double q2)
{
  if (natoms == 0) natoms = 1;   // avoid division by zero
  double value = 2.0*q2*g_ewald/prd *
    sqrt(1.0/(MY_PI*km*natoms)) *
    exp(-MY_PI*MY_PI*km*km/(g_ewald*g_ewald*prd*prd));

  return value;
}

/* ----------------------------------------------------------------------
   compute the Ewald long-range force, energy, virial
------------------------------------------------------------------------- */

void Ewald::compute(int eflag, int vflag)
{
  int i,j,k;

  // set energy/virial flags

  ev_init(eflag,vflag);

  // if atom count has changed, update qsum and qsqsum

  if (atom->natoms != natoms_original) {
    qsum_qsq();
    natoms_original = atom->natoms;
  }

  // return if there are no charges

  if (qsqsum == 0.0) return;

  // extend size of per-atom arrays if necessary

  if (atom->nmax > nmax) {
    memory->destroy(ek);
    memory->destroy3d_offset(cs,-kmax_created);
    memory->destroy3d_offset(sn,-kmax_created);
    nmax = atom->nmax;
    memory->create(ek,nmax,3,"ewald:ek");
    memory->create3d_offset(cs,-kmax,kmax,3,nmax,"ewald:cs");
    memory->create3d_offset(sn,-kmax,kmax,3,nmax,"ewald:sn");
    kmax_created = kmax;
  }

  // partial structure factors on each processor
  // total structure factor by summing over procs

  if (triclinic == 0)
    eik_dot_r();
  else
    eik_dot_r_triclinic();

  MPI_Allreduce(sfacrl,sfacrl_all,kcount,MPI_DOUBLE,MPI_SUM,world);
  MPI_Allreduce(sfacim,sfacim_all,kcount,MPI_DOUBLE,MPI_SUM,world);

  // K-space portion of electric field
  // double loop over K-vectors and local atoms
  // perform per-atom calculations if needed

  double **f = atom->f;
  double *q = source_array();
  int nlocal = atom->nlocal;
  const double qscale = qqrd2e * scale;

  if (!evflag_atom && !triclinic) {
    alignas(64) double ekx[EWALD_TILE], eky[EWALD_TILE], ekz[EWALD_TILE];
    alignas(64) double u_sp[EWALD_TILE], u_cp[EWALD_TILE], u_sm[EWALD_TILE], u_cm[EWALD_TILE];
    alignas(64) double z_sp[EWALD_TILE], z_cp[EWALD_TILE], z_sm[EWALD_TILE], z_cm[EWALD_TILE];

    const auto is_octant_group = [&](int idx, int kx_ref, int ky_ref,
                                     double gx_ref, double gy_ref) {
      if (idx + 3 >= kcount) return false;
      const int kz = kzvecs[idx];
      if (kz <= 0) return false;
      if (kxvecs[idx] != kx_ref || kyvecs[idx] != ky_ref) return false;
      if (kxvecs[idx + 1] != kx_ref || kyvecs[idx + 1] != -ky_ref || kzvecs[idx + 1] != kz)
        return false;
      if (kxvecs[idx + 2] != kx_ref || kyvecs[idx + 2] != ky_ref || kzvecs[idx + 2] != -kz)
        return false;
      if (kxvecs[idx + 3] != kx_ref || kyvecs[idx + 3] != -ky_ref || kzvecs[idx + 3] != -kz)
        return false;
      const double u = ug[idx];
      if (ug[idx + 1] != u || ug[idx + 2] != u || ug[idx + 3] != u) return false;
      const double egx = eg[idx][0];
      const double egy = eg[idx][1];
      const double egz = eg[idx][2];
      if (egx != gx_ref * u || egy != gy_ref * u) return false;
      return eg[idx + 1][0] == egx && eg[idx + 1][1] == -egy && eg[idx + 1][2] == egz &&
        eg[idx + 2][0] == egx && eg[idx + 2][1] == egy && eg[idx + 2][2] == -egz &&
        eg[idx + 3][0] == egx && eg[idx + 3][1] == -egy && eg[idx + 3][2] == -egz;
    };

    const auto is_pair_xy = [&](int idx, int kx_ref) {
      if (idx + 1 >= kcount) return false;
      const int ky = kyvecs[idx];
      return ky > 0 && kzvecs[idx] == 0 && kxvecs[idx] == kx_ref &&
        kxvecs[idx + 1] == kx_ref && kyvecs[idx + 1] == -ky && kzvecs[idx + 1] == 0 &&
        eg[idx][2] == 0.0 && eg[idx + 1][2] == 0.0 &&
        eg[idx + 1][0] == eg[idx][0] && eg[idx + 1][1] == -eg[idx][1];
    };

    const auto is_pair_yz = [&](int idx, int ky_ref) {
      if (idx + 1 >= kcount) return false;
      const int kz = kzvecs[idx];
      return kz > 0 && kxvecs[idx] == 0 && kyvecs[idx] == ky_ref &&
        kxvecs[idx + 1] == 0 && kyvecs[idx + 1] == ky_ref && kzvecs[idx + 1] == -kz &&
        eg[idx][0] == 0.0 && eg[idx + 1][0] == 0.0 &&
        eg[idx + 1][1] == eg[idx][1] && eg[idx + 1][2] == -eg[idx][2];
    };

    const auto is_pair_xz = [&](int idx, int kx_ref) {
      if (idx + 1 >= kcount) return false;
      const int kz = kzvecs[idx];
      return kz > 0 && kyvecs[idx] == 0 && kxvecs[idx] == kx_ref &&
        kxvecs[idx + 1] == kx_ref && kyvecs[idx + 1] == 0 && kzvecs[idx + 1] == -kz &&
        eg[idx][1] == 0.0 && eg[idx + 1][1] == 0.0 &&
        eg[idx + 1][0] == eg[idx][0] && eg[idx + 1][2] == -eg[idx][2];
    };

    for (int i0 = 0; i0 < nlocal; i0 += EWALD_TILE) {
      const int nt = MIN(EWALD_TILE, nlocal - i0);
      for (int t = 0; t < nt; t++) {
        ekx[t] = 0.0;
        eky[t] = 0.0;
        ekz[t] = 0.0;
      }

      k = 0;
      while (k < kcount) {
        const int kx = kxvecs[k];
        const int ky = kyvecs[k];
        const int kz = kzvecs[k];

        // 3D octant run: (kx, +/-ky, +/-kz) sharing (kx, ky)

        if (kx > 0 && ky > 0 && kz > 0) {
          const double gx = 2.0 * unitk[0] * kx;
          const double gy = 2.0 * unitk[1] * ky;
          if (is_octant_group(k, kx, ky, gx, gy)) {
            int k_end = k + 4;
            while (is_octant_group(k_end, kx, ky, gx, gy)) k_end += 4;

            const double *csx = cs[kx][0] + i0;
            const double *snx = sn[kx][0] + i0;
            const double *csy = cs[ky][1] + i0;
            const double *sny = sn[ky][1] + i0;

            for (int km = k; km < k_end; km += 4) {
              const int kz_m = kzvecs[km];
              const double u = ug[km];
              const double egz = eg[km][2];
              const double sr0 = sfacrl_all[km],     si0 = sfacim_all[km];
              const double sr1 = sfacrl_all[km + 1], si1 = sfacim_all[km + 1];
              const double sr2 = sfacrl_all[km + 2], si2 = sfacim_all[km + 2];
              const double sr3 = sfacrl_all[km + 3], si3 = sfacim_all[km + 3];

              const double sp02 = sr0 + sr2, sm02 = sr0 - sr2;
              const double ip02 = si0 + si2, im02 = si0 - si2;
              const double sp13 = sr1 + sr3, sm13 = sr1 - sr3;
              const double ip13 = si1 + si3, im13 = si1 - si3;

              const double a_sp = u * sp02,  b_sp = u * im02;
              const double c_cp = -u * ip02, d_cp = u * sm02;
              const double a_sm = u * sp13,  b_sm = u * im13;
              const double c_cm = -u * ip13, d_cm = u * sm13;

              const double za_sp = egz * sm02,  zb_sp = egz * ip02;
              const double zc_cp = -egz * im02, zd_cp = egz * sp02;
              const double za_sm = egz * sm13,  zb_sm = egz * ip13;
              const double zc_cm = -egz * im13, zd_cm = egz * sp13;

              const double *csz = cs[kz_m][2] + i0;
              const double *snz = sn[kz_m][2] + i0;

              if (km == k) {
                for (int t = 0; t < nt; t++) {
                  const double cz = csz[t];
                  const double sz = snz[t];
                  u_sp[t] = a_sp * cz + b_sp * sz;
                  u_cp[t] = c_cp * cz + d_cp * sz;
                  u_sm[t] = a_sm * cz + b_sm * sz;
                  u_cm[t] = c_cm * cz + d_cm * sz;
                  z_sp[t] = za_sp * cz + zb_sp * sz;
                  z_cp[t] = zc_cp * cz + zd_cp * sz;
                  z_sm[t] = za_sm * cz + zb_sm * sz;
                  z_cm[t] = zc_cm * cz + zd_cm * sz;
                }
              } else {
                for (int t = 0; t < nt; t++) {
                  const double cz = csz[t];
                  const double sz = snz[t];
                  u_sp[t] += a_sp * cz + b_sp * sz;
                  u_cp[t] += c_cp * cz + d_cp * sz;
                  u_sm[t] += a_sm * cz + b_sm * sz;
                  u_cm[t] += c_cm * cz + d_cm * sz;
                  z_sp[t] += za_sp * cz + zb_sp * sz;
                  z_cp[t] += zc_cp * cz + zd_cp * sz;
                  z_sm[t] += za_sm * cz + zb_sm * sz;
                  z_cm[t] += zc_cm * cz + zd_cm * sz;
                }
              }
            }

            for (int t = 0; t < nt; t++) {
              const double cc = csx[t] * csy[t];
              const double ss = snx[t] * sny[t];
              const double sc = snx[t] * csy[t];
              const double cs_ = csx[t] * sny[t];
              const double c_p = cc - ss;
              const double s_p = sc + cs_;
              const double c_m = cc + ss;
              const double s_m = sc - cs_;

              const double up = s_p * u_sp[t] + c_p * u_cp[t];
              const double um = s_m * u_sm[t] + c_m * u_cm[t];
              ekx[t] += gx * (up + um);
              eky[t] += gy * (up - um);
              ekz[t] += s_p * z_sp[t] + c_p * z_cp[t] + s_m * z_sm[t] + c_m * z_cm[t];
            }

            k = k_end;
            continue;
          }
        }

        // 2D plane runs: (kx, +/-ky, 0), (0, ky, +/-kz), (kx, 0, +/-kz)

        if (kx > 0 && is_pair_xy(k, kx)) {
          int k_end = k + 2;
          while (is_pair_xy(k_end, kx)) k_end += 2;
          ewald_accum_plane(nt, k, k_end, 1, i0, kyvecs, eg, 0, 1,
                            sfacrl_all, sfacim_all, cs, sn,
                            cs[kx][0] + i0, sn[kx][0] + i0, ekx, eky);
          k = k_end;
          continue;
        }

        if (ky > 0 && is_pair_yz(k, ky)) {
          int k_end = k + 2;
          while (is_pair_yz(k_end, ky)) k_end += 2;
          ewald_accum_plane(nt, k, k_end, 2, i0, kzvecs, eg, 1, 2,
                            sfacrl_all, sfacim_all, cs, sn,
                            cs[ky][1] + i0, sn[ky][1] + i0, eky, ekz);
          k = k_end;
          continue;
        }

        if (kx > 0 && is_pair_xz(k, kx)) {
          int k_end = k + 2;
          while (is_pair_xz(k_end, kx)) k_end += 2;
          ewald_accum_plane(nt, k, k_end, 2, i0, kzvecs, eg, 0, 2,
                            sfacrl_all, sfacim_all, cs, sn,
                            cs[kx][0] + i0, sn[kx][0] + i0, ekx, ekz);
          k = k_end;
          continue;
        }

        // 1D axis vectors

        const double sr = sfacrl_all[k];
        const double si = sfacim_all[k];
        if (ky == 0 && kz == 0) {
          const double a = eg[k][0] * sr;
          const double b = -eg[k][0] * si;
          const double *csx = cs[kx][0] + i0;
          const double *snx = sn[kx][0] + i0;
          for (int t = 0; t < nt; t++) ekx[t] += a * snx[t] + b * csx[t];
        } else if (kx == 0 && kz == 0) {
          const double a = eg[k][1] * sr;
          const double b = -eg[k][1] * si;
          const double *csy = cs[ky][1] + i0;
          const double *sny = sn[ky][1] + i0;
          for (int t = 0; t < nt; t++) eky[t] += a * sny[t] + b * csy[t];
        } else if (kx == 0 && ky == 0) {
          const double a = eg[k][2] * sr;
          const double b = -eg[k][2] * si;
          const double *csz = cs[kz][2] + i0;
          const double *snz = sn[kz][2] + i0;
          for (int t = 0; t < nt; t++) ekz[t] += a * snz[t] + b * csz[t];
        } else {
          // General fallback for any unpaired k-vector
          const double egx = eg[k][0], egy = eg[k][1], egz = eg[k][2];
          const double *csx = cs[kx][0] + i0;
          const double *snx = sn[kx][0] + i0;
          const double *csy = cs[ky][1] + i0;
          const double *sny = sn[ky][1] + i0;
          const double *csz = cs[kz][2] + i0;
          const double *snz = sn[kz][2] + i0;
          for (int t = 0; t < nt; t++) {
            const double cypz = csy[t] * csz[t] - sny[t] * snz[t];
            const double sypz = sny[t] * csz[t] + csy[t] * snz[t];
            const double exprl = csx[t] * cypz - snx[t] * sypz;
            const double expim = snx[t] * cypz + csx[t] * sypz;
            const double partial = expim * sr - exprl * si;
            ekx[t] += partial * egx;
            eky[t] += partial * egy;
            ekz[t] += partial * egz;
          }
        }
        k++;
      }

      // store E-field and convert to force

      if (slabflag != 2) {
        for (int t = 0; t < nt; t++) {
          const int ii = i0 + t;
          ek[ii][0] = ekx[t];
          ek[ii][1] = eky[t];
          ek[ii][2] = ekz[t];
          const double qf = qscale * q[ii];
          f[ii][0] += qf * ekx[t];
          f[ii][1] += qf * eky[t];
          f[ii][2] += qf * ekz[t];
        }
      } else {
        for (int t = 0; t < nt; t++) {
          const int ii = i0 + t;
          ek[ii][0] = ekx[t];
          ek[ii][1] = eky[t];
          ek[ii][2] = ekz[t];
          const double qf = qscale * q[ii];
          f[ii][0] += qf * ekx[t];
          f[ii][1] += qf * eky[t];
        }
      }
    }
  } else if (!evflag_atom) {
    // Triclinic without per-atom energy/virial: group consecutive k-vectors sharing (kx, ky)
    alignas(64) double ekx[EWALD_TILE], eky[EWALD_TILE], ekz[EWALD_TILE];
    alignas(64) double c_xy[EWALD_TILE], s_xy[EWALD_TILE];

    for (int i0 = 0; i0 < nlocal; i0 += EWALD_TILE) {
      const int nt = MIN(EWALD_TILE, nlocal - i0);
      for (int t = 0; t < nt; t++) {
        ekx[t] = 0.0;
        eky[t] = 0.0;
        ekz[t] = 0.0;
      }

      k = 0;
      while (k < kcount) {
        const int kx = kxvecs[k];
        const int ky = kyvecs[k];
        int k_end = k + 1;
        while (k_end < kcount && kxvecs[k_end] == kx && kyvecs[k_end] == ky) k_end++;

        const double *csx = cs[kx][0] + i0;
        const double *snx = sn[kx][0] + i0;
        const double *csy = cs[ky][1] + i0;
        const double *sny = sn[ky][1] + i0;
        for (int t = 0; t < nt; t++) {
          c_xy[t] = csx[t] * csy[t] - snx[t] * sny[t];
          s_xy[t] = snx[t] * csy[t] + csx[t] * sny[t];
        }

        for (int km = k; km < k_end; km++) {
          const int kz = kzvecs[km];
          const double sr = sfacrl_all[km];
          const double si = sfacim_all[km];
          const double egx = eg[km][0], egy = eg[km][1], egz = eg[km][2];
          const double *csz = cs[kz][2] + i0;
          const double *snz = sn[kz][2] + i0;
          for (int t = 0; t < nt; t++) {
            const double cz = csz[t];
            const double sz = snz[t];
            const double exprl = c_xy[t] * cz - s_xy[t] * sz;
            const double expim = s_xy[t] * cz + c_xy[t] * sz;
            const double partial = expim * sr - exprl * si;
            ekx[t] += partial * egx;
            eky[t] += partial * egy;
            ekz[t] += partial * egz;
          }
        }
        k = k_end;
      }

      if (slabflag != 2) {
        for (int t = 0; t < nt; t++) {
          const int ii = i0 + t;
          ek[ii][0] = ekx[t];
          ek[ii][1] = eky[t];
          ek[ii][2] = ekz[t];
          const double qf = qscale * q[ii];
          f[ii][0] += qf * ekx[t];
          f[ii][1] += qf * eky[t];
          f[ii][2] += qf * ekz[t];
        }
      } else {
        for (int t = 0; t < nt; t++) {
          const int ii = i0 + t;
          ek[ii][0] = ekx[t];
          ek[ii][1] = eky[t];
          ek[ii][2] = ekz[t];
          const double qf = qscale * q[ii];
          f[ii][0] += qf * ekx[t];
          f[ii][1] += qf * eky[t];
        }
      }
    }
  } else {
    // Per-atom energy and/or virial requested

    for (i = 0; i < nlocal; i++) {
      ek[i][0] = 0.0;
      ek[i][1] = 0.0;
      ek[i][2] = 0.0;
    }

    for (k = 0; k < kcount; k++) {
      const int kx = kxvecs[k];
      const int ky = kyvecs[k];
      const int kz = kzvecs[k];
      const double sr = sfacrl_all[k];
      const double si = sfacim_all[k];
      const double egx = eg[k][0], egy = eg[k][1], egz = eg[k][2];
      const double uk = ug[k];
      const double *csx = cs[kx][0];
      const double *snx = sn[kx][0];
      const double *csy = cs[ky][1];
      const double *sny = sn[ky][1];
      const double *csz = cs[kz][2];
      const double *snz = sn[kz][2];

      if (eflag_atom && vflag_atom) {
        const double uv0 = uk * vg[k][0], uv1 = uk * vg[k][1], uv2 = uk * vg[k][2];
        const double uv3 = uk * vg[k][3], uv4 = uk * vg[k][4], uv5 = uk * vg[k][5];
        for (i = 0; i < nlocal; i++) {
          const double cypz = csy[i] * csz[i] - sny[i] * snz[i];
          const double sypz = sny[i] * csz[i] + csy[i] * snz[i];
          const double exprl = csx[i] * cypz - snx[i] * sypz;
          const double expim = snx[i] * cypz + csx[i] * sypz;
          const double partial = expim * sr - exprl * si;
          ek[i][0] += partial * egx;
          ek[i][1] += partial * egy;
          ek[i][2] += partial * egz;
          const double partial_peratom = exprl * sr + expim * si;
          eatom[i] += q[i] * uk * partial_peratom;
          vatom[i][0] += uv0 * partial_peratom;
          vatom[i][1] += uv1 * partial_peratom;
          vatom[i][2] += uv2 * partial_peratom;
          vatom[i][3] += uv3 * partial_peratom;
          vatom[i][4] += uv4 * partial_peratom;
          vatom[i][5] += uv5 * partial_peratom;
        }
      } else if (eflag_atom) {
        for (i = 0; i < nlocal; i++) {
          const double cypz = csy[i] * csz[i] - sny[i] * snz[i];
          const double sypz = sny[i] * csz[i] + csy[i] * snz[i];
          const double exprl = csx[i] * cypz - snx[i] * sypz;
          const double expim = snx[i] * cypz + csx[i] * sypz;
          const double partial = expim * sr - exprl * si;
          ek[i][0] += partial * egx;
          ek[i][1] += partial * egy;
          ek[i][2] += partial * egz;
          eatom[i] += q[i] * uk * (exprl * sr + expim * si);
        }
      } else {
        const double uv0 = uk * vg[k][0], uv1 = uk * vg[k][1], uv2 = uk * vg[k][2];
        const double uv3 = uk * vg[k][3], uv4 = uk * vg[k][4], uv5 = uk * vg[k][5];
        for (i = 0; i < nlocal; i++) {
          const double cypz = csy[i] * csz[i] - sny[i] * snz[i];
          const double sypz = sny[i] * csz[i] + csy[i] * snz[i];
          const double exprl = csx[i] * cypz - snx[i] * sypz;
          const double expim = snx[i] * cypz + csx[i] * sypz;
          const double partial = expim * sr - exprl * si;
          ek[i][0] += partial * egx;
          ek[i][1] += partial * egy;
          ek[i][2] += partial * egz;
          const double partial_peratom = exprl * sr + expim * si;
          vatom[i][0] += uv0 * partial_peratom;
          vatom[i][1] += uv1 * partial_peratom;
          vatom[i][2] += uv2 * partial_peratom;
          vatom[i][3] += uv3 * partial_peratom;
          vatom[i][4] += uv4 * partial_peratom;
          vatom[i][5] += uv5 * partial_peratom;
        }
      }
    }

    // convert E-field to force

    for (i = 0; i < nlocal; i++) {
      f[i][0] += qscale * q[i] * ek[i][0];
      f[i][1] += qscale * q[i] * ek[i][1];
      if (slabflag != 2) f[i][2] += qscale * q[i] * ek[i][2];
    }
  }

  // sum global energy across Kspace vevs and add in volume-dependent term

  if (eflag_global) {
    for (k = 0; k < kcount; k++)
      energy += ug[k] * (sfacrl_all[k]*sfacrl_all[k] +
                         sfacim_all[k]*sfacim_all[k]);

    energy -= g_ewald*qsqsum/MY_PIS +
      MY_PI2*qsum*qsum / (g_ewald*g_ewald*volume);
    energy *= qscale;
  }

  // global virial

  if (vflag_global) {
    double uk;
    for (k = 0; k < kcount; k++) {
      uk = ug[k] * (sfacrl_all[k]*sfacrl_all[k] + sfacim_all[k]*sfacim_all[k]);
      for (j = 0; j < 6; j++) virial[j] += uk*vg[k][j];
    }
    for (j = 0; j < 6; j++) virial[j] *= qscale;
  }

  // per-atom energy/virial
  // energy includes self-energy correction

  if (evflag_atom) {
    if (eflag_atom) {
      for (i = 0; i < nlocal; i++) {
        eatom[i] -= g_ewald*q[i]*q[i]/MY_PIS + MY_PI2*q[i]*qsum /
          (g_ewald*g_ewald*volume);
        eatom[i] *= qscale;
      }
    }

    if (vflag_atom)
      for (i = 0; i < nlocal; i++)
        for (j = 0; j < 6; j++) vatom[i][j] *= q[i]*qscale;
  }

  // 2d slab correction

  if (slabflag == 1) slabcorr();
}

/* ---------------------------------------------------------------------- */

void Ewald::eik_dot_r()
{
  int i, k, l, m, n, ic;
  double cstr1, sstr1;
  double sqk;

  double **x = atom->x;
  double *q = source_array();
  int nlocal = atom->nlocal;

  alignas(64) double qc_p[EWALD_TILE], qs_p[EWALD_TILE], qc_m[EWALD_TILE], qs_m[EWALD_TILE];

  n = 0;

  // (k,0,0), (0,l,0), (0,0,m)

  for (ic = 0; ic < 3; ic++) {
    sqk = unitk[ic] * unitk[ic];
    if (sqk <= gsqmx) {
      double *cs0 = cs[0][ic];
      double *sn0 = sn[0][ic];
      double *cs1 = cs[1][ic];
      double *sn1 = sn[1][ic];
      double *csm1 = cs[-1][ic];
      double *snm1 = sn[-1][ic];
      const double uk = unitk[ic];
      cstr1 = 0.0;
      sstr1 = 0.0;
      for (i = 0; i < nlocal; i++) {
        cs0[i] = 1.0;
        sn0[i] = 0.0;
        const double arg = uk * x[i][ic];
        const double c1 = cos(arg);
        const double s1 = sin(arg);
        cs1[i] = c1;
        sn1[i] = s1;
        csm1[i] = c1;
        snm1[i] = -s1;
        cstr1 += q[i] * c1;
        sstr1 += q[i] * s1;
      }
      sfacrl[n] = cstr1;
      sfacim[n++] = sstr1;
    }
  }

  for (m = 2; m <= kmax; m++) {
    for (ic = 0; ic < 3; ic++) {
      sqk = m * unitk[ic] * m * unitk[ic];
      if (sqk <= gsqmx) {
        double *csm = cs[m][ic];
        double *snm = sn[m][ic];
        double *csnm = cs[-m][ic];
        double *snnm = sn[-m][ic];
        const double *csmp = cs[m - 1][ic];
        const double *snmp = sn[m - 1][ic];
        const double *cs1 = cs[1][ic];
        const double *sn1 = sn[1][ic];
        cstr1 = 0.0;
        sstr1 = 0.0;
        for (i = 0; i < nlocal; i++) {
          const double cm = csmp[i] * cs1[i] - snmp[i] * sn1[i];
          const double sm = snmp[i] * cs1[i] + csmp[i] * sn1[i];
          csm[i] = cm;
          snm[i] = sm;
          csnm[i] = cm;
          snnm[i] = -sm;
          cstr1 += q[i] * cm;
          sstr1 += q[i] * sm;
        }
        sfacrl[n] = cstr1;
        sfacim[n++] = sstr1;
      }
    }
  }

  // 2D planes helper: (a, +/-b) along dims (dim_a, dim_b)

  const auto eik_plane_2d = [&](int dim_a, int kmax_a, int dim_b, int kmax_b) {
    const double ua = unitk[dim_a];
    const double ub = unitk[dim_b];
    for (int ka = 1; ka <= kmax_a; ka++) {
      const double sqk_a = (ka * ua) * (ka * ua);
      int kb_hi = 0;
      for (int kb = 1; kb <= kmax_b; kb++) {
        if (sqk_a + (kb * ub) * (kb * ub) <= gsqmx) kb_hi = kb;
        else break;
      }
      if (kb_hi == 0) continue;

      for (int nb = n; nb < n + 2 * kb_hi; nb++) {
        sfacrl[nb] = 0.0;
        sfacim[nb] = 0.0;
      }

      for (int i0 = 0; i0 < nlocal; i0 += EWALD_TILE) {
        const int nt = MIN(EWALD_TILE, nlocal - i0);
        const double *csa = cs[ka][dim_a] + i0;
        const double *sna = sn[ka][dim_a] + i0;
        const double *qi = q + i0;
        for (int t = 0; t < nt; t++) {
          qc_p[t] = qi[t] * csa[t];
          qs_p[t] = qi[t] * sna[t];
        }
        for (int kb = 1; kb <= kb_hi; kb++) {
          double cc, ss, sc, cs_;
          ewald_dot_2d(nt, qc_p, qs_p, cs[kb][dim_b] + i0, sn[kb][dim_b] + i0,
                       cc, ss, sc, cs_);
          const int nb = n + 2 * (kb - 1);
          sfacrl[nb] += cc - ss;
          sfacim[nb] += sc + cs_;
          sfacrl[nb + 1] += cc + ss;
          sfacim[nb + 1] += sc - cs_;
        }
      }
      n += 2 * kb_hi;
    }
  };

  // 1 = (k,l,0), 2 = (k,-l,0)
  eik_plane_2d(0, kxmax, 1, kymax);

  // 1 = (0,l,m), 2 = (0,l,-m)
  eik_plane_2d(1, kymax, 2, kzmax);

  // 1 = (k,0,m), 2 = (k,0,-m)
  eik_plane_2d(0, kxmax, 2, kzmax);

  // 1 = (k,l,m), 2 = (k,-l,m), 3 = (k,l,-m), 4 = (k,-l,-m)

  for (k = 1; k <= kxmax; k++) {
    const double sqk_x = (k * unitk[0]) * (k * unitk[0]);
    for (l = 1; l <= kymax; l++) {
      const double sqk_xy = sqk_x + (l * unitk[1]) * (l * unitk[1]);
      int m_hi = 0;
      for (m = 1; m <= kzmax; m++) {
        if (sqk_xy + (m * unitk[2]) * (m * unitk[2]) <= gsqmx) m_hi = m;
        else break;
      }
      if (m_hi == 0) continue;

      for (int nm = n; nm < n + 4 * m_hi; nm++) {
        sfacrl[nm] = 0.0;
        sfacim[nm] = 0.0;
      }

      for (int i0 = 0; i0 < nlocal; i0 += EWALD_TILE) {
        const int nt = MIN(EWALD_TILE, nlocal - i0);
        const double *csx = cs[k][0] + i0;
        const double *snx = sn[k][0] + i0;
        const double *csy = cs[l][1] + i0;
        const double *sny = sn[l][1] + i0;
        const double *qi = q + i0;
        for (int t = 0; t < nt; t++) {
          const double qv = qi[t];
          const double cc = csx[t] * csy[t];
          const double ss = snx[t] * sny[t];
          const double sc = snx[t] * csy[t];
          const double cs_ = csx[t] * sny[t];
          qc_p[t] = qv * (cc - ss);
          qs_p[t] = qv * (sc + cs_);
          qc_m[t] = qv * (cc + ss);
          qs_m[t] = qv * (sc - cs_);
        }

        for (m = 1; m <= m_hi; m++) {
          double cc_p, ss_p, sc_p, cs_p, cc_m, ss_m, sc_m, cs_m;
          ewald_dot_3d(nt, qc_p, qs_p, qc_m, qs_m,
                       cs[m][2] + i0, sn[m][2] + i0,
                       cc_p, ss_p, sc_p, cs_p, cc_m, ss_m, sc_m, cs_m);
          const int nm = n + 4 * (m - 1);
          sfacrl[nm] += cc_p - ss_p;
          sfacim[nm] += sc_p + cs_p;
          sfacrl[nm + 1] += cc_m - ss_m;
          sfacim[nm + 1] += sc_m + cs_m;
          sfacrl[nm + 2] += cc_p + ss_p;
          sfacim[nm + 2] += sc_p - cs_p;
          sfacrl[nm + 3] += cc_m + ss_m;
          sfacim[nm + 3] += sc_m - cs_m;
        }
      }
      n += 4 * m_hi;
    }
  }
}

/* ---------------------------------------------------------------------- */

void Ewald::eik_dot_r_triclinic()
{
  int i, k, l, m, n, ic;
  double sqk;

  double **x = atom->x;
  double *q = source_array();
  int nlocal = atom->nlocal;

  double unitk_lamda[3];

  int max_kvecs[3];
  max_kvecs[0] = kxmax;
  max_kvecs[1] = kymax;
  max_kvecs[2] = kzmax;

  // (k,0,0), (0,l,0), (0,0,m)

  for (ic = 0; ic < 3; ic++) {
    unitk_lamda[0] = 0.0;
    unitk_lamda[1] = 0.0;
    unitk_lamda[2] = 0.0;
    unitk_lamda[ic] = 2.0 * MY_PI;
    x2lamdaT(&unitk_lamda[0], &unitk_lamda[0]);
    sqk = unitk_lamda[ic] * unitk_lamda[ic];
    if (sqk <= gsqmx) {
      double *cs0 = cs[0][ic];
      double *sn0 = sn[0][ic];
      double *cs1 = cs[1][ic];
      double *sn1 = sn[1][ic];
      double *csm1 = cs[-1][ic];
      double *snm1 = sn[-1][ic];
      const double u0 = unitk_lamda[0], u1 = unitk_lamda[1], u2 = unitk_lamda[2];
      for (i = 0; i < nlocal; i++) {
        cs0[i] = 1.0;
        sn0[i] = 0.0;
        const double arg = u0 * x[i][0] + u1 * x[i][1] + u2 * x[i][2];
        const double c1 = cos(arg);
        const double s1 = sin(arg);
        cs1[i] = c1;
        sn1[i] = s1;
        csm1[i] = c1;
        snm1[i] = -s1;
      }
    }
  }

  for (ic = 0; ic < 3; ic++) {
    const double *cs1 = cs[1][ic];
    const double *sn1 = sn[1][ic];
    for (m = 2; m <= max_kvecs[ic]; m++) {
      double *csm = cs[m][ic];
      double *snm = sn[m][ic];
      double *csnm = cs[-m][ic];
      double *snnm = sn[-m][ic];
      const double *csmp = cs[m - 1][ic];
      const double *snmp = sn[m - 1][ic];
      for (i = 0; i < nlocal; i++) {
        const double cm = csmp[i] * cs1[i] - snmp[i] * sn1[i];
        const double sm = snmp[i] * cs1[i] + csmp[i] * sn1[i];
        csm[i] = cm;
        snm[i] = sm;
        csnm[i] = cm;
        snnm[i] = -sm;
      }
    }
  }

  alignas(64) double qc_xy[EWALD_TILE], qs_xy[EWALD_TILE];

  n = 0;
  while (n < kcount) {
    k = kxvecs[n];
    l = kyvecs[n];
    int n_end = n + 1;
    while (n_end < kcount && kxvecs[n_end] == k && kyvecs[n_end] == l) n_end++;

    for (int nn = n; nn < n_end; nn++) {
      sfacrl[nn] = 0.0;
      sfacim[nn] = 0.0;
    }

    for (int i0 = 0; i0 < nlocal; i0 += EWALD_TILE) {
      const int nt = MIN(EWALD_TILE, nlocal - i0);
      const double *csx = cs[k][0] + i0;
      const double *snx = sn[k][0] + i0;
      const double *csy = cs[l][1] + i0;
      const double *sny = sn[l][1] + i0;
      const double *qi = q + i0;
      for (int t = 0; t < nt; t++) {
        const double qv = qi[t];
        qc_xy[t] = qv * (csx[t] * csy[t] - snx[t] * sny[t]);
        qs_xy[t] = qv * (snx[t] * csy[t] + csx[t] * sny[t]);
      }
      for (int nn = n; nn < n_end; nn++) {
        m = kzvecs[nn];
        double cc, ss, sc, cs_;
        ewald_dot_2d(nt, qc_xy, qs_xy, cs[m][2] + i0, sn[m][2] + i0, cc, ss, sc, cs_);
        sfacrl[nn] += cc - ss;
        sfacim[nn] += sc + cs_;
      }
    }
    n = n_end;
  }
}

/* ----------------------------------------------------------------------
   pre-compute coefficients for each Ewald K-vector
------------------------------------------------------------------------- */

void Ewald::coeffs()
{
  int k,l,m;
  double sqk,vterm;

  double g_ewald_sq_inv = 1.0 / (g_ewald*g_ewald);
  double preu = 4.0*MY_PI/volume;

  kcount = 0;

  // (k,0,0), (0,l,0), (0,0,m)

  for (m = 1; m <= kmax; m++) {
    sqk = (m*unitk[0]) * (m*unitk[0]);
    if (sqk <= gsqmx) {
      kxvecs[kcount] = m;
      kyvecs[kcount] = 0;
      kzvecs[kcount] = 0;
      ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
      eg[kcount][0] = 2.0*unitk[0]*m*ug[kcount];
      eg[kcount][1] = 0.0;
      eg[kcount][2] = 0.0;
      vterm = -2.0*(1.0/sqk + 0.25*g_ewald_sq_inv);
      vg[kcount][0] = 1.0 + vterm*(unitk[0]*m)*(unitk[0]*m);
      vg[kcount][1] = 1.0;
      vg[kcount][2] = 1.0;
      vg[kcount][3] = 0.0;
      vg[kcount][4] = 0.0;
      vg[kcount][5] = 0.0;
      kcount++;
    }
    sqk = (m*unitk[1]) * (m*unitk[1]);
    if (sqk <= gsqmx) {
      kxvecs[kcount] = 0;
      kyvecs[kcount] = m;
      kzvecs[kcount] = 0;
      ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
      eg[kcount][0] = 0.0;
      eg[kcount][1] = 2.0*unitk[1]*m*ug[kcount];
      eg[kcount][2] = 0.0;
      vterm = -2.0*(1.0/sqk + 0.25*g_ewald_sq_inv);
      vg[kcount][0] = 1.0;
      vg[kcount][1] = 1.0 + vterm*(unitk[1]*m)*(unitk[1]*m);
      vg[kcount][2] = 1.0;
      vg[kcount][3] = 0.0;
      vg[kcount][4] = 0.0;
      vg[kcount][5] = 0.0;
      kcount++;
    }
    sqk = (m*unitk[2]) * (m*unitk[2]);
    if (sqk <= gsqmx) {
      kxvecs[kcount] = 0;
      kyvecs[kcount] = 0;
      kzvecs[kcount] = m;
      ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
      eg[kcount][0] = 0.0;
      eg[kcount][1] = 0.0;
      eg[kcount][2] = 2.0*unitk[2]*m*ug[kcount];
      vterm = -2.0*(1.0/sqk + 0.25*g_ewald_sq_inv);
      vg[kcount][0] = 1.0;
      vg[kcount][1] = 1.0;
      vg[kcount][2] = 1.0 + vterm*(unitk[2]*m)*(unitk[2]*m);
      vg[kcount][3] = 0.0;
      vg[kcount][4] = 0.0;
      vg[kcount][5] = 0.0;
      kcount++;
    }
  }

  // 1 = (k,l,0), 2 = (k,-l,0)

  for (k = 1; k <= kxmax; k++) {
    for (l = 1; l <= kymax; l++) {
      sqk = (unitk[0]*k) * (unitk[0]*k) + (unitk[1]*l) * (unitk[1]*l);
      if (sqk <= gsqmx) {
        kxvecs[kcount] = k;
        kyvecs[kcount] = l;
        kzvecs[kcount] = 0;
        ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
        eg[kcount][0] = 2.0*unitk[0]*k*ug[kcount];
        eg[kcount][1] = 2.0*unitk[1]*l*ug[kcount];
        eg[kcount][2] = 0.0;
        vterm = -2.0*(1.0/sqk + 0.25*g_ewald_sq_inv);
        vg[kcount][0] = 1.0 + vterm*(unitk[0]*k)*(unitk[0]*k);
        vg[kcount][1] = 1.0 + vterm*(unitk[1]*l)*(unitk[1]*l);
        vg[kcount][2] = 1.0;
        vg[kcount][3] = vterm*unitk[0]*k*unitk[1]*l;
        vg[kcount][4] = 0.0;
        vg[kcount][5] = 0.0;
        kcount++;

        kxvecs[kcount] = k;
        kyvecs[kcount] = -l;
        kzvecs[kcount] = 0;
        ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
        eg[kcount][0] = 2.0*unitk[0]*k*ug[kcount];
        eg[kcount][1] = -2.0*unitk[1]*l*ug[kcount];
        eg[kcount][2] = 0.0;
        vg[kcount][0] = 1.0 + vterm*(unitk[0]*k)*(unitk[0]*k);
        vg[kcount][1] = 1.0 + vterm*(unitk[1]*l)*(unitk[1]*l);
        vg[kcount][2] = 1.0;
        vg[kcount][3] = -vterm*unitk[0]*k*unitk[1]*l;
        vg[kcount][4] = 0.0;
        vg[kcount][5] = 0.0;
        kcount++;
      }
    }
  }

  // 1 = (0,l,m), 2 = (0,l,-m)

  for (l = 1; l <= kymax; l++) {
    for (m = 1; m <= kzmax; m++) {
      sqk = (unitk[1]*l) * (unitk[1]*l) + (unitk[2]*m) * (unitk[2]*m);
      if (sqk <= gsqmx) {
        kxvecs[kcount] = 0;
        kyvecs[kcount] = l;
        kzvecs[kcount] = m;
        ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
        eg[kcount][0] =  0.0;
        eg[kcount][1] =  2.0*unitk[1]*l*ug[kcount];
        eg[kcount][2] =  2.0*unitk[2]*m*ug[kcount];
        vterm = -2.0*(1.0/sqk + 0.25*g_ewald_sq_inv);
        vg[kcount][0] = 1.0;
        vg[kcount][1] = 1.0 + vterm*(unitk[1]*l)*(unitk[1]*l);
        vg[kcount][2] = 1.0 + vterm*(unitk[2]*m)*(unitk[2]*m);
        vg[kcount][3] = 0.0;
        vg[kcount][4] = 0.0;
        vg[kcount][5] = vterm*unitk[1]*l*unitk[2]*m;
        kcount++;

        kxvecs[kcount] = 0;
        kyvecs[kcount] = l;
        kzvecs[kcount] = -m;
        ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
        eg[kcount][0] =  0.0;
        eg[kcount][1] =  2.0*unitk[1]*l*ug[kcount];
        eg[kcount][2] = -2.0*unitk[2]*m*ug[kcount];
        vg[kcount][0] = 1.0;
        vg[kcount][1] = 1.0 + vterm*(unitk[1]*l)*(unitk[1]*l);
        vg[kcount][2] = 1.0 + vterm*(unitk[2]*m)*(unitk[2]*m);
        vg[kcount][3] = 0.0;
        vg[kcount][4] = 0.0;
        vg[kcount][5] = -vterm*unitk[1]*l*unitk[2]*m;
        kcount++;
      }
    }
  }

  // 1 = (k,0,m), 2 = (k,0,-m)

  for (k = 1; k <= kxmax; k++) {
    for (m = 1; m <= kzmax; m++) {
      sqk = (unitk[0]*k) * (unitk[0]*k) + (unitk[2]*m) * (unitk[2]*m);
      if (sqk <= gsqmx) {
        kxvecs[kcount] = k;
        kyvecs[kcount] = 0;
        kzvecs[kcount] = m;
        ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
        eg[kcount][0] =  2.0*unitk[0]*k*ug[kcount];
        eg[kcount][1] =  0.0;
        eg[kcount][2] =  2.0*unitk[2]*m*ug[kcount];
        vterm = -2.0*(1.0/sqk + 0.25*g_ewald_sq_inv);
        vg[kcount][0] = 1.0 + vterm*(unitk[0]*k)*(unitk[0]*k);
        vg[kcount][1] = 1.0;
        vg[kcount][2] = 1.0 + vterm*(unitk[2]*m)*(unitk[2]*m);
        vg[kcount][3] = 0.0;
        vg[kcount][4] = vterm*unitk[0]*k*unitk[2]*m;
        vg[kcount][5] = 0.0;
        kcount++;

        kxvecs[kcount] = k;
        kyvecs[kcount] = 0;
        kzvecs[kcount] = -m;
        ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
        eg[kcount][0] =  2.0*unitk[0]*k*ug[kcount];
        eg[kcount][1] =  0.0;
        eg[kcount][2] = -2.0*unitk[2]*m*ug[kcount];
        vg[kcount][0] = 1.0 + vterm*(unitk[0]*k)*(unitk[0]*k);
        vg[kcount][1] = 1.0;
        vg[kcount][2] = 1.0 + vterm*(unitk[2]*m)*(unitk[2]*m);
        vg[kcount][3] = 0.0;
        vg[kcount][4] = -vterm*unitk[0]*k*unitk[2]*m;
        vg[kcount][5] = 0.0;
        kcount++;
      }
    }
  }

  // 1 = (k,l,m), 2 = (k,-l,m), 3 = (k,l,-m), 4 = (k,-l,-m)

  for (k = 1; k <= kxmax; k++) {
    for (l = 1; l <= kymax; l++) {
      for (m = 1; m <= kzmax; m++) {
        sqk = (unitk[0]*k) * (unitk[0]*k) + (unitk[1]*l) * (unitk[1]*l) +
          (unitk[2]*m) * (unitk[2]*m);
        if (sqk <= gsqmx) {
          kxvecs[kcount] = k;
          kyvecs[kcount] = l;
          kzvecs[kcount] = m;
          ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
          eg[kcount][0] = 2.0*unitk[0]*k*ug[kcount];
          eg[kcount][1] = 2.0*unitk[1]*l*ug[kcount];
          eg[kcount][2] = 2.0*unitk[2]*m*ug[kcount];
          vterm = -2.0*(1.0/sqk + 0.25*g_ewald_sq_inv);
          vg[kcount][0] = 1.0 + vterm*(unitk[0]*k)*(unitk[0]*k);
          vg[kcount][1] = 1.0 + vterm*(unitk[1]*l)*(unitk[1]*l);
          vg[kcount][2] = 1.0 + vterm*(unitk[2]*m)*(unitk[2]*m);
          vg[kcount][3] = vterm*unitk[0]*k*unitk[1]*l;
          vg[kcount][4] = vterm*unitk[0]*k*unitk[2]*m;
          vg[kcount][5] = vterm*unitk[1]*l*unitk[2]*m;
          kcount++;

          kxvecs[kcount] = k;
          kyvecs[kcount] = -l;
          kzvecs[kcount] = m;
          ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
          eg[kcount][0] = 2.0*unitk[0]*k*ug[kcount];
          eg[kcount][1] = -2.0*unitk[1]*l*ug[kcount];
          eg[kcount][2] = 2.0*unitk[2]*m*ug[kcount];
          vg[kcount][0] = 1.0 + vterm*(unitk[0]*k)*(unitk[0]*k);
          vg[kcount][1] = 1.0 + vterm*(unitk[1]*l)*(unitk[1]*l);
          vg[kcount][2] = 1.0 + vterm*(unitk[2]*m)*(unitk[2]*m);
          vg[kcount][3] = -vterm*unitk[0]*k*unitk[1]*l;
          vg[kcount][4] = vterm*unitk[0]*k*unitk[2]*m;
          vg[kcount][5] = -vterm*unitk[1]*l*unitk[2]*m;
          kcount++;

          kxvecs[kcount] = k;
          kyvecs[kcount] = l;
          kzvecs[kcount] = -m;
          ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
          eg[kcount][0] = 2.0*unitk[0]*k*ug[kcount];
          eg[kcount][1] = 2.0*unitk[1]*l*ug[kcount];
          eg[kcount][2] = -2.0*unitk[2]*m*ug[kcount];
          vg[kcount][0] = 1.0 + vterm*(unitk[0]*k)*(unitk[0]*k);
          vg[kcount][1] = 1.0 + vterm*(unitk[1]*l)*(unitk[1]*l);
          vg[kcount][2] = 1.0 + vterm*(unitk[2]*m)*(unitk[2]*m);
          vg[kcount][3] = vterm*unitk[0]*k*unitk[1]*l;
          vg[kcount][4] = -vterm*unitk[0]*k*unitk[2]*m;
          vg[kcount][5] = -vterm*unitk[1]*l*unitk[2]*m;
          kcount++;

          kxvecs[kcount] = k;
          kyvecs[kcount] = -l;
          kzvecs[kcount] = -m;
          ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
          eg[kcount][0] = 2.0*unitk[0]*k*ug[kcount];
          eg[kcount][1] = -2.0*unitk[1]*l*ug[kcount];
          eg[kcount][2] = -2.0*unitk[2]*m*ug[kcount];
          vg[kcount][0] = 1.0 + vterm*(unitk[0]*k)*(unitk[0]*k);
          vg[kcount][1] = 1.0 + vterm*(unitk[1]*l)*(unitk[1]*l);
          vg[kcount][2] = 1.0 + vterm*(unitk[2]*m)*(unitk[2]*m);
          vg[kcount][3] = -vterm*unitk[0]*k*unitk[1]*l;
          vg[kcount][4] = -vterm*unitk[0]*k*unitk[2]*m;
          vg[kcount][5] = vterm*unitk[1]*l*unitk[2]*m;
          kcount++;
        }
      }
    }
  }
}

/* ----------------------------------------------------------------------
   pre-compute coefficients for each Ewald K-vector for a triclinic
   system
------------------------------------------------------------------------- */

void Ewald::coeffs_triclinic()
{
  int k,l,m;
  double sqk,vterm;

  double g_ewald_sq_inv = 1.0 / (g_ewald*g_ewald);
  double preu = 4.0*MY_PI/volume;

  double unitk_lamda[3];

  kcount = 0;

  // 1 = (k,l,m), 2 = (k,-l,m), 3 = (k,l,-m), 4 = (k,-l,-m)

  for (k = 1; k <= kxmax; k++) {
    for (l = -kymax; l <= kymax; l++) {
      for (m = -kzmax; m <= kzmax; m++) {
        unitk_lamda[0] = 2.0*MY_PI*k;
        unitk_lamda[1] = 2.0*MY_PI*l;
        unitk_lamda[2] = 2.0*MY_PI*m;
        x2lamdaT(&unitk_lamda[0],&unitk_lamda[0]);
        sqk = unitk_lamda[0]*unitk_lamda[0] + unitk_lamda[1]*unitk_lamda[1] +
          unitk_lamda[2]*unitk_lamda[2];
        if (sqk <= gsqmx) {
          kxvecs[kcount] = k;
          kyvecs[kcount] = l;
          kzvecs[kcount] = m;
          ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
          eg[kcount][0] = 2.0*unitk_lamda[0]*ug[kcount];
          eg[kcount][1] = 2.0*unitk_lamda[1]*ug[kcount];
          eg[kcount][2] = 2.0*unitk_lamda[2]*ug[kcount];
          vterm = -2.0*(1.0/sqk + 0.25*g_ewald_sq_inv);
          vg[kcount][0] = 1.0 + vterm*unitk_lamda[0]*unitk_lamda[0];
          vg[kcount][1] = 1.0 + vterm*unitk_lamda[1]*unitk_lamda[1];
          vg[kcount][2] = 1.0 + vterm*unitk_lamda[2]*unitk_lamda[2];
          vg[kcount][3] = vterm*unitk_lamda[0]*unitk_lamda[1];
          vg[kcount][4] = vterm*unitk_lamda[0]*unitk_lamda[2];
          vg[kcount][5] = vterm*unitk_lamda[1]*unitk_lamda[2];
          kcount++;
        }
      }
    }
  }

  // 1 = (0,l,m), 2 = (0,l,-m)

  for (l = 1; l <= kymax; l++) {
    for (m = -kzmax; m <= kzmax; m++) {
      unitk_lamda[0] = 0.0;
      unitk_lamda[1] = 2.0*MY_PI*l;
      unitk_lamda[2] = 2.0*MY_PI*m;
      x2lamdaT(&unitk_lamda[0],&unitk_lamda[0]);
      sqk = unitk_lamda[1]*unitk_lamda[1] + unitk_lamda[2]*unitk_lamda[2];
      if (sqk <= gsqmx) {
        kxvecs[kcount] = 0;
        kyvecs[kcount] = l;
        kzvecs[kcount] = m;
        ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
        eg[kcount][0] =  0.0;
        eg[kcount][1] =  2.0*unitk_lamda[1]*ug[kcount];
        eg[kcount][2] =  2.0*unitk_lamda[2]*ug[kcount];
        vterm = -2.0*(1.0/sqk + 0.25*g_ewald_sq_inv);
        vg[kcount][0] = 1.0;
        vg[kcount][1] = 1.0 + vterm*unitk_lamda[1]*unitk_lamda[1];
        vg[kcount][2] = 1.0 + vterm*unitk_lamda[2]*unitk_lamda[2];
        vg[kcount][3] = 0.0;
        vg[kcount][4] = 0.0;
        vg[kcount][5] = vterm*unitk_lamda[1]*unitk_lamda[2];
        kcount++;
      }
    }
  }

  // (0,0,m)

  for (m = 1; m <= kmax; m++) {
    unitk_lamda[0] = 0.0;
    unitk_lamda[1] = 0.0;
    unitk_lamda[2] = 2.0*MY_PI*m;
    x2lamdaT(&unitk_lamda[0],&unitk_lamda[0]);
    sqk = unitk_lamda[2]*unitk_lamda[2];
    if (sqk <= gsqmx) {
      kxvecs[kcount] = 0;
      kyvecs[kcount] = 0;
      kzvecs[kcount] = m;
      ug[kcount] = preu*exp(-0.25*sqk*g_ewald_sq_inv)/sqk;
      eg[kcount][0] = 0.0;
      eg[kcount][1] = 0.0;
      eg[kcount][2] = 2.0*unitk_lamda[2]*ug[kcount];
      vterm = -2.0*(1.0/sqk + 0.25*g_ewald_sq_inv);
      vg[kcount][0] = 1.0;
      vg[kcount][1] = 1.0;
      vg[kcount][2] = 1.0 + vterm*unitk_lamda[2]*unitk_lamda[2];
      vg[kcount][3] = 0.0;
      vg[kcount][4] = 0.0;
      vg[kcount][5] = 0.0;
      kcount++;
    }
  }
}

/* ----------------------------------------------------------------------
   allocate memory that depends on # of K-vectors
------------------------------------------------------------------------- */

void Ewald::allocate()
{
  kxvecs = new int[kmax3d];
  kyvecs = new int[kmax3d];
  kzvecs = new int[kmax3d];

  ug = new double[kmax3d];
  memory->create(eg,kmax3d,3,"ewald:eg");
  memory->create(vg,kmax3d,6,"ewald:vg");

  sfacrl = new double[kmax3d];
  sfacim = new double[kmax3d];
  sfacrl_all = new double[kmax3d];
  sfacim_all = new double[kmax3d];
}

/* ----------------------------------------------------------------------
   deallocate memory that depends on # of K-vectors
------------------------------------------------------------------------- */

void Ewald::deallocate()
{
  delete [] kxvecs;
  delete [] kyvecs;
  delete [] kzvecs;

  delete [] ug;
  memory->destroy(eg);
  memory->destroy(vg);

  delete [] sfacrl;
  delete [] sfacim;
  delete [] sfacrl_all;
  delete [] sfacim_all;
}

/* ----------------------------------------------------------------------
   Slab-geometry correction term to dampen inter-slab interactions between
   periodically repeating slabs.  Yields good approximation to 2D Ewald if
   adequate empty space is left between repeating slabs (J. Chem. Phys.
   111, 3155).  Slabs defined here to be parallel to the xy plane. Also
   extended to non-neutral systems (J. Chem. Phys. 131, 094107).
------------------------------------------------------------------------- */

void Ewald::slabcorr()
{
  // compute local contribution to global dipole moment

  double *q = source_array();
  double **x = atom->x;
  double zprd_slab = domain->zprd*slab_volfactor;
  int nlocal = atom->nlocal;

  double dipole = 0.0;
  for (int i = 0; i < nlocal; i++) dipole += q[i]*x[i][2];

  // sum local contributions to get global dipole moment

  double dipole_all;
  MPI_Allreduce(&dipole,&dipole_all,1,MPI_DOUBLE,MPI_SUM,world);

  // need to make non-neutral systems and/or
  //  per-atom energy translationally invariant

  double dipole_r2 = 0.0;
  if (eflag_atom || fabs(qsum) > SMALL) {
    for (int i = 0; i < nlocal; i++)
      dipole_r2 += q[i]*x[i][2]*x[i][2];

    // sum local contributions

    double tmp;
    MPI_Allreduce(&dipole_r2,&tmp,1,MPI_DOUBLE,MPI_SUM,world);
    dipole_r2 = tmp;
  }

  // compute corrections

  const double e_slabcorr = MY_2PI*(dipole_all*dipole_all -
    qsum*dipole_r2 - qsum*qsum*zprd_slab*zprd_slab/12.0)/volume;
  const double qscale = qqrd2e * scale;

  if (eflag_global) energy += qscale * e_slabcorr;

  // per-atom energy

  if (eflag_atom) {
    double efact = qscale * MY_2PI/volume;
    for (int i = 0; i < nlocal; i++)
      eatom[i] += efact * q[i]*(x[i][2]*dipole_all - 0.5*(dipole_r2 +
        qsum*x[i][2]*x[i][2]) - qsum*zprd_slab*zprd_slab/12.0);
  }

  // add on force corrections

  double ffact = qscale * (-4.0*MY_PI/volume);
  double **f = atom->f;

  for (int i = 0; i < nlocal; i++) f[i][2] += ffact * q[i]*(dipole_all - qsum*x[i][2]);
}

/* ----------------------------------------------------------------------
   memory usage of local arrays
------------------------------------------------------------------------- */

double Ewald::memory_usage()
{
  double bytes = 3 * kmax3d * sizeof(int);
  bytes += (double)(1 + 3 + 6) * kmax3d * sizeof(double);
  bytes += (double)4 * kmax3d * sizeof(double);
  bytes += (double)nmax*3 * sizeof(double);
  bytes += (double)2 * (2*kmax+1)*3*nmax * sizeof(double);
  return bytes;
}

/* ----------------------------------------------------------------------
   group-group interactions
 ------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   compute the Ewald total long-range force and energy for groups A and B
 ------------------------------------------------------------------------- */

void Ewald::compute_group_group(int groupbit_A, int groupbit_B, int AA_flag)
{
  if (triclinic && (slabflag == 2 || slabflag == 3))
    error->all(FLERR,"Triclinic boxes only support the 'kspace_modify slab "
               "<volfactor>' correction, not 'slab nozforce' or 'slab ew2d'");

  int i,k;

  if (!group_allocate_flag) {
    allocate_groups();
    group_allocate_flag = 1;
  }

  e2group = 0.0; //energy
  f2group[0] = 0.0; //force in x-direction
  f2group[1] = 0.0; //force in y-direction
  f2group[2] = 0.0; //force in z-direction

  // partial and total structure factors for groups A and B

  for (k = 0; k < kcount; k++) {

    // group A

    sfacrl_A[k] = 0.0;
    sfacim_A[k] = 0.0;
    sfacrl_A_all[k] = 0.0;
    sfacim_A_all[k] = 0;

    // group B

    sfacrl_B[k] = 0.0;
    sfacim_B[k] = 0.0;
    sfacrl_B_all[k] = 0.0;
    sfacim_B_all[k] = 0.0;
  }

  double *q = source_array();
  int nlocal = atom->nlocal;
  int *mask = atom->mask;

  int kx,ky,kz;
  double cypz,sypz,exprl,expim;

  // partial structure factors for groups A and B on each processor

  for (k = 0; k < kcount; k++) {
    kx = kxvecs[k];
    ky = kyvecs[k];
    kz = kzvecs[k];

    for (i = 0; i < nlocal; i++) {

      if (!((mask[i] & groupbit_A) && (mask[i] & groupbit_B)))
        if (AA_flag) continue;

      if ((mask[i] & groupbit_A) || (mask[i] & groupbit_B)) {

        cypz = cs[ky][1][i]*cs[kz][2][i] - sn[ky][1][i]*sn[kz][2][i];
        sypz = sn[ky][1][i]*cs[kz][2][i] + cs[ky][1][i]*sn[kz][2][i];
        exprl = cs[kx][0][i]*cypz - sn[kx][0][i]*sypz;
        expim = sn[kx][0][i]*cypz + cs[kx][0][i]*sypz;

        // group A

        if (mask[i] & groupbit_A) {
          sfacrl_A[k] += q[i]*exprl;
          sfacim_A[k] += q[i]*expim;
        }

        // group B

        if (mask[i] & groupbit_B) {
          sfacrl_B[k] += q[i]*exprl;
          sfacim_B[k] += q[i]*expim;
        }
      }
    }
  }

  // total structure factor by summing over procs

  MPI_Allreduce(sfacrl_A,sfacrl_A_all,kcount,MPI_DOUBLE,MPI_SUM,world);
  MPI_Allreduce(sfacim_A,sfacim_A_all,kcount,MPI_DOUBLE,MPI_SUM,world);

  MPI_Allreduce(sfacrl_B,sfacrl_B_all,kcount,MPI_DOUBLE,MPI_SUM,world);
  MPI_Allreduce(sfacim_B,sfacim_B_all,kcount,MPI_DOUBLE,MPI_SUM,world);

  const double qscale = qqrd2e * scale;
  double partial_group;

  // total group A <--> group B energy
  // self and boundary correction terms are in compute_group_group.cpp

  for (k = 0; k < kcount; k++) {
    partial_group = sfacrl_A_all[k]*sfacrl_B_all[k] +
      sfacim_A_all[k]*sfacim_B_all[k];
    e2group += ug[k]*partial_group;
  }

  e2group *= qscale;

  // total group A <--> group B force

  for (k = 0; k < kcount; k++) {
    partial_group = sfacim_A_all[k]*sfacrl_B_all[k] -
      sfacrl_A_all[k]*sfacim_B_all[k];
    f2group[0] += eg[k][0]*partial_group;
    f2group[1] += eg[k][1]*partial_group;
    if (slabflag != 2) f2group[2] += eg[k][2]*partial_group;
  }

  f2group[0] *= qscale;
  f2group[1] *= qscale;
  f2group[2] *= qscale;

  // 2d slab correction

  if (slabflag == 1)
    slabcorr_groups(groupbit_A, groupbit_B, AA_flag);
}

/* ----------------------------------------------------------------------
   Slab-geometry correction term to dampen inter-slab interactions between
   periodically repeating slabs.  Yields good approximation to 2D Ewald if
   adequate empty space is left between repeating slabs (J. Chem. Phys.
   111, 3155).  Slabs defined here to be parallel to the xy plane. Also
   extended to non-neutral systems (J. Chem. Phys. 131, 094107).
------------------------------------------------------------------------- */

void Ewald::slabcorr_groups(int groupbit_A, int groupbit_B, int AA_flag)
{
  // compute local contribution to global dipole moment

  double *q = source_array();
  double **x = atom->x;
  double zprd_slab = domain->zprd*slab_volfactor;
  int *mask = atom->mask;
  int nlocal = atom->nlocal;

  double qsum_A = 0.0;
  double qsum_B = 0.0;
  double dipole_A = 0.0;
  double dipole_B = 0.0;
  double dipole_r2_A = 0.0;
  double dipole_r2_B = 0.0;

  for (int i = 0; i < nlocal; i++) {
    if (!((mask[i] & groupbit_A) && (mask[i] & groupbit_B)))
      if (AA_flag) continue;

    if (mask[i] & groupbit_A) {
      qsum_A += q[i];
      dipole_A += q[i]*x[i][2];
      dipole_r2_A += q[i]*x[i][2]*x[i][2];
    }

    if (mask[i] & groupbit_B) {
      qsum_B += q[i];
      dipole_B += q[i]*x[i][2];
      dipole_r2_B += q[i]*x[i][2]*x[i][2];
    }
  }

  // sum local contributions to get total charge and global dipole moment
  //  for each group

  double tmp;
  MPI_Allreduce(&qsum_A,&tmp,1,MPI_DOUBLE,MPI_SUM,world);
  qsum_A = tmp;

  MPI_Allreduce(&qsum_B,&tmp,1,MPI_DOUBLE,MPI_SUM,world);
  qsum_B = tmp;

  MPI_Allreduce(&dipole_A,&tmp,1,MPI_DOUBLE,MPI_SUM,world);
  dipole_A = tmp;

  MPI_Allreduce(&dipole_B,&tmp,1,MPI_DOUBLE,MPI_SUM,world);
  dipole_B = tmp;

  MPI_Allreduce(&dipole_r2_A,&tmp,1,MPI_DOUBLE,MPI_SUM,world);
  dipole_r2_A = tmp;

  MPI_Allreduce(&dipole_r2_B,&tmp,1,MPI_DOUBLE,MPI_SUM,world);
  dipole_r2_B = tmp;

  // compute corrections

  const double qscale = qqrd2e * scale;
  const double efact = qscale * MY_2PI/volume;

  e2group += efact * (dipole_A*dipole_B - 0.5*(qsum_A*dipole_r2_B +
    qsum_B*dipole_r2_A) - qsum_A*qsum_B*zprd_slab*zprd_slab/12.0);

  // add on force corrections

  const double ffact = qscale * (-4.0*MY_PI/volume);
  f2group[2] += ffact * (qsum_A*dipole_B - qsum_B*dipole_A);
}

/* ----------------------------------------------------------------------
   allocate group-group memory that depends on # of K-vectors
------------------------------------------------------------------------- */

void Ewald::allocate_groups()
{
  // group A

  sfacrl_A = new double[kmax3d];
  sfacim_A = new double[kmax3d];
  sfacrl_A_all = new double[kmax3d];
  sfacim_A_all = new double[kmax3d];

  // group B

  sfacrl_B = new double[kmax3d];
  sfacim_B = new double[kmax3d];
  sfacrl_B_all = new double[kmax3d];
  sfacim_B_all = new double[kmax3d];
}

/* ----------------------------------------------------------------------
   deallocate group-group memory that depends on # of K-vectors
------------------------------------------------------------------------- */

void Ewald::deallocate_groups()
{
  // group A

  delete [] sfacrl_A;
  delete [] sfacim_A;
  delete [] sfacrl_A_all;
  delete [] sfacim_A_all;

  // group B

  delete [] sfacrl_B;
  delete [] sfacim_B;
  delete [] sfacrl_B_all;
  delete [] sfacim_B_all;
}
