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
   Contributing author: Andrea Silva (CNR-IOM and SISSA, Trieste), ansilva@sissa.it

   One-body periodic substrate potential V(x,y) acting on every atom of
   the group: f = -grad V, plus the energy (global and per-atom), so it
   works in minimization. V does not depend on z.

     V(r) = V_frame( R(-angle) (r - origin) )
     planewave: V_frame(u) = sum_j A_j cos(G_j . u + phi_j), G_j = (kx_j, ky_j)
                (square, triangular: shorthands with 2 and 3 waves)
     gauss:     V_frame(u) = -V0 sum_lattice sum_basis w(d),
                w(d) = exp(-d^2/2 sigma^2) S((d - r_in)/(r_c - r_in)), d < r_c
                S = C-infinity step (1 for p <= 0, 0 for p >= 1).
------------------------------------------------------------------------- */

#include "fix_substrate.h"

#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "math_const.h"
#include "memory.h"
#include "respa.h"
#include "update.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;
using namespace FixConst;
using MathConst::DEG2RAD;
using MathConst::MY_2PI;

/* ---------------------------------------------------------------------- */

FixSubstrate::FixSubstrate(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), v0(0.0), sigma(0.0), rcut(0.0), rin(0.0), rcutsq(0.0), h1(0.0), h2(0.0),
    force_flag(0), ilevel_respa(0), eflag_caller(0), nmax(0), sarray(nullptr)
{
  if (narg < 4) utils::missing_cmd_args(FLERR, "fix substrate", error);

  dynamic_group_allow = 1;
  scalar_flag = 1;
  vector_flag = 1;
  size_vector = 3;
  global_freq = 1;
  extscalar = 1;
  extvector = 1;
  energy_global_flag = 1;
  energy_peratom_flag = 1;
  respa_level_support = 1;
  peratom_flag = 1;
  size_peratom_cols = 3;
  peratom_freq = 1;

  origin[0] = origin[1] = 0.0;
  angle = 0.0;
  a1[0] = a1[1] = a2[0] = a2[1] = 0.0;
  for (double &v : foriginal) v = 0.0;
  for (double &v : foriginal_all) v = 0.0;

  int iarg = 3;
  double rcut_user = 0.0, rin_user = 0.0;
  bool rcut_set = false, rin_set = false;

  if (strcmp(arg[iarg], "square") == 0) {
    // V = -(V0/4) [cos(2 pi x/b) + cos(2 pi y/b)]
    if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix substrate square", error);
    style = PLANEWAVE;
    double vsq = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
    double b = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
    if (b <= 0.0) error->all(FLERR, "Fix substrate square period must be > 0");
    double k = MY_2PI / b;
    amp = {-vsq / 4.0, -vsq / 4.0};
    kx = {k, 0.0};
    ky = {0.0, k};
    phase = {0.0, 0.0};
    iarg += 3;

  } else if (strcmp(arg[iarg], "triangular") == 0) {
    // V = -(2 V0/9) sum_j cos(G_j . u), |G_j| = 4 pi/(sqrt(3) b): wells on the sites (0,0), (b,0), ...
    if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix substrate triangular", error);
    style = PLANEWAVE;
    double vtri = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
    double b = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
    if (b <= 0.0) error->all(FLERR, "Fix substrate triangular period must be > 0");
    double k = 2.0 * MY_2PI / (sqrt(3.0) * b);
    amp.assign(3, -2.0 * vtri / 9.0);
    kx = {0.0, -0.5 * sqrt(3.0) * k, 0.5 * sqrt(3.0) * k};
    ky = {k, -0.5 * k, -0.5 * k};
    phase.assign(3, 0.0);
    iarg += 3;

  } else if (strcmp(arg[iarg], "planewave") == 0) {
    if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix substrate planewave", error);
    style = PLANEWAVE;
    int nw = utils::inumeric(FLERR, arg[iarg + 1], false, lmp);
    if (nw < 1) error->all(FLERR, "Fix substrate planewave needs at least one wave");
    if (nw > (narg - iarg - 2) / 4)
      utils::missing_cmd_args(FLERR, "fix substrate planewave", error);
    for (int j = 0; j < nw; j++) {
      const int m = iarg + 2 + 4 * j;
      amp.push_back(utils::numeric(FLERR, arg[m], false, lmp));
      kx.push_back(utils::numeric(FLERR, arg[m + 1], false, lmp));
      ky.push_back(utils::numeric(FLERR, arg[m + 2], false, lmp));
      phase.push_back(utils::numeric(FLERR, arg[m + 3], false, lmp));
    }
    iarg += 2 + 4 * nw;

  } else if (strcmp(arg[iarg], "gauss") == 0) {
    if (iarg + 8 > narg) utils::missing_cmd_args(FLERR, "fix substrate gauss", error);
    style = GAUSS;
    v0 = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
    sigma = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
    a1[0] = utils::numeric(FLERR, arg[iarg + 3], false, lmp);
    a1[1] = utils::numeric(FLERR, arg[iarg + 4], false, lmp);
    a2[0] = utils::numeric(FLERR, arg[iarg + 5], false, lmp);
    a2[1] = utils::numeric(FLERR, arg[iarg + 6], false, lmp);
    int nb = utils::inumeric(FLERR, arg[iarg + 7], false, lmp);
    if (sigma <= 0.0) error->all(FLERR, "Fix substrate gauss sigma must be > 0");
    if (nb < 1) error->all(FLERR, "Fix substrate gauss needs at least one basis site");
    if (nb > (narg - iarg - 8) / 2) utils::missing_cmd_args(FLERR, "fix substrate gauss", error);
    for (int j = 0; j < nb; j++) {
      bx.push_back(utils::numeric(FLERR, arg[iarg + 8 + 2 * j], false, lmp));
      by.push_back(utils::numeric(FLERR, arg[iarg + 9 + 2 * j], false, lmp));
    }
    iarg += 8 + 2 * nb;

  } else
    error->all(FLERR, "Unknown fix substrate style {}", arg[iarg]);

  // optional keywords

  while (iarg < narg) {
    if (strcmp(arg[iarg], "origin") == 0) {
      if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix substrate origin", error);
      origin[0] = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      origin[1] = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
      iarg += 3;
    } else if (strcmp(arg[iarg], "angle") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix substrate angle", error);
      angle = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "cutoff") == 0) {
      if (style != GAUSS) error->all(FLERR, "Fix substrate keyword cutoff requires style gauss");
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix substrate cutoff", error);
      rcut_user = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      rcut_set = true;
      iarg += 2;
    } else if (strcmp(arg[iarg], "taper") == 0) {
      if (style != GAUSS) error->all(FLERR, "Fix substrate keyword taper requires style gauss");
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix substrate taper", error);
      rin_user = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      rin_set = true;
      iarg += 2;
    } else
      error->all(FLERR, "Unknown fix substrate keyword {}", arg[iarg]);
  }

  // rotation by angle (degrees, counter-clockwise)

  const double t = angle * DEG2RAD;
  cosa = cos(t);
  sina = sin(t);

  if (style == GAUSS) {
    // r_c defaults to 8.6 sigma (a well is below double precision there); r_in = r_c means no taper

    rcut = rcut_set ? rcut_user : 8.6 * sigma;
    rin = rin_set ? rin_user : rcut;
    rcutsq = rcut * rcut;
    if (rcut <= 0.0) error->all(FLERR, "Fix substrate gauss cutoff must be > 0");
    if ((rin < 0.0) || (rin > rcut))
      error->all(FLERR, "Fix substrate gauss taper must be in [0, cutoff]");
    if ((rin >= rcut) && (exp(-rcut * rcut / (2.0 * sigma * sigma)) > 1.0e-15) && (comm->me == 0))
      error->warning(FLERR,
                     "Fix substrate gauss: hard cutoff {} without taper, energy jump of {:.3g} V0 "
                     "at the cutoff",
                     rcut, exp(-rcut * rcut / (2.0 * sigma * sigma)));

    const double det = a1[0] * a2[1] - a1[1] * a2[0];
    if (fabs(det) <= 1.0e-12 * (a1[0] * a1[0] + a1[1] * a1[1] + a2[0] * a2[0] + a2[1] * a2[1]))
      error->all(FLERR, "Fix substrate gauss lattice vectors are degenerate");

    // inverse of the matrix with columns a1, a2: fractional coords f = ainv u
    ainv[0][0] = a2[1] / det;
    ainv[0][1] = -a2[0] / det;
    ainv[1][0] = -a1[1] / det;
    ainv[1][1] = a1[0] / det;

    // distance between neighboring lines f1 = const (resp. f2): |det| / |a2| (resp. |a1|)
    h1 = fabs(det) / sqrt(a2[0] * a2[0] + a2[1] * a2[1]);
    h2 = fabs(det) / sqrt(a1[0] * a1[0] + a1[1] * a1[1]);
  }

  // per-atom output array (energy, fx, fy), refreshed every time the forces are applied

  nmax = atom->nmax;
  memory->create(sarray, nmax, 3, "substrate:sarray");
  array_atom = sarray;
  for (int i = 0; i < nmax; i++) sarray[i][0] = sarray[i][1] = sarray[i][2] = 0.0;
}

/* ---------------------------------------------------------------------- */

FixSubstrate::~FixSubstrate()
{
  memory->destroy(sarray);
}

/* ---------------------------------------------------------------------- */

int FixSubstrate::setmask()
{
  int mask = 0;
  mask |= PRE_REVERSE;
  mask |= MIN_PRE_REVERSE;
  mask |= POST_FORCE;
  mask |= POST_FORCE_RESPA;
  mask |= MIN_POST_FORCE;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixSubstrate::init()
{
  if (utils::strmatch(update->integrate_style, "^respa")) {
    ilevel_respa = (dynamic_cast<Respa *>(update->integrate))->nlevels - 1;
    if (respa_level >= 0) ilevel_respa = MIN(respa_level, ilevel_respa);
  }

  check_commensurate();
}

/* ----------------------------------------------------------------------
   warn if a periodic box vector is not a period of the substrate
------------------------------------------------------------------------- */

void FixSubstrate::check_commensurate()
{
  if (comm->me != 0) return;

  // in-plane parts of the periodic box vectors (xy, xz, yz are 0 for orthogonal boxes)

  double L[3][2];
  int nl = 0;
  if (domain->xperiodic) {
    L[nl][0] = domain->xprd;
    L[nl][1] = 0.0;
    nl++;
  }
  if (domain->yperiodic) {
    L[nl][0] = domain->xy;
    L[nl][1] = domain->yprd;
    nl++;
  }
  if (domain->zperiodic && ((domain->xz != 0.0) || (domain->yz != 0.0))) {
    L[nl][0] = domain->xz;
    L[nl][1] = domain->yz;
    nl++;
  }

  const double tol = 1.0e-8;
  for (int l = 0; l < nl; l++) {
    // box vector in the substrate frame: w = R(-angle) L
    const double wx = L[l][0] * cosa + L[l][1] * sina;
    const double wy = -L[l][0] * sina + L[l][1] * cosa;
    if (style == PLANEWAVE) {
      for (std::size_t j = 0; j < amp.size(); j++) {
        const double n = (kx[j] * wx + ky[j] * wy) / MY_2PI;
        if (fabs(n - round(n)) > tol * MAX(1.0, fabs(n)))
          error->warning(FLERR,
                         "Fix substrate: box vector ({:.10g} {:.10g}) is not commensurate with "
                         "wave {} (k.L/2pi = {:.10g})",
                         L[l][0], L[l][1], j + 1, n);
      }
    } else {
      const double f1 = ainv[0][0] * wx + ainv[0][1] * wy;
      const double f2 = ainv[1][0] * wx + ainv[1][1] * wy;
      if ((fabs(f1 - round(f1)) > tol * MAX(1.0, fabs(f1))) ||
          (fabs(f2 - round(f2)) > tol * MAX(1.0, fabs(f2))))
        error->warning(FLERR,
                       "Fix substrate: box vector ({:.10g} {:.10g}) is not a substrate lattice "
                       "vector (lattice coords {:.10g} {:.10g})",
                       L[l][0], L[l][1], f1, f2);
    }
  }
}

/* ---------------------------------------------------------------------- */

void FixSubstrate::setup(int vflag)
{
  if (utils::strmatch(update->integrate_style, "^verlet"))
    post_force(vflag);
  else {
    (dynamic_cast<Respa *>(update->integrate))->copy_flevel_f(ilevel_respa);
    post_force_respa(vflag, ilevel_respa, 0);
    (dynamic_cast<Respa *>(update->integrate))->copy_f_flevel(ilevel_respa);
  }
}

/* ---------------------------------------------------------------------- */

void FixSubstrate::min_setup(int vflag)
{
  post_force(vflag);
}

/* ----------------------------------------------------------------------
   the pre_reverse hooks only store eflag: post_force() does not receive it,
   and it is needed to know when per-atom energies are requested
------------------------------------------------------------------------- */

void FixSubstrate::setup_pre_reverse(int eflag, int vflag)
{
  pre_reverse(eflag, vflag);
}

void FixSubstrate::pre_reverse(int eflag, int /*vflag*/)
{
  eflag_caller = eflag;
}

void FixSubstrate::min_pre_reverse(int eflag, int /*vflag*/)
{
  eflag_caller = eflag;
}

/* ---------------------------------------------------------------------- */

void FixSubstrate::post_force(int vflag)
{
  double **x = atom->x;
  double **f = atom->f;
  int *mask = atom->mask;
  const int nlocal = atom->nlocal;

  // per-atom energy setup (allocates and zeroes eatom when it is requested)

  ev_init(eflag_caller, vflag);

  if (atom->nmax > nmax) {
    memory->destroy(sarray);
    nmax = atom->nmax;
    memory->create(sarray, nmax, 3, "substrate:sarray");
    array_atom = sarray;
  }

  foriginal[0] = foriginal[1] = foriginal[2] = foriginal[3] = 0.0;
  force_flag = 0;

  double e, fx, fy;
  for (int i = 0; i < nlocal; i++) {
    sarray[i][0] = sarray[i][1] = sarray[i][2] = 0.0;
    if (!(mask[i] & groupbit)) continue;
    evaluate(x[i][0], x[i][1], e, fx, fy);
    sarray[i][0] = e;
    sarray[i][1] = fx;
    sarray[i][2] = fy;
    f[i][0] += fx;
    f[i][1] += fy;
    foriginal[0] += e;
    foriginal[1] += fx;
    foriginal[2] += fy;
    if (eflag_atom) eatom[i] += e;
  }
}

/* ---------------------------------------------------------------------- */

void FixSubstrate::post_force_respa(int vflag, int ilevel, int /*iloop*/)
{
  if (ilevel == ilevel_respa) post_force(vflag);
}

/* ---------------------------------------------------------------------- */

void FixSubstrate::min_post_force(int vflag)
{
  post_force(vflag);
}

/* ----------------------------------------------------------------------
   total substrate energy of the group
------------------------------------------------------------------------- */

double FixSubstrate::compute_scalar()
{
  if (force_flag == 0) {
    MPI_Allreduce(foriginal, foriginal_all, 4, MPI_DOUBLE, MPI_SUM, world);
    force_flag = 1;
  }
  return foriginal_all[0];
}

/* ----------------------------------------------------------------------
   total substrate force on the group (x, y, z); z is always 0
------------------------------------------------------------------------- */

double FixSubstrate::compute_vector(int n)
{
  if (force_flag == 0) {
    MPI_Allreduce(foriginal, foriginal_all, 4, MPI_DOUBLE, MPI_SUM, world);
    force_flag = 1;
  }
  return foriginal_all[n + 1];
}

/* ----------------------------------------------------------------------
   memory usage of the per-atom output array
------------------------------------------------------------------------- */

double FixSubstrate::memory_usage()
{
  return (double) nmax * 3 * sizeof(double);
}

/* ----------------------------------------------------------------------
   V and F = -grad V at the lab point (x, y)
------------------------------------------------------------------------- */

void FixSubstrate::evaluate(double x, double y, double &e, double &fx, double &fy) const
{
  // u = R(-angle) (r - origin)
  const double dx = x - origin[0];
  const double dy = y - origin[1];
  const double ux = dx * cosa + dy * sina;
  const double uy = -dx * sina + dy * cosa;

  double gx, gy;    // grad_u V
  if (style == PLANEWAVE)
    eval_planewave(ux, uy, e, gx, gy);
  else
    eval_gauss(ux, uy, e, gx, gy);

  // grad_r V = R(angle) grad_u V
  fx = -(gx * cosa - gy * sina);
  fy = -(gx * sina + gy * cosa);
}

/* ---------------------------------------------------------------------- */

void FixSubstrate::eval_planewave(double ux, double uy, double &e, double &gx, double &gy) const
{
  e = gx = gy = 0.0;
  for (std::size_t j = 0; j < amp.size(); j++) {
    const double arg = ux * kx[j] + uy * ky[j] + phase[j];
    e += amp[j] * cos(arg);
    const double as = amp[j] * sin(arg);
    gx -= as * kx[j];
    gy -= as * ky[j];
  }
}

/* ----------------------------------------------------------------------
   C-infinity step: S = 1 for p <= 0, 0 for p >= 1, all derivatives vanish
   at both ends. S = logistic(-h), h(p) = -1/p + 1/(1-p). Returns S, dS/dp.
------------------------------------------------------------------------- */

static inline void cinf_step(double p, double &S, double &S1)
{
  if (p <= 0.0) {
    S = 1.0;
    S1 = 0.0;
    return;
  }
  if (p >= 1.0) {
    S = 0.0;
    S1 = 0.0;
    return;
  }
  const double h = -1.0 / p + 1.0 / (1.0 - p);
  const double h1 = 1.0 / (p * p) + 1.0 / ((1.0 - p) * (1.0 - p));
  if (h > 0.0) {
    const double ee = exp(-h);
    S = ee / (1.0 + ee);
  } else
    S = 1.0 / (1.0 + exp(h));
  S1 = -S * (1.0 - S) * h1;
}

/* ----------------------------------------------------------------------
   one well at distance d: V = -v0 exp(-d^2/2 sigma^2) S((d - r_in)/(r_c - r_in)),
   returns V and dV/dd
------------------------------------------------------------------------- */

static inline void gauss_radial(double d, double v0, double sigma, double rin, double rcut,
                                double &v, double &v1)
{
  if (d >= rcut) {
    v = v1 = 0.0;
    return;
  }
  const double s2 = sigma * sigma;
  const double g = exp(-d * d / (2.0 * s2));
  const double g1 = -d / s2 * g;
  double t, t1;
  if (d <= rin) {
    t = 1.0;
    t1 = 0.0;
  } else {
    const double L = rcut - rin;
    double S, S1;
    cinf_step((d - rin) / L, S, S1);
    t = S;
    t1 = S1 / L;
  }
  v = -v0 * g * t;
  v1 = -v0 * (g1 * t + g * t1);
}

/* ----------------------------------------------------------------------
   sum over all wells n1 a1 + n2 a2 + b_k within rcut of u: with f = ainv (u - b_k)
   they have |n1 - f1| <= rcut/h1 and |n2 - f2| <= rcut/h2
------------------------------------------------------------------------- */

void FixSubstrate::eval_gauss(double ux, double uy, double &e, double &gx, double &gy) const
{
  e = gx = gy = 0.0;
  const double r1 = rcut / h1;
  const double r2 = rcut / h2;
  double v, v1;

  for (std::size_t b = 0; b < bx.size(); b++) {
    const double vx = ux - bx[b];
    const double vy = uy - by[b];
    const double f1 = ainv[0][0] * vx + ainv[0][1] * vy;
    const double f2 = ainv[1][0] * vx + ainv[1][1] * vy;
    const int n1lo = static_cast<int>(ceil(f1 - r1 - 1.0e-12));
    const int n1hi = static_cast<int>(floor(f1 + r1 + 1.0e-12));
    const int n2lo = static_cast<int>(ceil(f2 - r2 - 1.0e-12));
    const int n2hi = static_cast<int>(floor(f2 + r2 + 1.0e-12));

    for (int n1 = n1lo; n1 <= n1hi; n1++) {
      for (int n2 = n2lo; n2 <= n2hi; n2++) {
        const double cx = n1 * a1[0] + n2 * a2[0];
        const double cy = n1 * a1[1] + n2 * a2[1];
        const double ddx = ux - cx - bx[b];
        const double ddy = uy - cy - by[b];
        const double dsq = ddx * ddx + ddy * ddy;
        if (dsq >= rcutsq) continue;
        const double d = sqrt(dsq);
        gauss_radial(d, v0, sigma, rin, rcut, v, v1);
        e += v;
        if (d > 0.0) {
          gx += v1 * ddx / d;
          gy += v1 * ddy / d;
        }
      }
    }
  }
}
