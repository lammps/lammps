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

#include "respa_kokkos.h"

#include "angle.h"
#include "atom_kokkos.h"
#include "atom_masks.h"
#include "atom_vec.h"
#include "bond.h"
#include "dihedral.h"
#include "error.h"
#include "fix.h"
#include "fix_respa_kokkos.h"
#include "force.h"
#include "improper.h"
#include "kokkos.h"
#include "kspace.h"
#include "modify.h"
#include "output.h"
#include "pair.h"
#include "timer.h"
#include "update.h"

using namespace LAMMPS_NS;

/* ---------------------------------------------------------------------- */

RespaKokkos::RespaKokkos(LAMMPS *lmp, int narg, char **arg) :
  Respa(lmp, narg, arg), fix_respa_kk(nullptr)
{
  if (!lmp->kokkos || !lmp->kokkos->kokkos_exists)
    error->all(FLERR, Error::NOLASTLINE, "Cannot use KOKKOS styles without enabling KOKKOS");

  atomKK = (AtomKokkos *) atom;
}

/* ---------------------------------------------------------------------- */

void RespaKokkos::init()
{
  if (nhybrid_styles > 0)
    error->all(FLERR, Error::NOLASTLINE,
               "Run style respa/kk does not support the hybrid keyword");
  if (level_inner >= 0)
    error->all(FLERR, Error::NOLASTLINE,
               "Run style respa/kk does not support the inner, middle, and outer keywords");
  if (atom->torque_flag || atom->avec->forceclearflag)
    error->all(FLERR, Error::NOLASTLINE,
               "Run style respa/kk does not support atom style {}", atom->atom_style);

  // an error during a previous run may have left this off

  lmp->kokkos->auto_sync = 1;
  Respa::init();
}

/* ----------------------------------------------------------------------
   the per-level forces live in a fix that keeps them on the device and
   moves them with the atoms when they migrate or are sorted
------------------------------------------------------------------------- */

void RespaKokkos::add_fix_respa()
{
  auto *fix = modify->add_fix(fmt::format("RESPA all RESPA/kk {}", nlevels));
  fix_respa_kk = dynamic_cast<FixRespaKokkos *>(fix);
  fix_respa = fix_respa_kk;
}

/* ----------------------------------------------------------------------
   set up the fixes with auto_sync off, like the force styles in
   compute_style(), then make the atom data current for output->setup()
------------------------------------------------------------------------- */

void RespaKokkos::setup_fixes()
{
  lmp->kokkos->auto_sync = 0;
  Respa::setup_fixes();
  lmp->kokkos->auto_sync = 1;
  atomKK->sync(Host, ALL_MASK);
}

/* ----------------------------------------------------------------------
   run for N steps
------------------------------------------------------------------------- */

void RespaKokkos::run(int n)
{
  bigint ntimestep;

  lmp->kokkos->auto_sync = 0;
  atomKK->sync(Device, ALL_MASK);

  for (int i = 0; i < n; i++) {
    if (timer->check_timeout(i)) {
      update->nsteps = i;
      break;
    }

    ntimestep = ++update->ntimestep;
    ev_set(ntimestep);

    recurse(nlevels - 1);

    // needed in case end_of_step() or output() use total force

    sum_flevel_f();

    if (modify->has_fixes(FixConst::END_OF_STEP)) {
      timer->stamp();
      modify->end_of_step();
      timer->stamp(Timer::MODIFY);
    }

    if (ntimestep == output->next) {

      // non-Kokkos computes and fixes may write through the host pointers,
      // auto_sync carries those writes to the device

      int prev_auto_sync = lmp->kokkos->auto_sync;
      lmp->kokkos->auto_sync = 1;
      atomKK->sync(Host, ALL_MASK);
      timer->stamp();
      output->write(ntimestep);
      timer->stamp(Timer::OUTPUT);
      lmp->kokkos->auto_sync = prev_auto_sync;
    }
  }

  atomKK->sync(Host, ALL_MASK);
  lmp->kokkos->auto_sync = 1;
}

/* ----------------------------------------------------------------------
   compute the forces of the styles assigned to level ilevel, in the same
   order as Respa::compute_level(), each in its own execution space with
   the atom data it reads made current there first
------------------------------------------------------------------------- */

void RespaKokkos::compute_level(int ilevel, int setupflag)
{
  timer->stamp();
  if (level_pair == ilevel && pair_compute_flag) {
    compute_style(force->pair);
    timer->stamp(Timer::PAIR);
  }
  if (level_bond == ilevel && force->bond) {
    compute_style(force->bond);
    timer->stamp(Timer::BOND);
  }
  if (level_angle == ilevel && force->angle) {
    compute_style(force->angle);
    timer->stamp(Timer::BOND);
  }
  if (level_dihedral == ilevel && force->dihedral) {
    compute_style(force->dihedral);
    timer->stamp(Timer::BOND);
  }
  if (level_improper == ilevel && force->improper) {
    compute_style(force->improper);
    timer->stamp(Timer::BOND);
  }
  if (level_kspace == ilevel && force->kspace) {
    if (setupflag) force->kspace->setup();
    if (kspace_compute_flag) {
      compute_style(force->kspace);
      timer->stamp(Timer::KSPACE);
    }
  }

  // the reverse communication that follows reads the forces

  if (newton[ilevel]) Kokkos::fence();
}

/* ----------------------------------------------------------------------
   compute one force style
   a KOKKOS style claims the arrays it writes just before its kernel and
   relies on that claim surviving until the kernel runs, so it runs with
   auto_sync off.  A style without KOKKOS support works on the plain LAMMPS
   arrays and runs with auto_sync on, so that whatever it changes through
   them reaches the device
------------------------------------------------------------------------- */

template<class Style>
void RespaKokkos::compute_style(Style *style)
{
  int prev_auto_sync = lmp->kokkos->auto_sync;
  lmp->kokkos->auto_sync = style->kokkosable ? 0 : 1;
  atomKK->sync(style->execution_space, style->datamask_read);
  style->compute(eflag, vflag);
  atomKK->modified(style->execution_space, style->datamask_modify);
  lmp->kokkos->auto_sync = prev_auto_sync;
}

/* ----------------------------------------------------------------------
   clear force on own & ghost atoms
------------------------------------------------------------------------- */

void RespaKokkos::force_clear()
{
  if (external_force_clear) return;

  // the device copy is overwritten below, so a newer host copy is discarded

  atomKK->k_f.clear_sync_state();

  // clear global force array
  // if either newton flag is set, also include ghosts

  int nall = atomKK->nlocal;
  if (force->newton) nall += atomKK->nghost;

  auto d_f = atomKK->k_f.view_device();
  Kokkos::parallel_for(Kokkos::RangePolicy<LMPDeviceType>(0, nall),
    LAMMPS_LAMBDA(const int &i) {
      d_f(i,0) = 0.0;
      d_f(i,1) = 0.0;
      d_f(i,2) = 0.0;
    });
  atomKK->modified(Device, F_MASK);
}

/* ----------------------------------------------------------------------
   copy force components from atom->f to FixRespa->f_level
------------------------------------------------------------------------- */

void RespaKokkos::copy_f_flevel(int ilevel)
{
  atomKK->sync(Device, F_MASK);
  fix_respa_kk->k_f_level.sync_device();

  auto d_f = atomKK->k_f.view_device();
  auto d_f_level = fix_respa_kk->k_f_level.view_device();
  const int k = ilevel;

  Kokkos::parallel_for(Kokkos::RangePolicy<LMPDeviceType>(0, atomKK->nlocal),
    LAMMPS_LAMBDA(const int &i) {
      d_f_level(i,k,0) = d_f(i,0);
      d_f_level(i,k,1) = d_f(i,1);
      d_f_level(i,k,2) = d_f(i,2);
    });

  fix_respa_kk->k_f_level.modify_device();
}

/* ----------------------------------------------------------------------
   copy force components from FixRespa->f_level to atom->f
------------------------------------------------------------------------- */

void RespaKokkos::copy_flevel_f(int ilevel)
{
  atomKK->sync(Device, F_MASK);
  fix_respa_kk->k_f_level.sync_device();

  auto d_f = atomKK->k_f.view_device();
  auto d_f_level = fix_respa_kk->k_f_level.view_device();
  const int k = ilevel;

  Kokkos::parallel_for(Kokkos::RangePolicy<LMPDeviceType>(0, atomKK->nlocal),
    LAMMPS_LAMBDA(const int &i) {
      d_f(i,0) = static_cast<KK_ACC_FLOAT>(d_f_level(i,k,0));
      d_f(i,1) = static_cast<KK_ACC_FLOAT>(d_f_level(i,k,1));
      d_f(i,2) = static_cast<KK_ACC_FLOAT>(d_f_level(i,k,2));
    });

  atomKK->modified(Device, F_MASK);
}

/* ----------------------------------------------------------------------
   sum all force components from FixRespa->f_level to create full atom->f
   the levels are added in the same order as in Respa::sum_flevel_f()
------------------------------------------------------------------------- */

void RespaKokkos::sum_flevel_f()
{
  atomKK->sync(Device, F_MASK);
  fix_respa_kk->k_f_level.sync_device();

  auto d_f = atomKK->k_f.view_device();
  auto d_f_level = fix_respa_kk->k_f_level.view_device();
  const int nlevel = nlevels;

  Kokkos::parallel_for(Kokkos::RangePolicy<LMPDeviceType>(0, atomKK->nlocal),
    LAMMPS_LAMBDA(const int &i) {
      for (int d = 0; d < 3; d++) {
        double sum = d_f_level(i,0,d);
        for (int k = 1; k < nlevel; k++) sum += d_f_level(i,k,d);
        d_f(i,d) = static_cast<KK_ACC_FLOAT>(sum);
      }
    });

  atomKK->modified(Device, F_MASK);
}
