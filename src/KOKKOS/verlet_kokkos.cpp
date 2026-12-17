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

#include "verlet_kokkos.h"
#include "fix.h"
#include "neighbor.h"
#include "domain.h"
#include "comm.h"
#include "atom_kokkos.h"
#include "atom_masks.h"
#include "force.h"
#include "pair.h"
#include "bond.h"
#include "angle.h"
#include "dihedral.h"
#include "improper.h"
#include "kspace.h"
#include "output.h"
#include "update.h"
#include "modify_kokkos.h"
#include "fix.h"
#include "utils.h"
#include "timer.h"
#include "kokkos.h"

using namespace LAMMPS_NS;

namespace {
template<class ViewA, class ViewB>
struct ForceAdder {
  ViewA a;
  ViewB b;
  ForceAdder(const ViewA& a_, const ViewB& b_):a(a_),b(b_) {}
// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator() (const int& i) const {
    a(i,0) += b(i,0);
    a(i,1) += b(i,1);
    a(i,2) += b(i,2);
  }
};
}    // namespace

/* ---------------------------------------------------------------------- */

namespace {
template<class View>
struct Zero {
  View v;
  Zero(const View &v_):v(v_) {}
// NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(const int &i) const {
    v(i,0) = 0;
    v(i,1) = 0;
    v(i,2) = 0;
  }
};
}    // namespace

/* ----------------------------------------------------------------------
   zero count entries of a per-atom array on both host sides, from first

   the loops that zero the device copy leave the host side alone.  A style
   that runs on the host adds its forces into the Kokkos host view, and a
   style without KOKKOS support adds into the plain LAMMPS array behind it,
   so whatever either of them added last step is still there and is counted
   again when the two sides are brought together.  Each call takes the same
   range as the device loop it goes with, so that the atoms the plain code
   leaves alone -- those outside an include group -- are left alone here too.

   needed says whether any force style runs on the host side at all, see
   host_force_styles().  When none does, nothing accumulates into the host
   copies and nothing reads them without syncing them from the (zeroed)
   device copy first, so the pass over them is skipped: on a GPU it would
   otherwise write the whole host force array twice on every step.
------------------------------------------------------------------------- */

template<class View>
static void zero_host_view(const View &v, int first, int count)
{
  Kokkos::parallel_for(Kokkos::RangePolicy<LMPHostType>(first,first+count),Zero<View>(v));
}

template<class DualView>
static void zero_host(const DualView &k, int first, int count, int needed)
{
  if (!needed || (count <= 0)) return;
  zero_host_view(k.view_hostkk(),first,count);
  zero_host_view(k.view_host(),first,count);
}

/* ---------------------------------------------------------------------- */

VerletKokkos::VerletKokkos(LAMMPS *lmp, int narg, char **arg) :
  Verlet(lmp, narg, arg)
{
  atomKK = (AtomKokkos *) atom;
  force_clear_fix = nullptr;
  force_clear_fused = 0;
}

/* ----------------------------------------------------------------------
   initialization before run; fixes may request to clear the forces after this
------------------------------------------------------------------------- */

void VerletKokkos::init()
{
  Verlet::init();
  force_clear_fix = nullptr;
  force_clear_fused = 0;
}

/* ----------------------------------------------------------------------
   check whether the fix that requested it can zero the forces and torques
   in its pre_force() instead of force_clear(): only forces and torques must
   be cleared (no SPIN arrays, no include group, no host force styles) and no
   pre_force() fix that runs before it may use them
------------------------------------------------------------------------- */

void VerletKokkos::check_force_clear_fix()
{
  force_clear_fused = 0;
  if (!force_clear_fix) return;
  if (!torqueflag || extraflag || external_force_clear || (neighbor->includegroup != 0)) return;
  if (host_force_styles()) return;

  for (Fix *ifix : modify->get_fix_list()) {
    if (!(modify->get_fix_mask(ifix) & FixConst::PRE_FORCE)) continue;
    if (ifix == force_clear_fix) {
      force_clear_fused = 1;
      return;
    }
    // the internal oxDNA helper fixes do not touch forces
    if (!utils::strmatch(ifix->style, "^OXDNA/")) return;
  }
}

/* ----------------------------------------------------------------------
   setup before run
------------------------------------------------------------------------- */

void VerletKokkos::setup(int flag)
{
  if (comm->me == 0 && screen) {
    fputs("Setting up Verlet run ...\n",screen);
    if (flag) {
      utils::print(screen,"  Unit style    : {}\n"
                        "  Current step  : {}\n"
                        "  Time step     : {}\n",
                 update->unit_style,update->ntimestep,update->dt);
      timer->print_timeout(screen);
    }
  }

  update->setupflag = 1;
  check_force_clear_fix();

  // setup domain, communication and neighboring
  // acquire ghosts
  // build neighbor lists

  lmp->kokkos->auto_sync = 1;

  atom->setup();
  modify->setup_pre_exchange();
  if (triclinic) domain->x2lamda(atom->nlocal);
  domain->pbc();
  domain->reset_box();
  comm->setup();
  if (neighbor->style) neighbor->setup_bins();
  comm->exchange();
  if (atom->sortfreq > 0) atom->sort();
  comm->borders();
  if (triclinic) domain->lamda2x(atom->nlocal+atom->nghost);
  domain->image_check();
  domain->box_too_small_check();
  modify->setup_pre_neighbor();
  neighbor->build(1);
  modify->setup_post_neighbor();
  neighbor->ncalls = 0;

  // compute all forces

  force->setup();
  ev_set(update->ntimestep);
  force_clear();
  modify->setup_pre_force(vflag);

  if (pair_compute_flag) {
    // a kokkosable pair claims the arrays it writes (e.g. F) just before its
    // kernel and relies on that claim surviving until the kernel runs.  the
    // setup path otherwise leaves auto_sync on, which syncs each claim straight
    // back to the host and drops it, so the device force the kernel writes
    // never reaches the host and later styles read stale data.  disable
    // auto_sync for a kokkosable pair here, as the run loop already does
    int prev_auto_sync = lmp->kokkos->auto_sync;
    if (force->pair->kokkosable) lmp->kokkos->auto_sync = 0;
    atomKK->sync(force->pair->execution_space,force->pair->datamask_read);
    force->pair->compute(eflag,vflag);
    atomKK->modified(force->pair->execution_space,force->pair->datamask_modify);
    lmp->kokkos->auto_sync = prev_auto_sync;
  } else if (force->pair) force->pair->compute_dummy(eflag,vflag,0);

  if (atom->molecular != Atom::ATOMIC) {
    if (force->bond) {
      atomKK->sync(force->bond->execution_space,force->bond->datamask_read);
      force->bond->compute(eflag,vflag);
      atomKK->modified(force->bond->execution_space,force->bond->datamask_modify);
    }
    if (force->angle) {
      atomKK->sync(force->angle->execution_space,force->angle->datamask_read);
      force->angle->compute(eflag,vflag);
      atomKK->modified(force->angle->execution_space,force->angle->datamask_modify);
    }
    if (force->dihedral) {
      atomKK->sync(force->dihedral->execution_space,force->dihedral->datamask_read);
      force->dihedral->compute(eflag,vflag);
      atomKK->modified(force->dihedral->execution_space,force->dihedral->datamask_modify);
    }
    if (force->improper) {
      atomKK->sync(force->improper->execution_space,force->improper->datamask_read);
      force->improper->compute(eflag,vflag);
      atomKK->modified(force->improper->execution_space,force->improper->datamask_modify);
    }
  }

  if (force->kspace) {
    force->kspace->setup();
    if (kspace_compute_flag) {
      atomKK->sync(force->kspace->execution_space,force->kspace->datamask_read);
      force->kspace->compute(eflag,vflag);
      atomKK->modified(force->kspace->execution_space,force->kspace->datamask_modify);
    } else force->kspace->compute_dummy(eflag,vflag,0);
  }

  modify->setup_pre_reverse(eflag,vflag);
  if (force->newton) comm->reverse_comm();

  lmp->kokkos->auto_sync = 0;
  modify->setup(vflag);
  lmp->kokkos->auto_sync = 1;

  atomKK->sync(Host,ALL_MASK);
  output->setup(flag);
  update->setupflag = 0;
}

/* ----------------------------------------------------------------------
   setup without output
   flag = 0 = just force calculation
   flag = 1 = reneighbor and force calculation
------------------------------------------------------------------------- */

void VerletKokkos::setup_minimal(int flag)
{
  update->setupflag = 1;
  check_force_clear_fix();

  // setup domain, communication and neighboring
  // acquire ghosts
  // build neighbor lists

  lmp->kokkos->auto_sync = 1;

  if (flag) {
    modify->setup_pre_exchange();
    if (triclinic) domain->x2lamda(atom->nlocal);
    domain->pbc();
    domain->reset_box();
    comm->setup();
    if (neighbor->style) neighbor->setup_bins();
    comm->exchange();
    comm->borders();
    if (triclinic) domain->lamda2x(atom->nlocal+atom->nghost);
    domain->image_check();
    domain->box_too_small_check();
    modify->setup_pre_neighbor();
    neighbor->build(1);
    modify->setup_post_neighbor();
    neighbor->ncalls = 0;
  }

  // compute all forces

  ev_set(update->ntimestep);
  force_clear();
  modify->setup_pre_force(vflag);

  if (pair_compute_flag) {
    // a kokkosable pair claims the arrays it writes (e.g. F) just before its
    // kernel and relies on that claim surviving until the kernel runs.  the
    // setup path otherwise leaves auto_sync on, which syncs each claim straight
    // back to the host and drops it, so the device force the kernel writes
    // never reaches the host and later styles read stale data.  disable
    // auto_sync for a kokkosable pair here, as the run loop already does
    int prev_auto_sync = lmp->kokkos->auto_sync;
    if (force->pair->kokkosable) lmp->kokkos->auto_sync = 0;
    atomKK->sync(force->pair->execution_space,force->pair->datamask_read);
    force->pair->compute(eflag,vflag);
    atomKK->modified(force->pair->execution_space,force->pair->datamask_modify);
    lmp->kokkos->auto_sync = prev_auto_sync;
  } else if (force->pair) force->pair->compute_dummy(eflag,vflag,0);

  if (atom->molecular != Atom::ATOMIC) {
    if (force->bond) {
      atomKK->sync(force->bond->execution_space,force->bond->datamask_read);
      force->bond->compute(eflag,vflag);
      atomKK->modified(force->bond->execution_space,force->bond->datamask_modify);
    }
    if (force->angle) {
      atomKK->sync(force->angle->execution_space,force->angle->datamask_read);
      force->angle->compute(eflag,vflag);
      atomKK->modified(force->angle->execution_space,force->angle->datamask_modify);
    }
    if (force->dihedral) {
      atomKK->sync(force->dihedral->execution_space,force->dihedral->datamask_read);
      force->dihedral->compute(eflag,vflag);
      atomKK->modified(force->dihedral->execution_space,force->dihedral->datamask_modify);
    }
    if (force->improper) {
      atomKK->sync(force->improper->execution_space,force->improper->datamask_read);
      force->improper->compute(eflag,vflag);
      atomKK->modified(force->improper->execution_space,force->improper->datamask_modify);
    }
  }

  if (force->kspace) {
    force->kspace->setup();
    if (kspace_compute_flag) {
      atomKK->sync(force->kspace->execution_space,force->kspace->datamask_read);
      force->kspace->compute(eflag,vflag);
      atomKK->modified(force->kspace->execution_space,force->kspace->datamask_modify);
    } else force->kspace->compute_dummy(eflag,vflag,0);
  }

  modify->setup_pre_reverse(eflag,vflag);
  if (force->newton) comm->reverse_comm();

  lmp->kokkos->auto_sync = 0;
  modify->setup(vflag);
  lmp->kokkos->auto_sync = 1;

  update->setupflag = 0;
}

/* ----------------------------------------------------------------------
   run for N steps
------------------------------------------------------------------------- */

void VerletKokkos::run(int n)
{
  bigint ntimestep;
  int nflag,sortflag;

  lmp->kokkos->auto_sync = 0;

  fuse_integrate = 0;
  fuse_force_clear = 0;

  if (atomKK->sortfreq > 0) sortflag = 1;
  else sortflag = 0;

  f_merge_copy = DAT::t_kkacc_1d_3("VerletKokkos::f_merge_copy",atomKK->k_f.extent(0));

  atomKK->sync(Device,ALL_MASK);

  timer->init_timeout();
  for (int i = 0; i < n; i++) {
    if (timer->check_timeout(i)) {
      update->nsteps = i;
      break;
    }

    ntimestep = ++update->ntimestep;
    ev_set(ntimestep);

    // initial time integration

    timer->stamp();
    if (!fuse_integrate)
      modify->initial_integrate(vflag);
    if (modify->has_fixes(FixConst::POST_INTEGRATE)) modify->post_integrate();
    timer->stamp(Timer::MODIFY);

    // regular communication vs neighbor list rebuild

    nflag = neighbor->decide();

    if (nflag == 0) {
      timer->stamp();
      comm->forward_comm();
      timer->stamp(Timer::COMM);
    } else {
      if (modify->has_fixes(FixConst::PRE_EXCHANGE)) {
        timer->stamp();
        modify->pre_exchange();
        timer->stamp(Timer::MODIFY);
      }
      if (triclinic) domain->x2lamda(atomKK->nlocal);
      domain->pbc();
      if (domain->box_change) {
        domain->reset_box();
        comm->setup();
        if (neighbor->style) neighbor->setup_bins();
      }
      timer->stamp();

      comm->exchange();
      if (sortflag && ntimestep >= atomKK->nextsort) atomKK->sort();
      comm->borders();

      if (triclinic) domain->lamda2x(atomKK->nlocal+atomKK->nghost);

      timer->stamp(Timer::COMM);
      if (modify->has_fixes(FixConst::PRE_NEIGHBOR)) {
        modify->pre_neighbor();
        timer->stamp(Timer::MODIFY);
      }
      neighbor->build(1);
      timer->stamp(Timer::NEIGH);
      if (modify->has_fixes(FixConst::POST_NEIGHBOR)) {
        modify->post_neighbor();
        timer->stamp(Timer::MODIFY);
      }
    }

    // check if kernels can be fused, must come after initial_integrate

    fuse_check(i,n);

    // force computations
    // important for pair to come before bonded contributions
    // since some bonded potentials tally pairwise energy/virial
    // and Pair:ev_tally() needs to be called before any tallying

    if (!fuse_force_clear)
      force_clear();

    timer->stamp();

    if (modify->has_fixes(FixConst::PRE_FORCE)) {
      modify->pre_force(vflag);
      timer->stamp(Timer::MODIFY);
    }

    bool execute_on_host = false;
    uint64_t datamask_read_host = 0;
    uint64_t datamask_exclude = 0;

    // host_force_styles() is 0 without overlap, so this also tells whether
    // the host force copies are in use

    execute_on_host = host_force_styles(&datamask_read_host);

    // exclude the forces only when they are merged below

    if (execute_on_host) datamask_exclude = (F_MASK | ENERGY_MASK | VIRIAL_MASK);

    // sync what the pre_force fixes claimed on the forces before excluding them,
    // to where the pair accumulates, as the pair's own sync below would

    if (execute_on_host)
      atomKK->sync(pair_compute_flag ? force->pair->execution_space : Device, datamask_exclude);

    // keep the forces out of sync() and modified() until they are merged

    AtomKokkos::ExcludeMask exclude_guard(atomKK,datamask_exclude);

    // the per-atom data the host styles read is copied to the host further
    // down by sync_pinned(), an asynchronous copy on a separate stream that
    // does not wait for kernels launched earlier, e.g. the forward
    // communication of the ghost atoms.  Wait for them here, before the pair
    // style is launched, so the pair kernel can still overlap with the host
    // styles

    if (execute_on_host) LMPDeviceType().fence();

    // when a non-KOKKOS style runs inside a KOKKOS run, enable auto_sync for
    // the duration of its compute so that any sync()/modified() it triggers
    // (e.g. via the DomainKokkos x2lamda/lamda2x overrides) writes changes
    // through to the legacy host arrays the style reads and writes

    if (pair_compute_flag) {
      int prev_auto_sync = lmp->kokkos->auto_sync;
      if (!force->pair->kokkosable) lmp->kokkos->auto_sync = 1;
      atomKK->sync(force->pair->execution_space,force->pair->datamask_read);
      force->pair->compute(eflag,vflag);
      lmp->kokkos->auto_sync = prev_auto_sync;
      atomKK->modified(force->pair->execution_space,force->pair->datamask_modify);
      timer->stamp(Timer::PAIR);
    }

    if (execute_on_host) {
      if (pair_compute_flag && force->pair->datamask_modify != datamask_exclude)
        Kokkos::fence();
      // sync_pinned() is not routed through the exclude mask, so mask here
      atomKK->sync_pinned(HostKK,~(~datamask_read_host|datamask_exclude),1);
      // zero the host-side force buffer before the host styles accumulate into
      // it, so the later device/host force merge does not re-add stale values.
      // skip this only when the pair style itself runs on the host, since then
      // the pair force we want to merge already lives in this buffer.  the old
      // guard required pair_compute_flag, so with the pair disabled (e.g.
      // "pair_modify compute no") but host-side bonded styles still present the
      // buffer was left stale and its contents were re-added every step.
      if (!pair_compute_flag || (force->pair->execution_space != HostKK &&
          force->pair->execution_space != Host)) {
        Kokkos::deep_copy(LMPHostType(),atomKK->k_f.view_hostkk(),0.0);
        atomKK->k_f.modify_hostkk_legacy();

        // a force style without KOKKOS support (execution_space == Host) adds
        // into the legacy host array, which is a separate allocation whenever
        // the two host views need a transform, so it has to be cleared for the
        // same reason.  Without this, fusing force_clear() into the pair style
        // leaves it stale and its contents are re-added on every step.

        if (decltype(atomKK->k_f)::NEED_TRANSFORM)
          Kokkos::deep_copy(LMPHostType(),atomKK->k_f.view_host(),0.0);
      }
    }

    if (atomKK->molecular) {
      if (force->bond) {
        int prev_auto_sync = lmp->kokkos->auto_sync;
        if (!force->bond->kokkosable) lmp->kokkos->auto_sync = 1;
        atomKK->sync(force->bond->execution_space,force->bond->datamask_read);
        force->bond->compute(eflag,vflag);
        lmp->kokkos->auto_sync = prev_auto_sync;
        atomKK->modified(force->bond->execution_space,force->bond->datamask_modify);
      }
      if (force->angle) {
        int prev_auto_sync = lmp->kokkos->auto_sync;
        if (!force->angle->kokkosable) lmp->kokkos->auto_sync = 1;
        atomKK->sync(force->angle->execution_space,force->angle->datamask_read);
        force->angle->compute(eflag,vflag);
        lmp->kokkos->auto_sync = prev_auto_sync;
        atomKK->modified(force->angle->execution_space,force->angle->datamask_modify);
      }
      if (force->dihedral) {
        int prev_auto_sync = lmp->kokkos->auto_sync;
        if (!force->dihedral->kokkosable) lmp->kokkos->auto_sync = 1;
        atomKK->sync(force->dihedral->execution_space,force->dihedral->datamask_read);
        force->dihedral->compute(eflag,vflag);
        lmp->kokkos->auto_sync = prev_auto_sync;
        atomKK->modified(force->dihedral->execution_space,force->dihedral->datamask_modify);
      }
      if (force->improper) {
        int prev_auto_sync = lmp->kokkos->auto_sync;
        if (!force->improper->kokkosable) lmp->kokkos->auto_sync = 1;
        atomKK->sync(force->improper->execution_space,force->improper->datamask_read);
        force->improper->compute(eflag,vflag);
        lmp->kokkos->auto_sync = prev_auto_sync;
        atomKK->modified(force->improper->execution_space,force->improper->datamask_modify);
      }
      timer->stamp(Timer::BOND);
    }

    if (kspace_compute_flag) {
      int prev_auto_sync = lmp->kokkos->auto_sync;
      if (!force->kspace->kokkosable) lmp->kokkos->auto_sync = 1;
      atomKK->sync(force->kspace->execution_space,force->kspace->datamask_read);
      force->kspace->compute(eflag,vflag);
      lmp->kokkos->auto_sync = prev_auto_sync;
      atomKK->modified(force->kspace->execution_space,force->kspace->datamask_modify);
      timer->stamp(Timer::KSPACE);
    }

    if (execute_on_host) {
      if (f_merge_copy.extent(0) < atomKK->k_f.extent(0))
        f_merge_copy = DAT::t_kkacc_1d_3("VerletKokkos::f_merge_copy",atomKK->k_f.extent(0));
      f = atomKK->k_f.view_device();

      // both host copies can hold a contribution: a /kk/host style accumulates
      // into the Kokkos host view, a style without KOKKOS support into the
      // legacy host array behind atom->f, which is a separate allocation when
      // the two need a transform.  Add the legacy one in.  sync_legacy_to_hostkk()
      // cannot be used here: it would copy one buffer over the other, and it is
      // a no-op anyway since F_MASK is excluded from the modified() calls above.

      if (decltype(atomKK->k_f)::NEED_TRANSFORM) {
        auto h_f_kk = atomKK->k_f.view_hostkk();
        auto h_f_legacy = atomKK->k_f.view_host();
        Kokkos::parallel_for(Kokkos::RangePolicy<LMPHostType>(0,atomKK->k_f.extent(0)),
          ForceAdder<decltype(h_f_kk),decltype(h_f_legacy)>(h_f_kk,h_f_legacy));
      }
      Kokkos::deep_copy(LMPHostType(),f_merge_copy,atomKK->k_f.view_hostkk());
      Kokkos::parallel_for(atomKK->k_f.extent(0),
        ForceAdder<DAT::t_kkacc_1d_3,DAT::t_kkacc_1d_3>(atomKK->k_f.view_device(),f_merge_copy));
      atomKK->k_f.clear_sync_state(); // special case
      atomKK->k_f.modify_device();
    }

    // host and device forces are merged, so sync() and modified() may touch them again

    exclude_guard.release();

    if (modify->has_fixes(FixConst::PRE_REVERSE)) {
      modify->pre_reverse(eflag,vflag);
      timer->stamp(Timer::MODIFY);
    }

    // reverse communication of forces

    if (force->newton) {
      // the device reverse comm fences itself before any MPI call and the host
      // path syncs the forces to the host, so no global fence is needed here
      comm->reverse_comm();
      timer->stamp(Timer::COMM);
    }

    // force modifications, final time integration, diagnostics

    if (modify->has_fixes(FixConst::POST_FORCE_ANY)) modify->post_force(vflag);

    if (fuse_integrate) modify->fused_integrate(vflag);
    else modify->final_integrate();

    if (modify->has_fixes(FixConst::END_OF_STEP)) modify->end_of_step();
    timer->stamp(Timer::MODIFY);

    // all output

    if (ntimestep == output->next) {
      // non-Kokkos computes and fixes may write through the host pointers,
      // auto_sync carries those writes to the device

      int prev_auto_sync = lmp->kokkos->auto_sync;
      lmp->kokkos->auto_sync = 1;
      atomKK->sync(Host,ALL_MASK);

      timer->stamp();
      output->write(ntimestep);
      timer->stamp(Timer::OUTPUT);

      lmp->kokkos->auto_sync = prev_auto_sync;
    }
  }

  atomKK->sync(Host,ALL_MASK);
  lmp->kokkos->auto_sync = 1;
}

/* ----------------------------------------------------------------------
   clear force on own & ghost atoms
   clear other arrays as needed
------------------------------------------------------------------------- */

void VerletKokkos::force_clear()
{
  if (external_force_clear) return;

  // forces and torques are zeroed on the device by force_clear_fix in its
  // pre_force(), which runs next and before any force computation

  if (force_clear_fused) {
    atomKK->k_f.clear_sync_state();
    atomKK->k_torque.clear_sync_state();
    atomKK->modified(Device,F_MASK | TORQUE_MASK);
    return;
  }

  atomKK->k_f.clear_sync_state(); // ignore host forces/torques since device views
  atomKK->k_torque.clear_sync_state(); //   will be cleared below

  // the SPIN forces below are overwritten in the same way, so their host side
  // has to be released here as well -- without this a host side left claimed
  // from the setup is still claimed when the device side is claimed below, and
  // the two disagree with nothing to say which one is current

  if (extraflag) {
    atomKK->k_fm.clear_sync_state();
    atomKK->k_fm_long.clear_sync_state();
  }

  // the host sides only need clearing when a force style accumulates into
  // them, see zero_host() and host_force_styles()

  const int clear_host = host_force_styles();

  // clear force on all particles
  // if either newton flag is set, also include ghosts
  // when using threads always clear all forces.

  if (neighbor->includegroup == 0) {
    int nall = atomKK->nlocal;
    if (force->newton) nall += atomKK->nghost;

    Kokkos::parallel_for(nall, Zero<DAT::t_kkacc_1d_3>(atomKK->k_f.view_device()));
    zero_host(atomKK->k_f,0,nall,clear_host);
    atomKK->modified(Device,F_MASK);

    if (torqueflag) {
      Kokkos::parallel_for(nall, Zero<DAT::t_kkacc_1d_3>(atomKK->k_torque.view_device()));
      zero_host(atomKK->k_torque,0,nall,clear_host);
      atomKK->modified(Device,TORQUE_MASK);
    }

    // reset SPIN forces

    if (extraflag) {
      Kokkos::parallel_for(nall, Zero<DAT::t_kkacc_1d_3>(atomKK->k_fm.view_device()));
      zero_host(atomKK->k_fm,0,nall,clear_host);
      atomKK->modified(Device,FM_MASK);
      Kokkos::parallel_for(nall, Zero<DAT::t_kkacc_1d_3>(atomKK->k_fm_long.view_device()));
      zero_host(atomKK->k_fm_long,0,nall,clear_host);
      atomKK->modified(Device,FML_MASK);
    }

  // neighbor includegroup flag is set
  // clear force only on initial nfirst particles
  // if either newton flag is set, also include ghosts

  } else {
    Kokkos::parallel_for(atomKK->nfirst, Zero<DAT::t_kkacc_1d_3>(atomKK->k_f.view_device()));
    zero_host(atomKK->k_f,0,atomKK->nfirst,clear_host);
    atomKK->modified(Device,F_MASK);

    if (torqueflag) {
      Kokkos::parallel_for(atomKK->nfirst, Zero<DAT::t_kkacc_1d_3>(atomKK->k_torque.view_device()));
      zero_host(atomKK->k_torque,0,atomKK->nfirst,clear_host);
      atomKK->modified(Device,TORQUE_MASK);
    }

    // reset SPIN forces

    if (extraflag) {
      Kokkos::parallel_for(atomKK->nfirst, Zero<DAT::t_kkacc_1d_3>(atomKK->k_fm.view_device()));
      zero_host(atomKK->k_fm,0,atomKK->nfirst,clear_host);
      atomKK->modified(Device,FM_MASK);
      Kokkos::parallel_for(atomKK->nfirst, Zero<DAT::t_kkacc_1d_3>(atomKK->k_fm_long.view_device()));
      zero_host(atomKK->k_fm_long,0,atomKK->nfirst,clear_host);
      atomKK->modified(Device,FML_MASK);
    }

    if (force->newton) {
      auto range = Kokkos::RangePolicy<LMPDeviceType>(atomKK->nlocal, atomKK->nlocal + atomKK->nghost);
      Kokkos::parallel_for(range, Zero<DAT::t_kkacc_1d_3>(atomKK->k_f.view_device()));
      zero_host(atomKK->k_f,atomKK->nlocal,atomKK->nghost,clear_host);
      atomKK->modified(Device,F_MASK);

      if (torqueflag) {
        Kokkos::parallel_for(range, Zero<DAT::t_kkacc_1d_3>(atomKK->k_torque.view_device()));
        zero_host(atomKK->k_torque,atomKK->nlocal,atomKK->nghost,clear_host);
        atomKK->modified(Device,TORQUE_MASK);
      }

      // reset SPIN forces

      if (extraflag) {
        Kokkos::parallel_for(range, Zero<DAT::t_kkacc_1d_3>(atomKK->k_fm.view_device()));
        zero_host(atomKK->k_fm,atomKK->nlocal,atomKK->nghost,clear_host);
        atomKK->modified(Device,FM_MASK);
        Kokkos::parallel_for(range, Zero<DAT::t_kkacc_1d_3>(atomKK->k_fm_long.view_device()));
        zero_host(atomKK->k_fm_long,atomKK->nlocal,atomKK->nghost,clear_host);
        atomKK->modified(Device,FML_MASK);
      }
    }
  }
}

/* ----------------------------------------------------------------------
   can the force computation overlap host and device work at all?

   only when it is allowed and the two sides have separate memory; in a
   build without a device backend the views alias and there is nothing
   to overlap or to merge
------------------------------------------------------------------------- */

int VerletKokkos::overlap_possible()
{
  if (!lmp->kokkos->allow_overlap) return 0;
  return atomKK->k_f.view_hostkk().data() != atomKK->k_f.view_device().data();
}

/* ----------------------------------------------------------------------
   does any force style run on the host side?

   returns 1 when at least one of the pair, bonded and kspace styles has
   Host or HostKK as its execution space and overlap_possible() holds.
   Those styles accumulate their forces into the host copies of the force
   array, which run() merges into the device copy after the force
   computation, so the host copies are live only in that case.  A style
   without KOKKOS support that does not modify forces (no F_MASK in its
   datamask_modify, e.g. the zero styles) needs neither the copy to the
   host nor the merge and is not counted: it is synced like any other
   style before its compute().  KOKKOS styles are always counted, since
   several of them declare an empty datamask_modify and sync themselves.
   When a mask pointer is given, what the counted styles read is ORed
   into it.
------------------------------------------------------------------------- */

int VerletKokkos::host_force_styles(uint64_t *datamask_read_host)
{
  if (!overlap_possible()) return 0;

  int flag = 0;
  auto check = [&](auto *style) {
    if (!style) return;
    if ((style->execution_space != HostKK) && (style->execution_space != Host)) return;
    if (!style->kokkosable && !(style->datamask_modify & F_MASK)) return;
    flag = 1;
    if (datamask_read_host) *datamask_read_host |= style->datamask_read;
  };

  if (pair_compute_flag) check(force->pair);
  if (atomKK->molecular) {
    check(force->bond);
    check(force->angle);
    check(force->dihedral);
    check(force->improper);
  }
  if (kspace_compute_flag) check(force->kspace);

  return flag;
}

/* ----------------------------------------------------------------------
   check if can fuse force_clear() with pair compute()
   Requirements:
   - no pre_force fixes
   - no torques, SPIN forces, or includegroup set
   - pair compute() must be called
   - pair_style must support fusing

   check if can fuse initial_integrate() with final_integrate()
   Requirements:
   - no end_of_step fixes
   - not on last or output step
   - no timers to break out of loop
   - integrate fix style must support fusing
------------------------------------------------------------------------- */

void VerletKokkos::fuse_check(int i, int n)
{
  fuse_force_clear = 1;
  if (modify->has_fixes(FixConst::PRE_FORCE)) fuse_force_clear = 0;
  else if (torqueflag || extraflag || neighbor->includegroup) fuse_force_clear = 0;
  else if (!force->pair || !pair_compute_flag) fuse_force_clear = 0;
  else if (!force->pair->fuse_force_clear_flag) fuse_force_clear = 0;

  fuse_integrate = 1;
  // fusing moves the next initial integrate before end_of_step(), so it is
  // only possible on steps on which no end-of-step fix is invoked
  if (modify->has_fixes(FixConst::END_OF_STEP) && ((ModifyKokkos*)modify)->end_of_step_fires(update->ntimestep))
    fuse_integrate = 0;
  if (i == n-1) fuse_integrate = 0;
  else if (update->ntimestep == output->next) fuse_integrate = 0;
  else if (timer->has_timeout()) fuse_integrate = 0;
  else if (!((ModifyKokkos*)modify)->check_fuse_integrate()) fuse_integrate = 0;
}
