/***************************************************************************
                                 hippo_ext.cpp
                             -------------------
                           Trung Dac Nguyen (Northwestern)

  Functions for LAMMPS access to hippo acceleration routines.

 __________________________________________________________________________
    This file is part of the LAMMPS Accelerator Library (LAMMPS_AL)
 __________________________________________________________________________

    begin                :
    email                : trung.nguyen@northwestern.edu
 ***************************************************************************/

#include <iostream>
#include <cassert>
#include <cmath>

#include "lal_hippo.h"
#include "lammps_gpu.h"

using namespace std;
using namespace LAMMPS_AL;

static Hippo<PRECISION,ACC_PRECISION> HIPPOMF;

// ---------------------------------------------------------------------------
// Allocate memory on host and device and copy constants to device
// ---------------------------------------------------------------------------

namespace LAMMPS_GPU {
int hippo_gpu_init(const int ntypes, const int max_amtype, const int max_amclass,
                    const double *host_pdamp, const double *host_thole,
                    const double *host_dirdamp, const int *host_amtype2class,
                    const double *host_special_repel,
                    const double *host_special_disp,
                    const double *host_special_mpole,
                    const double *host_special_polar_wscale,
                    const double *host_special_polar_piscale,
                    const double *host_special_polar_pscale,
                    const double *host_sizpr, const double *host_dmppr, const double *host_elepr,
                    const double *host_csix, const double *host_adisp,
                    const double *host_pcore, const double *host_palpha,
                    const double *host_chgct, const double *host_dmpct,
                    const int nlocal, const int nall, const int max_nbors,
                    const int maxspecial, const int maxspecial15,
                    const double cell_size, int &gpu_mode, FILE *screen,
                   const double polar_dscale, const double polar_uscale) {
  HIPPOMF.clear();
  gpu_mode=HIPPOMF.device->gpu_mode();
  int first_gpu=HIPPOMF.device->first_device();
  int last_gpu=HIPPOMF.device->last_device();
  int world_me=HIPPOMF.device->world_me();
  int gpu_rank=HIPPOMF.device->gpu_rank();
  int procs_per_gpu=HIPPOMF.device->procs_per_gpu();

  HIPPOMF.device->init_message(screen,"hippo",first_gpu,last_gpu);

  bool message=false;
  if (HIPPOMF.device->replica_me()==0 && screen)
    message=true;

  if (message) {
    fprintf(screen,"Initializing GPU and compiling on process 0...");
    fflush(screen);
  }

  int init_ok=0;
  if (world_me==0)
    init_ok=HIPPOMF.init(ntypes, max_amtype, max_amclass,
                         host_pdamp, host_thole, host_dirdamp,
                         host_amtype2class, host_special_repel, host_special_disp,
                         host_special_mpole, host_special_polar_wscale,
                         host_special_polar_piscale, host_special_polar_pscale,
                         host_sizpr, host_dmppr, host_elepr,
                         host_csix, host_adisp, host_pcore, host_palpha,
                         host_chgct, host_dmpct,
                         nlocal, nall, max_nbors,
                         maxspecial, maxspecial15, cell_size, screen, polar_dscale, polar_uscale);

  HIPPOMF.device->world_barrier();
  if (message)
    fprintf(screen,"Done.\n");

  for (int i=0; i<procs_per_gpu; i++) {
    if (message) {
      if (last_gpu-first_gpu==0)
        fprintf(screen,"Initializing GPU %d on core %d...",first_gpu,i);
      else
        fprintf(screen,"Initializing GPUs %d-%d on core %d...",first_gpu,
                last_gpu,i);
      fflush(screen);
    }
    if (gpu_rank==i && world_me!=0)
      init_ok=HIPPOMF.init(ntypes, max_amtype, max_amclass,
                           host_pdamp, host_thole, host_dirdamp,
                           host_amtype2class, host_special_repel, host_special_disp,
                           host_special_mpole, host_special_polar_wscale,
                           host_special_polar_piscale, host_special_polar_pscale,
                           host_sizpr, host_dmppr, host_elepr,
                           host_csix, host_adisp, host_pcore, host_palpha,
                         host_chgct, host_dmpct,
                           nlocal, nall, max_nbors,
                           maxspecial, maxspecial15, cell_size, screen, polar_dscale, polar_uscale);

    HIPPOMF.device->gpu_barrier();
    if (message)
      fprintf(screen,"Done.\n");
  }
  if (message)
    fprintf(screen,"\n");

  if (init_ok==0)
    HIPPOMF.estimate_gpu_overhead();
  return init_ok;
}

void hippo_gpu_clear() {
  HIPPOMF.clear();
}

int **hippo_gpu_precompute(const int ago, const int inum_full, const int nall, double **host_x,
                           int *host_type, int *host_amtype, int *host_amgroup, double **host_rpole,
                           double ** /*host_uind*/, double ** /*host_uinp*/, double * /*host_pval*/,
                           double *sublo, double *subhi, tagint *tag, int **nspecial,
                           tagint **special, int *nspecial15, tagint **special15,
                           const bool eflag_in, const bool vflag_in, const bool eatom,
                           const bool vatom, int **ilist, int **jnum, bool &success, double *host_q,
                           double *boxlo, double *prd)
{
  return HIPPOMF.precompute(ago, inum_full, nall, host_x, host_type,
                            host_amtype, host_amgroup, host_rpole,
                            nullptr, nullptr, nullptr, sublo, subhi, tag,
                            nspecial, special, nspecial15, special15,
                            eflag_in, vflag_in, eatom, vatom,
                            ilist, jnum, success, host_q, boxlo, prd);
}

void hippo_gpu_compute_repulsion(const int ago, const int inum_full, const int nall,
                                 double **host_x, int *host_type, int *host_amtype,
                                 int *host_amgroup, double **host_rpole, double *sublo,
                                 double *subhi, tagint *tag, int **nspecial, tagint **special,
                                 int *nspecial15, tagint **special15, const bool eflag,
                                 const bool vflag, const bool eatom, const bool vatom, int **ilist,
                                 int **jnum, bool &success, const double aewald, const double off2,
                                 double *host_q, double *boxlo, double *prd, double cut2, double c0,
                                 double c1, double c2, double c3, double c4, double c5,
                                 void **tep_ptr)
{
  HIPPOMF.compute_repulsion(ago, inum_full, nall, host_x, host_type,
                          host_amtype, host_amgroup, host_rpole, sublo, subhi,
                          tag, nspecial, special, nspecial15, special15,
                          eflag, vflag, eatom, vatom, ilist, jnum,
                          success, aewald, off2, host_q, boxlo, prd,
                          cut2, c0, c1, c2, c3, c4, c5, tep_ptr);
}

void hippo_gpu_compute_dispersion_real(int *host_amtype, int *host_amgroup,
                                        double **host_rpole, const double aewald,
                                        const double off2) {
  HIPPOMF.compute_dispersion_real(host_amtype, host_amgroup, host_rpole,
                                         aewald, off2);
}

void hippo_gpu_compute_charge_transfer(const double felec, const double off, const double cut) {
  HIPPOMF.compute_charge_transfer(felec, off, cut);
}

void hippo_gpu_compute_multipole_real(const int ago, const int inum_full, const int nall,
                                      double **host_x, int *host_type, int *host_amtype,
                                      int *host_amgroup, double **host_rpole, double *host_pval,
                                      double *sublo, double *subhi, tagint *tag, int **nspecial,
                                      tagint **special, int *nspecial15, tagint **special15,
                                      const bool eflag, const bool vflag, const bool eatom,
                                      const bool vatom, int **ilist, int **jnum, bool &success,
                                      const double aewald, const double felec, const double off2,
                                      double *host_q, double *boxlo, double *prd, void **tep_ptr)
{
  HIPPOMF.compute_multipole_real(ago, inum_full, nall, host_x, host_type,
                          host_amtype, host_amgroup, host_rpole, host_pval, sublo, subhi,
                          tag, nspecial, special, nspecial15, special15,
                          eflag, vflag, eatom, vatom, ilist, jnum,
                          success, aewald, felec, off2, host_q, boxlo, prd, tep_ptr);
}

void hippo_gpu_compute_udirect2b(int *host_amtype, int *host_amgroup, double **host_rpole,
                           double **host_uind, double **host_uinp, double *host_pval,
                           const double aewald, const double off2, void **fieldp_ptr) {
  HIPPOMF.compute_udirect2b(host_amtype, host_amgroup, host_rpole,
                            host_uind, host_uinp, host_pval,
                            aewald, off2, fieldp_ptr);
}

void hippo_gpu_compute_umutual2b(int *host_amtype, int *host_amgroup, double **host_rpole,
                                  double **host_uind, double **host_uinp, double *host_pval,
                                  const double aewald, const double off2, void **fieldp_ptr) {
  HIPPOMF.compute_umutual2b(host_amtype, host_amgroup, host_rpole, host_uind, host_uinp, host_pval,
                            aewald, off2, fieldp_ptr);
}

bool hippo_gpu_compute_umutual1(const int nx, const int ny, const int nz, const double *qfac,
                                  const int qfac_version, const double a[3][3], const double self) {
  return HIPPOMF.compute_umutual1(nx, ny, nz, qfac, qfac_version, a, self);
}

bool hippo_gpu_compute_induce(const int *ngrid, const double *qfac, const int qfac_version,
                              const double a[3][3], const double self, const double aewald,
                              const double off2_polar, const double off2_precond,
                              const bool precond, const bool guess, const double udiag,
                              const double peek, const int maxiter, const double tolerance,
                              const double scale, const double felec, const int *owner,
                              const double *pol, const int start, double **udir, double **uind,
                              int &iter, double &eps, double &epsold) {
  Hippo<PRECISION,ACC_PRECISION>::SolverParams p;
  p.nx=ngrid[0];
  p.ny=ngrid[1];
  p.nz=ngrid[2];
  p.qfac=qfac;
  p.qfac_version=qfac_version;
  for (int i=0; i<3; i++)
    for (int j=0; j<3; j++) p.a[i][j]=a[i][j];
  p.self=self;
  p.aewald=aewald;
  p.off2_polar=off2_polar;
  p.off2_precond=off2_precond;
  p.precond=precond;
  p.guess=guess;
  p.udiag=udiag;
  p.peek=peek;
  p.maxiter=maxiter;
  p.tolerance=tolerance;
  p.scale=scale;
  p.felec=felec;
  return HIPPOMF.compute_induce(p,owner,pol,start,udir,uind,iter,eps,epsold);
}

// reciprocal space solvers for the entire grid

static Hippo<PRECISION,ACC_PRECISION>::PMEGrid
pme_grid(const int *ngrid, const int order, const double *qfac, const double *vfac,
         const int version, const double recip[3][3]) {
  Hippo<PRECISION,ACC_PRECISION>::PMEGrid g;
  g.nx=ngrid[0];
  g.ny=ngrid[1];
  g.nz=ngrid[2];
  g.order=order;
  g.qfac=qfac;
  g.vfac=vfac;
  g.version=version;
  for (int i=0; i<3; i++)
    for (int j=0; j<3; j++) g.recip[i][j]=recip[i][j];
  return g;
}

bool hippo_gpu_pme_mpole(const int *ngrid, const int order, const double *qfac,
                         const double *vfac, const int version, const double recip[3][3],
                         const double *frac, const int *igrid, double **fmp, double *ev,
                         double **fphi) {
  return HIPPOMF.compute_pme_mpole(pme_grid(ngrid,order,qfac,vfac,version,recip),
                                   frac,igrid,fmp,ev,fphi);
}

bool hippo_gpu_pme_uind(const int *ngrid, const int order, const double *qfac,
                        const int version, const double recip[3][3], const double a[3][3],
                        double **fphid, double **fphip, double **fphidp) {
  return HIPPOMF.compute_pme_uind(pme_grid(ngrid,order,qfac,nullptr,version,recip),
                                  a,fphid,fphip,fphidp);
}

bool hippo_gpu_pme_disp(const int *ngrid, const int order, const double *qfac,
                        const double *vfac, const int version, const double recip[3][3],
                        const double *frac, const int *igrid, double *ev) {
  return HIPPOMF.compute_pme_coeff(pme_grid(ngrid,order,qfac,vfac,version,recip),frac,igrid,ev);
}

bool hippo_gpu_collect_torques(const bool on) {
  return HIPPOMF.collect_torques(on);
}

void hippo_gpu_collected_torques(void **tq_ptr) {
  HIPPOMF.collected_torques(tq_ptr);
}

void hippo_gpu_rotate_multipoles(const int version, const int *frame, const double *mpole,
                                 const int *owner) {
  HIPPOMF.rotate_multipoles(version,frame,mpole,owner);
}

void hippo_gpu_update_extra(int *host_amtype, int *host_amgroup, double **host_rpole,
                            double *host_pval) {
  HIPPOMF.update_extra(host_amtype,host_amgroup,host_rpole,host_pval);
}

bool hippo_gpu_mpole_kspace(const int *ngrid, const int order, const double *qfac,
                            const int version, const double recip[3][3], const double *frac,
                            const int *igrid, const double *mat, const double felec) {
  return HIPPOMF.compute_mpole_kspace(pme_grid(ngrid,order,qfac,nullptr,version,recip),
                                      frac,igrid,mat,felec);
}

bool hippo_gpu_polar_kspace(const int *ngrid, const int order, const double *qfac,
                            const double *vfac, const int version, const double recip[3][3],
                            const double felec, const double self, double *evgrid,
                            double *ev) {
  return HIPPOMF.compute_polar_kspace(pme_grid(ngrid,order,qfac,vfac,version,recip),
                                      felec,self,evgrid,ev);
}

void hippo_gpu_update_fieldp(void **fieldp_ptr) {
  HIPPOMF.update_fieldp(fieldp_ptr);
}

void hippo_gpu_compute_polar_real(int *host_amtype, int *host_amgroup, double **host_rpole,
                                  double **host_uind, double **host_uinp, double *host_pval,
                                  const bool eflag_in, const bool vflag_in,
                                  const bool eatom, const bool vatom,
                                  const double aewald, const double felec, const double off2,
                                  void **tep_ptr) {
  HIPPOMF.compute_polar_real(host_amtype, host_amgroup, host_rpole,  host_uind, host_uinp, host_pval,
                             eflag_in, vflag_in, eatom, vatom, aewald, felec, off2, tep_ptr);
}

void hippo_gpu_precompute_kspace(const int inum_full, const int bsorder,
                          double ***host_thetai1, double ***host_thetai2,
                          double ***host_thetai3, int** igrid,
                          const int nzlo_out, const int nzhi_out,
                          const int nylo_out, const int nyhi_out,
                          const int nxlo_out, const int nxhi_out) {
   HIPPOMF.precompute_kspace(inum_full, bsorder, host_thetai1, host_thetai2,
                             host_thetai3, igrid, nzlo_out, nzhi_out,
                             nylo_out, nyhi_out, nxlo_out, nxhi_out);
}

void hippo_gpu_fphi_uind(double ****host_grid_brick, void **host_fdip_phi1,
                         void **host_fdip_phi2, void **host_fdip_sum_phi) {
   HIPPOMF.compute_fphi_uind(host_grid_brick, host_fdip_phi1, host_fdip_phi2, host_fdip_sum_phi);
}

void hippo_gpu_fphi_uind(float ****host_grid_brick, void **host_fdip_phi1,
                         void **host_fdip_phi2, void **host_fdip_sum_phi) {
   HIPPOMF.compute_fphi_uind(host_grid_brick, host_fdip_phi1, host_fdip_phi2, host_fdip_sum_phi);
}

double hippo_gpu_bytes() {
  return HIPPOMF.host_memory_usage();
}

} // namespace LAMMPS_GPU
