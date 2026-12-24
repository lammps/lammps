/***************************************************************************
                                 hippo.cpp
                             -------------------
                          Trung Dac Nguyen (Northwestern)

  Class for acceleration of the hippo pair style.

 __________________________________________________________________________
    This file is part of the LAMMPS Accelerator Library (LAMMPS_AL)
 __________________________________________________________________________

    begin                :
    email                : trung.nguyen@northwestern.edu
 ***************************************************************************/

#if defined(USE_OPENCL)
#include "hippo_cl.h"
#elif defined(USE_CUDART)
const char *hippo=0;
#else
#include "hippo_cubin.h"
#endif

#include "lal_hippo.h"
#include <cassert>
#include <cmath>

// the kernels of the solver need the FFTs on the device

#if !defined(USE_OPENCL) && !defined(USE_CUDART) && !defined(USE_HIP)
#define LAL_HIPPO_SOLVER
#endif

namespace LAMMPS_AL {
#define HippoT Hippo<numtyp, acctyp>

extern Device<PRECISION,ACC_PRECISION> device;

template <class numtyp, class acctyp>
HippoT::Hippo() : BaseAmoeba<numtyp,acctyp>(),
  _allocated(false) {
}

template <class numtyp, class acctyp>
HippoT::~Hippo() {
  clear();
  k_repulsion.clear();
  k_dispersion.clear();
  k_charge_transfer.clear();
  k_precond.clear();
  k_pcg_scatter.clear();
  k_pcg_residual.clear();
  k_pcg_product.clear();
  k_pcg_update.clear();
  k_pcg_norm.clear();
  k_pcg_direction.clear();
  k_pcg_peek.clear();
}

template <class numtyp, class acctyp>
int HippoT::bytes_per_atom(const int max_nbors) const {
  return this->bytes_per_atom_atomic(max_nbors);
}

template <class numtyp, class acctyp>
int HippoT::init(const int ntypes, const int max_amtype, const int max_amclass,
                 const double *host_pdamp, const double *host_thole,
                 const double *host_dirdamp, const int *host_amtype2class,
                 const double *host_special_repel, const double *host_special_disp,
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
                 const double cell_size, FILE *_screen,
                 const double polar_dscale, const double polar_uscale) {
  int success;
  success=this->init_atomic(nlocal,nall,max_nbors,maxspecial,maxspecial15,
                            cell_size,
                            _screen,hippo,
                            "k_hippo_multipole", "k_hippo_udirect2b",
                            "k_hippo_umutual2b", "k_hippo_polar",
                            "k_hippo_fphi_uind", "k_hippo_fphi_mpole",
                            "k_hippo_short_nbor", "k_hippo_special15");
  if (success!=0)
    return success;

  // specific to HIPPO
  k_repulsion.set_function(*(this->pair_program),"k_hippo_repulsion");
  k_dispersion.set_function(*(this->pair_program),"k_hippo_dispersion");
  k_charge_transfer.set_function(*(this->pair_program),"k_hippo_charge_transfer");
  #ifdef LAL_HIPPO_SOLVER
  k_precond.set_function(*(this->pair_program),"k_hippo_precond");
  k_pcg_scatter.set_function(*(this->pme_program),"k_pcg_scatter");
  k_pcg_residual.set_function(*(this->pme_program),"k_pcg_residual");
  k_pcg_product.set_function(*(this->pme_program),"k_pcg_product");
  k_pcg_update.set_function(*(this->pme_program),"k_pcg_update");
  k_pcg_norm.set_function(*(this->pme_program),"k_pcg_norm");
  k_pcg_direction.set_function(*(this->pme_program),"k_pcg_direction");
  k_pcg_peek.set_function(*(this->pme_program),"k_pcg_peek");
  #endif

  // If atom type constants fit in shared memory use fast kernel
  int lj_types=ntypes;
  shared_types=false;
  int max_shared_types=this->device->max_shared_types();
  if (lj_types<=max_shared_types && this->_block_size>=max_shared_types) {
    lj_types=max_shared_types;
    shared_types=true;
  }
  _lj_types=lj_types;

  // Allocate a host write buffer for data initialization

  UCL_H_Vec<numtyp4> host_write(max_amtype, *(this->ucl_device), UCL_WRITE_ONLY);
  for (int i = 0; i < max_amtype; i++) {
    host_write[i].x = host_pdamp[i];
    host_write[i].y = host_thole[i];
    host_write[i].z = host_dirdamp[i];
    host_write[i].w = host_amtype2class[i];
  }

  coeff_amtype.alloc(max_amtype,*(this->ucl_device), UCL_READ_ONLY);
  ucl_copy(coeff_amtype,host_write,false);

  for (int i = 0; i < max_amtype; i++) {
    host_write[i].x = host_sizpr[i];
    host_write[i].y = host_dmppr[i];
    host_write[i].z = host_elepr[i];
    host_write[i].w = (numtyp)0;
  }

  coeff_rep.alloc(max_amtype,*(this->ucl_device), UCL_READ_ONLY);
  ucl_copy(coeff_rep,host_write,false);

  UCL_H_Vec<numtyp4> host_write2(max_amclass, *(this->ucl_device), UCL_WRITE_ONLY);
  for (int i = 0; i < max_amclass; i++) {
    host_write2[i].x = host_csix[i];
    host_write2[i].y = host_adisp[i];
    host_write2[i].z = host_pcore[i];
    host_write2[i].w = host_palpha[i];
  }

  coeff_amclass.alloc(max_amclass,*(this->ucl_device), UCL_READ_ONLY);
  ucl_copy(coeff_amclass,host_write2,false);

  for (int i = 0; i < max_amclass; i++) {
    host_write2[i].x = host_chgct[i];
    host_write2[i].y = host_dmpct[i];
    host_write2[i].z = (numtyp)0;
    host_write2[i].w = (numtyp)0;
  }

  coeff_qxfer.alloc(max_amclass,*(this->ucl_device), UCL_READ_ONLY);
  ucl_copy(coeff_qxfer,host_write2,false);

  UCL_H_Vec<numtyp4> dview(5, *(this->ucl_device), UCL_WRITE_ONLY);
  sp_polar.alloc(5,*(this->ucl_device),UCL_READ_ONLY);
  for (int i=0; i<5; i++) {
    dview[i].x=host_special_polar_wscale[i];
    dview[i].y=host_special_polar_piscale[i];
    dview[i].z=host_special_polar_pscale[i];
    dview[i].w=host_special_mpole[i];
  }
  ucl_copy(sp_polar,dview,5,false);

  sp_nonpolar.alloc(5,*(this->ucl_device),UCL_READ_ONLY);
  for (int i=0; i<5; i++) {
    dview[i].x=host_special_repel[i];
    dview[i].y=host_special_disp[i];
    dview[i].z=(numtyp)0;
    dview[i].w=(numtyp)0;
  }
  ucl_copy(sp_nonpolar,dview,5,false);

  _polar_dscale = polar_dscale;
  _polar_uscale = polar_uscale;

  _allocated=true;
  this->_max_bytes=coeff_amtype.row_bytes() + coeff_rep.row_bytes()
    + coeff_amclass.row_bytes() + coeff_qxfer.row_bytes() + sp_polar.row_bytes()
    + sp_nonpolar.row_bytes() + this->_tep.row_bytes()
    + this->_fieldp.row_bytes() + this->_thetai1.row_bytes()
    + this->_thetai2.row_bytes()  + this->_thetai3.row_bytes()
    + this->_igrid.row_bytes() + this->_cgrid_brick.row_bytes();
  return 0;
}

template <class numtyp, class acctyp>
void HippoT::clear() {
  if (!_allocated)
    return;
  _allocated=false;

  coeff_amtype.clear();
  coeff_rep.clear();
  coeff_amclass.clear();
  coeff_qxfer.clear();
  sp_polar.clear();
  sp_nonpolar.clear();

  _pcg_udir.clear();
  _pcg_uind.clear();
  _pcg_poli.clear();
  _pcg_rsd.clear();
  _pcg_zrsd.clear();
  _pcg_conj.clear();
  _pcg_vec.clear();
  _pcg_sum.clear();
  _pcg_owner.clear();
  dev_precond_nbor.clear();

  this->clear_atomic();
}

template <class numtyp, class acctyp>
double HippoT::host_memory_usage() const {
  return this->host_memory_usage_atomic()+sizeof(Hippo<numtyp,acctyp>);
}

// ---------------------------------------------------------------------------
// Compute the repulsion term, returning tep
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::compute_repulsion(const int /*ago*/, const int inum_full,
                               const int /*nall*/, double ** /*host_x*/,
                               int * /*host_type*/, int * /*host_amtype*/,
                               int * /*host_amgroup*/, double ** /*host_rpole*/,
                               double * /*sublo*/, double * /*subhi*/, tagint * /*tag*/,
                               int ** /*nspecial*/, tagint ** /*special*/,
                               int * /*nspecial15*/, tagint ** /*special15*/,
                               const bool eflag_in, const bool vflag_in,
                               const bool eatom, const bool vatom,
                               int ** /*ilist*/, int ** /*jnum*/,
                               bool & /*success*/,
                               const double /*aewald*/, const double off2_repulse,
                               double * /*host_q*/, double * /*boxlo*/, double * /*prd*/,
                               double cut2, double c0, double c1, double c2,
                               double c3, double c4, double c5, void **tep_ptr) {
  this->acc_timers();
  int eflag, vflag;
  if (eatom) eflag=2;
  else if (eflag_in) eflag=1;
  else eflag=0;
  if (vatom) vflag=2;
  else if (vflag_in) vflag=1;
  else vflag=0;

  #ifdef LAL_NO_BLOCK_REDUCE
  if (eflag) eflag=2;
  if (vflag) vflag=2;
  #endif

  this->set_kernel(eflag,vflag);

  // ------------------- Resize _tep array ------------------------

  if (inum_full>this->_max_tep_size) {
    this->_max_tep_size=static_cast<int>(static_cast<double>(inum_full)*1.10);
    this->_tep.resize(this->_max_tep_size*3);
  }
  *tep_ptr=this->_tep.host.begin();

  this->_off2_repulse = off2_repulse;
  _cut2 = cut2;
  _c0 = c0;
  _c1 = c1;
  _c2 = c2;
  _c3 = c3;
  _c4 = c4;
  _c5 = c5;
  repulsion(this->_eflag,this->_vflag);

  // copy tep from device to host
  this->_tep.update_host(this->_max_tep_size*3,false);
}

// ---------------------------------------------------------------------------
// Launch the repulsion kernel
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
int HippoT::repulsion(const int eflag, const int vflag) {
  int ainum=this->ans->inum();
  if (ainum == 0)
    return 0;

  int _nall=this->atom->nall();
  int nbor_pitch=this->nbor->nbor_pitch();

  // Compute the block size and grid size to keep all cores busy
  const int BX=this->block_size();
  int GX=static_cast<int>(ceil(static_cast<double>(this->ans->inum())/
                               (BX/this->_threads_per_atom)));
  this->time_pair.start();

  // Build the short neighbor list for the cutoff off2_disp,
  //   at this point repuslion is the first kernel in a time step for HIPPO

  this->k_short_nbor.set_size(GX,BX);
  this->k_short_nbor.run(&this->atom->x, &this->nbor->dev_nbor,
                         &this->_nbor_data->begin(),
                         &this->dev_short_nbor, &this->_off2_repulse, &ainum,
                         &nbor_pitch, &this->_threads_per_atom);

  k_repulsion.set_size(GX,BX);
  k_repulsion.run(&this->atom->x, &this->atom->extra,
                  &coeff_rep, &sp_nonpolar,
                  &this->nbor->dev_nbor, &this->_nbor_data->begin(),
                  &this->dev_short_nbor,
                  &this->ans->force, &this->ans->engv, &this->_tep,
                  &eflag, &vflag, &ainum, &_nall, &nbor_pitch,
                  &this->_threads_per_atom,  &this->_aewald,
                  &this->_off2_repulse, &_cut2,
                  &_c0, &_c1, &_c2, &_c3, &_c4, &_c5);
  this->time_pair.stop();

  return GX;
}

// ---------------------------------------------------------------------------
// Compute dispersion real-space
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::compute_dispersion_real(int *host_amtype, int *host_amgroup,
                                      double **host_rpole, const double aewald,
                                      const double off2_disp) {

  // cast necessary data arrays from host to device

  this->cast_extra_data(host_amtype, host_amgroup, host_rpole,
                        nullptr, nullptr, nullptr);
  this->atom->add_extra_data();

  this->_off2_disp = off2_disp;
  this->_aewald = aewald;
  dispersion_real(this->_eflag,this->_vflag);

  // only copy them back if this is the last kernel
  //   otherwise, commenting out these two lines to leave the answers
  //   (forces, energies and virial) on the device until the last kernel
  //this->ans->copy_answers(eflag_in,vflag_in,eatom,vatom,red_blocks);
  //this->device->add_ans_object(this->ans);
}

// ---------------------------------------------------------------------------
// Launch the dispersion real-space kernel
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
int HippoT::dispersion_real(const int eflag, const int vflag) {
  int ainum=this->ans->inum();
  if (ainum == 0)
    return 0;

  int _nall=this->atom->nall();
  int nbor_pitch=this->nbor->nbor_pitch();

  // Compute the block size and grid size to keep all cores busy
  const int BX=this->block_size();
  int GX=static_cast<int>(ceil(static_cast<double>(this->ans->inum())/
                               (BX/this->_threads_per_atom)));
  this->time_pair.start();

  // Build the short neighbor list for the cutoff off2_disp,
  //   at this point dispersion is the first kernel in a time step

  this->k_short_nbor.set_size(GX,BX);
  this->k_short_nbor.run(&this->atom->x, &this->nbor->dev_nbor,
                         &this->_nbor_data->begin(),
                         &this->dev_short_nbor, &this->_off2_disp, &ainum,
                         &nbor_pitch, &this->_threads_per_atom);

  k_dispersion.set_size(GX,BX);
  k_dispersion.run(&this->atom->x, &this->atom->extra,
                   &coeff_amtype, &coeff_amclass, &sp_nonpolar,
                   &this->nbor->dev_nbor, &this->_nbor_data->begin(),
                   &this->dev_short_nbor,
                   &this->ans->force, &this->ans->engv,
                   &eflag, &vflag, &ainum, &_nall, &nbor_pitch,
                   &this->_threads_per_atom,  &this->_aewald,
                   &this->_off2_disp);
  this->time_pair.stop();

  return GX;
}

// ---------------------------------------------------------------------------
// Launch the charge transfer kernel
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::compute_charge_transfer(const double felec, const double off, const double cut) {
  int ainum=this->ans->inum();
  if (ainum == 0)
    return;

  int _nall=this->atom->nall();
  int nbor_pitch=this->nbor->nbor_pitch();
  numtyp qfelec=felec, qoff=off, qoff2=off*off, qcut2=cut*cut;
  numtyp rtaper = (off > cut) ? 1.0/(off-cut) : 0.0;

  // Compute the block size and grid size to keep all cores busy
  const int BX=this->block_size();
  const int GX=static_cast<int>(ceil(static_cast<double>(ainum)/(BX/this->_threads_per_atom)));
  this->time_pair.start();

  // Use the short neighbor list of the polar terms if it has the same cutoff.
  //   Otherwise build one, and signal that the list for the polar terms was lost

  if (!this->short_nbor_polar_avail || qoff2 != this->_off2_polar) {
    this->k_short_nbor.set_size(GX,BX);
    this->k_short_nbor.run(&this->atom->x, &this->nbor->dev_nbor,
                           &this->_nbor_data->begin(),
                           &this->dev_short_nbor, &qoff2, &ainum,
                           &nbor_pitch, &this->_threads_per_atom);
    this->short_nbor_polar_avail = false;
  }

  k_charge_transfer.set_size(GX,BX);
  k_charge_transfer.run(&this->atom->x, &this->atom->extra,
                        &coeff_amtype, &coeff_qxfer, &sp_polar,
                        &this->nbor->dev_nbor, &this->_nbor_data->begin(),
                        &this->dev_short_nbor,
                        &this->ans->force, &this->ans->engv,
                        &this->_eflag, &this->_vflag, &ainum, &_nall, &nbor_pitch,
                        &this->_threads_per_atom, &qfelec, &qoff2, &qcut2,
                        &qoff, &rtaper);
  this->time_pair.stop();
}

// ---------------------------------------------------------------------------
// Compute the multipole real-space term, returning tep
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::compute_multipole_real(const int /*ago*/, const int inum_full,
                                    const int /*nall*/, double ** /*host_x*/,
                                    int * /*host_type*/, int * /*host_amtype*/,
                                    int * /*host_amgroup*/, double ** /*host_rpole*/,
                                    double* host_pval, double * /*sublo*/,
                                    double * /*subhi*/, tagint * /*tag*/,
                                    int ** /*nspecial*/, tagint ** /*special*/,
                                    int * /*nspecial15*/, tagint ** /*special15*/,
                                    const bool /*eflag_in*/, const bool /*vflag_in*/,
                                    const bool /*eatom*/, const bool /*vatom*/,
                                    int ** /*ilist*/, int ** /*jnum*/,
                                    bool & /*success*/,
                                     const double aewald, const double felec,
                                    const double off2_mpole, double * /*host_q*/,
                                    double * /*boxlo*/, double * /*prd*/, void **tep_ptr) {

  // cast necessary data arrays from host to device

  this->cast_extra_data(nullptr, nullptr, nullptr, nullptr, nullptr, host_pval);
  this->atom->add_extra_data();

  // ------------------- Resize _tep array ------------------------

  if (inum_full>this->_max_tep_size) {
    this->_max_tep_size=static_cast<int>(static_cast<double>(inum_full)*1.10);
    this->_tep.resize(this->_max_tep_size*3);
  }
  *tep_ptr=this->_tep.host.begin();

  this->_off2_mpole = off2_mpole;
  this->_felec = felec;
  this->_aewald = aewald;
  multipole_real(this->_eflag,this->_vflag);

  // copy tep from device to host
  this->_tep.update_host(this->_max_tep_size*3,false);
}

// ---------------------------------------------------------------------------
// Launch the multipole real-space kernel
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
int HippoT::multipole_real(const int eflag, const int vflag) {
  int ainum=this->ans->inum();
  if (ainum == 0)
    return 0;

  int _nall=this->atom->nall();
  int nbor_pitch=this->nbor->nbor_pitch();

  // Compute the block size and grid size to keep all cores busy
  const int BX=this->block_size();
  int GX=static_cast<int>(ceil(static_cast<double>(this->ans->inum())/
                               (BX/this->_threads_per_atom)));
  this->time_pair.start();

  // Build the short neighbor list for the cutoff off2_mpole

  this->k_short_nbor.set_size(GX,BX);
  this->k_short_nbor.run(&this->atom->x, &this->nbor->dev_nbor,
                         &this->_nbor_data->begin(),
                         &this->dev_short_nbor, &this->_off2_mpole, &ainum,
                         &nbor_pitch, &this->_threads_per_atom);

  this->k_multipole.set_size(GX,BX);
  this->k_multipole.run(&this->atom->x, &this->atom->extra,
                        &coeff_amtype, &coeff_amclass, &sp_polar,
                        &this->nbor->dev_nbor, &this->_nbor_data->begin(),
                        &this->dev_short_nbor,
                        &this->ans->force, &this->ans->engv, &this->_tep,
                        &eflag, &vflag, &ainum, &_nall, &nbor_pitch,
                        &this->_threads_per_atom,  &this->_aewald, &this->_felec,
                        &this->_off2_mpole, &_polar_dscale, &_polar_uscale);
  this->time_pair.stop();

  return GX;
}

// ---------------------------------------------------------------------------
// Compute the direct real space part of the permanent field
//   returning field and fieldp
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::compute_udirect2b(int * /*host_amtype*/, int * /*host_amgroup*/, double ** /*host_rpole*/,
                                double **host_uind, double **host_uinp, double* host_pval,
                                const double aewald, const double off2_polar,
                                void** fieldp_ptr) {

  // all the necessary data arrays are already copied from host to device

  this->cast_extra_data(nullptr, nullptr, nullptr, host_uind, host_uinp, host_pval);
  this->atom->add_extra_data();

  if (this->_max_tep_size>this->_max_fieldp_size) {
    this->_max_fieldp_size = this->_max_tep_size;
    this->_fieldp.resize(this->_max_fieldp_size*6);
  }
  *fieldp_ptr=this->_fieldp.host.begin();

  this->_off2_polar = off2_polar;
  this->_aewald = aewald;
  udirect2b(this->_eflag,this->_vflag);

  // copy field and fieldp from device to host (_fieldp store both arrays, one after another)

  this->_fieldp.update_host(this->_max_fieldp_size*6,false);
}

// ---------------------------------------------------------------------------
// Launch the real-space permanent field kernel
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
int HippoT::udirect2b(const int /*eflag*/, const int /*vflag*/) {
  int ainum=this->ans->inum();
  if (ainum == 0)
    return 0;

  int _nall=this->atom->nall();
  int nbor_pitch=this->nbor->nbor_pitch();

  // Compute the block size and grid size to keep all cores busy
  const int BX=this->block_size();
  int GX=static_cast<int>(ceil(static_cast<double>(this->ans->inum())/
                               (BX/this->_threads_per_atom)));
  this->time_pair.start();

  // Build the short neighbor list for the cutoff _off2_polar, if not done yet
  //   this is the first kernel in a time step where _off2_polar is used

  if (!this->short_nbor_polar_avail) {
    this->k_short_nbor.set_size(GX,BX);
    this->k_short_nbor.run(&this->atom->x, &this->nbor->dev_nbor,
                           &this->_nbor_data->begin(),
                           &this->dev_short_nbor, &this->_off2_polar, &ainum,
                           &nbor_pitch, &this->_threads_per_atom);
    this->short_nbor_polar_avail = true;
  }

  this->k_udirect2b.set_size(GX,BX);
  this->k_udirect2b.run(&this->atom->x, &this->atom->extra,
                        &coeff_amtype, &coeff_amclass, &sp_polar,
                        &this->nbor->dev_nbor, &this->_nbor_data->begin(),
                        &this->dev_short_nbor,
                        &this->_fieldp, &ainum, &_nall, &nbor_pitch,
                        &this->_threads_per_atom, &this->_aewald, &this->_off2_polar,
                        &_polar_dscale, &_polar_uscale);

  this->time_pair.stop();
  return GX;
}

// ---------------------------------------------------------------------------
// Compute the direct real space term of the induced field
//   returning field and fieldp
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::compute_umutual2b(int * /*host_amtype*/, int * /*host_amgroup*/, double ** /*host_rpole*/,
                               double **host_uind, double **host_uinp, double * /*host_pval*/,
                               const double aewald, const double off2_polar, void ** /*fieldp_ptr*/) {

  // cast necessary data arrays from host to device

  this->cast_extra_data(nullptr, nullptr, nullptr, host_uind, host_uinp, nullptr);
  this->atom->add_extra_data();

  this->_off2_polar = off2_polar;
  this->_aewald = aewald;
  umutual2b(this->_eflag,this->_vflag);

  // copy field and fieldp from device to host (_fieldp store both arrays, one after another)
  // NOTE: move this step to update_fieldp() to delay device-host transfer
  // *fieldp_ptr=this->_fieldp.host.begin();
  // this->_fieldp.update_host(this->_max_fieldp_size*8,false);
}

// ---------------------------------------------------------------------------
// Launch the real-space induced field kernel
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
int HippoT::umutual2b(const int /*eflag*/, const int /*vflag*/) {
  int ainum=this->ans->inum();
  if (ainum == 0)
    return 0;

  int _nall=this->atom->nall();
  int nbor_pitch=this->nbor->nbor_pitch();

  // Compute the block size and grid size to keep all cores busy
  const int BX=this->block_size();
  int GX=static_cast<int>(ceil(static_cast<double>(this->ans->inum())/
                               (BX/this->_threads_per_atom)));
  this->time_pair.start();

  // Build the short neighbor list if not done yet
  if (!this->short_nbor_polar_avail) {
    this->k_short_nbor.set_size(GX,BX);
    this->k_short_nbor.run(&this->atom->x, &this->nbor->dev_nbor,
                           &this->_nbor_data->begin(), &this->dev_short_nbor,
                           &this->_off2_polar, &ainum, &nbor_pitch,
                           &this->_threads_per_atom);
    this->short_nbor_polar_avail = true;
  }

  this->k_umutual2b.set_size(GX,BX);
  this->k_umutual2b.run(&this->atom->x, &this->atom->extra,
                        &coeff_amtype, &coeff_amclass, &sp_polar,
                        &this->nbor->dev_nbor, &this->_nbor_data->begin(),
                        &this->dev_short_nbor, &this->_fieldp, &ainum, &_nall,
                        &nbor_pitch, &this->_threads_per_atom, &this->_aewald,
                        &this->_off2_polar, &_polar_dscale, &_polar_uscale);

  this->time_pair.stop();
  return GX;
}

// ---------------------------------------------------------------------------
// Allocate the vectors of the induced dipole solver
// After reneighboring, also update what depends on the neighbor lists
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::solver_setup(const SolverParams &p, const int *owner) {
  int ainum=this->ans->inum();
  int _nall=this->atom->nall();
  UCL_Device &dev=*(this->ucl_device);

  if (3*ainum>(int)_pcg_udir.cols()) {
    const int n=static_cast<int>(static_cast<double>(ainum)*1.10)+1;
    _pcg_udir.clear();
    _pcg_uind.clear();
    _pcg_poli.clear();
    _pcg_rsd.clear();
    _pcg_zrsd.clear();
    _pcg_conj.clear();
    _pcg_vec.clear();
    _pcg_udir.alloc(3*n,dev,UCL_WRITE_ONLY,UCL_READ_ONLY);
    _pcg_uind.alloc(3*n,dev,UCL_READ_WRITE,UCL_READ_WRITE);
    _pcg_poli.alloc(n,dev,UCL_WRITE_ONLY,UCL_READ_ONLY);
    _pcg_rsd.alloc(3*n,dev,UCL_READ_WRITE);
    _pcg_zrsd.alloc(3*n,dev,UCL_READ_WRITE);
    _pcg_conj.alloc(3*n,dev,UCL_READ_WRITE);
    _pcg_vec.alloc(3*n,dev,UCL_READ_WRITE);
  }

  if (this->_solver_lists_avail) return;

  if (_nall>(int)_pcg_owner.cols()) {
    _pcg_owner.clear();
    _pcg_owner.alloc(static_cast<int>(static_cast<double>(_nall)*1.10)+1,dev,
                     UCL_WRITE_ONLY,UCL_READ_ONLY);
  }
  for (int i=0; i<_nall; i++) _pcg_owner[i]=owner[i];
  _pcg_owner.update_device(_nall,false);

  if (p.precond) {
    if (this->dev_short_nbor.cols()>dev_precond_nbor.cols()) {
      dev_precond_nbor.clear();
      dev_precond_nbor.alloc(this->dev_short_nbor.cols(),dev,UCL_READ_WRITE);
    }
    int nbor_pitch=this->nbor->nbor_pitch();
    numtyp off2=p.off2_precond;
    const int BX=this->block_size();
    const int GX=static_cast<int>(ceil(static_cast<double>(ainum)/(BX/this->_threads_per_atom)));
    this->k_short_nbor.set_size(GX,BX);
    this->k_short_nbor.run(&this->atom->x, &this->nbor->dev_nbor,
                           &this->_nbor_data->begin(), &dev_precond_nbor, &off2, &ainum,
                           &nbor_pitch, &this->_threads_per_atom);
  }
  this->_solver_lists_avail=true;
}

// ---------------------------------------------------------------------------
// Mutual field of the dipoles in vec, stored in _fieldp
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
bool HippoT::solver_field(const SolverParams &p, UCL_D_Vec<acctyp> &vec) {
  int _nall=this->atom->nall();
  const int BX=this->block_size();
  k_pcg_scatter.set_size(static_cast<int>(ceil(static_cast<double>(_nall)/BX)),BX);
  k_pcg_scatter.run(&vec, &_pcg_owner, &this->atom->extra, &_nall);

  umutual2b(this->_eflag,this->_vflag);
  return this->compute_umutual1(p.nx,p.ny,p.nz,p.qfac,p.qfac_version,p.a,p.self);
}

// ---------------------------------------------------------------------------
// Apply the preconditioner to the residual
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::solver_precond(const SolverParams &p) {
  int ainum=this->ans->inum();
  int _nall=this->atom->nall();
  int nbor_pitch=this->nbor->nbor_pitch();
  numtyp udiag=p.udiag;
  const int BX=this->block_size();
  const int GX=static_cast<int>(ceil(static_cast<double>(ainum)/(BX/this->_threads_per_atom)));

  k_precond.set_size(GX,BX);
  k_precond.run(&this->atom->x, &this->atom->extra, &coeff_amtype, &coeff_amclass,
                &sp_polar, &this->nbor->dev_nbor, &this->_nbor_data->begin(),
                &dev_precond_nbor, &_pcg_owner, &_pcg_poli, &_pcg_rsd, &_pcg_zrsd,
                &ainum, &_nall, &nbor_pitch, &this->_threads_per_atom, &udiag);
}

// ---------------------------------------------------------------------------
// Add up the partial sums of two dot products, waits for the device
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::solver_sums(const int nsum, double &sum0, double &sum1) {
  _pcg_sum.update_host(2*nsum,false);
  sum0=sum1=0.0;
  for (int i=0; i<nsum; i++) {
    sum0+=_pcg_sum[2*i];
    sum1+=_pcg_sum[2*i+1];
  }
}

// ---------------------------------------------------------------------------
// Conjugate gradient solver for the induced dipoles, see PairHippoGPU::induce()
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
bool HippoT::compute_induce(const SolverParams &p, const int *owner, const double *pol,
                            double **udir, double **uind, int &iter, double &eps,
                            double &epsold) {
  #ifndef LAL_HIPPO_SOLVER
  return false;
  #else
  int ainum=this->ans->inum();
  if (ainum==0 || this->_pme_failed || !FFT3d::available()) return false;

  solver_setup(p,owner);
  this->_aewald=p.aewald;
  this->_off2_polar=p.off2_polar;

  const double polmin=0.00000001;
  for (int i=0; i<ainum; i++) {
    _pcg_poli[i]=(pol[i]>polmin) ? pol[i] : polmin;
    for (int j=0; j<3; j++) {
      _pcg_udir[3*i+j]=udir[i][j];
      _pcg_uind[3*i+j]=uind[i][j];
    }
  }
  _pcg_poli.update_device(ainum,true);
  _pcg_udir.update_device(3*ainum,true);
  _pcg_uind.update_device(3*ainum,true);

  const int BX=this->block_size();
  const int GX=static_cast<int>(ceil(static_cast<double>(ainum)/BX));

  // number of partial sums

  const int GXsum=static_cast<int>(ceil(1024.0/BX));
  int nsum=GXsum*BX;
  if (_pcg_sum.cols()==0)
    _pcg_sum.alloc(2*nsum,*(this->ucl_device),UCL_READ_ONLY,UCL_WRITE_ONLY);

  // without the preconditioner, zrsd is the same as rsd

  UCL_D_Vec<acctyp> &zrsd=p.precond ? _pcg_zrsd : _pcg_rsd;

  // initial residual and conjugate vector

  int guess=p.guess ? 1 : 0;
  if (guess && !solver_field(p,_pcg_uind.device)) return false;

  k_pcg_residual.set_size(GX,BX);
  k_pcg_residual.run(&_pcg_udir, &_pcg_uind, &this->_fieldp, &_pcg_poli, &_pcg_rsd,
                     &ainum, &guess);
  if (p.precond) solver_precond(p);

  acctyp b=(acctyp)0;
  k_pcg_direction.set_size(GX,BX);
  k_pcg_direction.run(&zrsd, &_pcg_conj, &ainum, &b);

  int niter=0;
  double err=100.0, errold=100.0;
  bool done=false;

  while (!done) {
    niter++;
    if (!solver_field(p,_pcg_conj)) return false;

    double pap, rz, rznew, rr;
    k_pcg_product.set_size(GXsum,BX);
    k_pcg_product.run(&_pcg_conj, &this->_fieldp, &_pcg_poli, &_pcg_rsd, &zrsd, &_pcg_vec,
                      &_pcg_sum, &ainum, &nsum);
    solver_sums(nsum,pap,rz);

    acctyp a=(pap!=0.0) ? rz/pap : 0.0;
    k_pcg_update.set_size(GX,BX);
    k_pcg_update.run(&_pcg_conj, &_pcg_vec, &_pcg_uind, &_pcg_rsd, &ainum, &a);
    if (p.precond) solver_precond(p);

    k_pcg_norm.set_size(GXsum,BX);
    k_pcg_norm.run(&_pcg_rsd, &zrsd, &_pcg_sum, &ainum, &nsum);
    solver_sums(nsum,rznew,rr);

    // check the convergence, same criteria as on the host

    errold=err;
    err=p.scale*sqrt(rr);
    if (err<p.tolerance || err>errold || niter>=p.maxiter) done=true;

    if (done) {
      acctyp peek=p.peek;
      k_pcg_peek.set_size(GX,BX);
      k_pcg_peek.run(&_pcg_rsd, &_pcg_poli, &_pcg_uind, &ainum, &peek);
    } else {
      b=(rz!=0.0) ? rznew/rz : rznew;
      k_pcg_direction.set_size(GX,BX);
      k_pcg_direction.run(&zrsd, &_pcg_conj, &ainum, &b);
    }
  }

  _pcg_uind.update_host(3*ainum,false);
  for (int i=0; i<ainum; i++)
    for (int j=0; j<3; j++) uind[i][j]=_pcg_uind[3*i+j];

  iter=niter;
  eps=err;
  epsold=errold;
  return true;
  #endif
}

// ---------------------------------------------------------------------------
// Reneighbor on GPU if necessary, and then compute polar real-space
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::compute_polar_real(int * /*host_amtype*/, int * /*host_amgroup*/, double ** /*host_rpole*/,
                                double **host_uind, double **host_uinp, double * /*host_pval*/,
                                const bool eflag_in, const bool vflag_in,
                                const bool eatom, const bool vatom,
                                const double aewald, const double felec,
                                const double off2_polar, void **tep_ptr) {
  // cast necessary data arrays from host to device

  this->cast_extra_data(nullptr, nullptr, nullptr, host_uind, host_uinp, nullptr);
  this->atom->add_extra_data();

  *tep_ptr=this->_tep.host.begin();

  this->_off2_polar = off2_polar;
  this->_felec = felec;
  this->_aewald = aewald;
  const int red_blocks=polar_real(this->_eflag,this->_vflag);

  // only copy answers (forces, energies and virial) back from the device
  //   in the last kernel in a timestep (which is polar_real here)
  this->ans->copy_answers(eflag_in,vflag_in,eatom,vatom,red_blocks);
  this->device->add_ans_object(this->ans);

  // copy tep from device to host
  this->_tep.update_host(this->_max_tep_size*3,false);
}

// ---------------------------------------------------------------------------
// Launch the polar real-space kernel
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
int HippoT::polar_real(const int eflag, const int vflag) {
  int ainum=this->ans->inum();
  if (ainum == 0)
    return 0;

  int _nall=this->atom->nall();
  int nbor_pitch=this->nbor->nbor_pitch();

  // Compute the block size and grid size to keep all cores busy

  const int BX=this->block_size();
  const int GX=static_cast<int>(ceil(static_cast<double>(ainum)/(BX/this->_threads_per_atom)));

  this->time_pair.start();

  // Build the short neighbor list if not done yet
  if (!this->short_nbor_polar_avail) {
    this->k_short_nbor.set_size(GX,BX);
    this->k_short_nbor.run(&this->atom->x, &this->nbor->dev_nbor,
                          &this->_nbor_data->begin(),
                          &this->dev_short_nbor, &this->_off2_polar, &ainum,
                          &nbor_pitch, &this->_threads_per_atom);
    this->short_nbor_polar_avail = true;
  }

  this->k_polar.set_size(GX,BX);
  this->k_polar.run(&this->atom->x, &this->atom->extra,
                    &coeff_amtype, &coeff_amclass, &sp_polar,
                    &this->nbor->dev_nbor, &this->_nbor_data->begin(),
                    &this->dev_short_nbor,
                    &this->ans->force, &this->ans->engv, &this->_tep,
                    &eflag, &vflag, &ainum, &_nall, &nbor_pitch,
                    &this->_threads_per_atom,  &this->_aewald, &this->_felec,
                    &this->_off2_polar, &_polar_dscale, &_polar_uscale);
  this->time_pair.stop();

  // Signal that short nbor list is not avail for the next time step
  //   do it here because polar_real() is the last kernel in a time step at this point

  this->short_nbor_polar_avail = false;

  return GX;
}

template class Hippo<PRECISION,ACC_PRECISION>;
}
