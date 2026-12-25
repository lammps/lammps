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
  _tq_frame_version(-1), _allocated(false), _tq_collect(false), _tq_first(true),
  _red_blocks(0), _eflag_in(false), _vflag_in(false), _eatom(false), _vatom(false) {
}

template <class numtyp, class acctyp>
HippoT::~Hippo() {
  clear();
  k_repulsion.clear();
  k_dispersion.clear();
  k_charge_transfer.clear();
  k_precond.clear();
  k_pair_factors.clear();
  k_dipole_field.clear();
  k_pcg_scatter.clear();
  k_pcg_residual.clear();
  k_pcg_product.clear();
  k_pcg_update.clear();
  k_pcg_norm.clear();
  k_pcg_direction.clear();
  k_pcg_peek.clear();
  k_fmp.clear();
  k_mpole_force.clear();
  k_polar_force.clear();
  k_tq_add.clear();
  k_tq_force.clear();
  k_tq_sum.clear();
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
  k_pair_factors.set_function(*(this->pair_program),"k_hippo_pair_factors");
  k_dipole_field.set_function(*(this->pair_program),"k_hippo_dipole_field");
  k_pcg_scatter.set_function(*(this->pme_program),"k_pcg_scatter");
  k_pcg_residual.set_function(*(this->pme_program),"k_pcg_residual");
  k_pcg_product.set_function(*(this->pme_program),"k_pcg_product");
  k_pcg_update.set_function(*(this->pme_program),"k_pcg_update");
  k_pcg_norm.set_function(*(this->pme_program),"k_pcg_norm");
  k_pcg_direction.set_function(*(this->pme_program),"k_pcg_direction");
  k_pcg_peek.set_function(*(this->pme_program),"k_pcg_peek");
  k_fmp.set_function(*(this->pme_program),"k_pme_fmp");
  k_mpole_force.set_function(*(this->pme_program),"k_pme_mpole_force");
  k_polar_force.set_function(*(this->pme_program),"k_pme_polar_force");
  k_tq_add.set_function(*(this->pme_program),"k_tq_add");
  k_tq_force.set_function(*(this->pme_program),"k_tq_force");
  k_tq_sum.set_function(*(this->pme_program),"k_tq_sum");
  k_rotate_mpole.set_function(*(this->pme_program),"k_rotate_mpole");
  k_pcg_udir.set_function(*(this->pme_program),"k_pcg_udir");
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
  _pair_field.clear();
  _pair_precond.clear();
  _short_off2=(numtyp)-1;

  _tq.clear();
  _tq_ev.clear();
  _tq_sum.clear();
  _tq_fmp.clear();
  _tq_fphi.clear();
  _tq_field.clear();
  _tq_mat.clear();
  _tq_frame.clear();
  _tq_frame_version=-1;
  _tq_collect=false;
  _mpole.clear();
  _extra_device=false;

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

  // this is the first kernel in a time step

  _short_off2=(numtyp)-1;

  this->_off2_repulse = off2_repulse;
  _cut2 = cut2;
  _c0 = c0;
  _c1 = c1;
  _c2 = c2;
  _c3 = c3;
  _c4 = c4;
  _c5 = c5;
  repulsion(this->_eflag,this->_vflag);
  finish_torques();
}

// ---------------------------------------------------------------------------
// Build the short neighbor list, unless the current one has the same cutoff
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::build_short_nbor(numtyp off2) {
  if (off2==_short_off2) return;
  int ainum=this->ans->inum();
  int nbor_pitch=this->nbor->nbor_pitch();
  const int BX=this->block_size();
  const int GX=static_cast<int>(ceil(static_cast<double>(ainum)/(BX/this->_threads_per_atom)));
  this->k_short_nbor.set_size(GX,BX);
  this->k_short_nbor.run(&this->atom->x, &this->nbor->dev_nbor, &this->_nbor_data->begin(),
                         &this->dev_short_nbor, &off2, &ainum, &nbor_pitch,
                         &this->_threads_per_atom);
  _short_off2=off2;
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

  build_short_nbor(this->_off2_repulse);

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

  send_extra(host_amtype, host_amgroup, host_rpole, nullptr, nullptr, nullptr);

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

  build_short_nbor(this->_off2_disp);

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

  build_short_nbor(qoff2);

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

  send_extra(nullptr, nullptr, nullptr, nullptr, nullptr, host_pval);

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
  finish_torques();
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

  build_short_nbor(this->_off2_mpole);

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

  send_extra(nullptr, nullptr, nullptr, host_uind, host_uinp, host_pval);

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

  build_short_nbor(this->_off2_polar);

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

  send_extra(nullptr, nullptr, nullptr, host_uind, host_uinp, nullptr);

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

  build_short_nbor(this->_off2_polar);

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
// Copy per-atom data to the device, unless rotate_multipoles() has set them there
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::send_extra(int *amtype, int *amgroup, double **rpole, double **uind,
                        double **uinp, double *pval) {
  if (_extra_device) return;
  this->cast_extra_data(amtype,amgroup,rpole,uind,uinp,pval);
  this->atom->add_extra_data();
}

template <class numtyp, class acctyp>
void HippoT::update_extra(int *amtype, int *amgroup, double **rpole, double *pval) {
  _extra_device=false;
  send_extra(amtype,amgroup,rpole,nullptr,nullptr,pval);
}

template <class numtyp, class acctyp>
void HippoT::send_owner(const int *owner) {
  int _nall=this->atom->nall();
  if (_nall>(int)_pcg_owner.cols()) {
    _pcg_owner.clear();
    _pcg_owner.alloc(static_cast<int>(static_cast<double>(_nall)*1.10)+1,*(this->ucl_device),
                     UCL_WRITE_ONLY,UCL_READ_ONLY);
  }
  for (int i=0; i<_nall; i++) _pcg_owner[i]=owner[i];
  _pcg_owner.update_device(_nall,false);
}

// ---------------------------------------------------------------------------
// Rotate the multipoles to the global frame for owned and ghost atoms
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::rotate_multipoles(const int version, const int *frame, const double *mpole,
                               const int *owner) {
  int ainum=this->ans->inum();
  int _nall=this->atom->nall();
  UCL_Device &dev=*(this->ucl_device);

  if (version!=_tq_frame_version) {
    if (8*ainum>(int)_tq_frame.cols()) {
      const int n=static_cast<int>(static_cast<double>(ainum)*1.10)+1;
      _tq_frame.clear();
      _mpole.clear();
      _tq_frame.alloc(8*n,dev,UCL_WRITE_ONLY,UCL_READ_ONLY);
      _mpole.alloc(16*n,dev,UCL_WRITE_ONLY,UCL_READ_ONLY);
    }
    for (int i=0; i<8*ainum; i++) _tq_frame[i]=frame[i];
    for (int i=0; i<16*ainum; i++) _mpole[i]=mpole[i];
    _tq_frame.update_device(8*ainum,false);
    _mpole.update_device(16*ainum,false);
    send_owner(owner);
    _tq_frame_version=version;
  }

  const int BX=this->block_size();
  k_rotate_mpole.set_size(static_cast<int>(ceil(static_cast<double>(_nall)/BX)),BX);
  k_rotate_mpole.run(&this->atom->x, &_tq_frame, &_mpole, &_pcg_owner, &this->atom->extra,
                     &_nall);
  _extra_device=true;
}

// ---------------------------------------------------------------------------
// Allocate the vectors of the induced dipole solver
// After reneighboring, also update what depends on the neighbor lists
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::solver_setup(const SolverParams &p, const int *owner, const double *pol) {
  int ainum=this->ans->inum();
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
    _pcg_udir.alloc(3*n,dev,UCL_READ_WRITE,UCL_READ_WRITE);
    _pcg_uind.alloc(3*n,dev,UCL_READ_WRITE,UCL_READ_WRITE);
    _pcg_poli.alloc(n,dev,UCL_WRITE_ONLY,UCL_READ_ONLY);
    _pcg_rsd.alloc(3*n,dev,UCL_READ_WRITE);
    _pcg_zrsd.alloc(3*n,dev,UCL_READ_WRITE);
    _pcg_conj.alloc(3*n,dev,UCL_READ_WRITE);
    _pcg_vec.alloc(3*n,dev,UCL_READ_WRITE);
  }

  if (this->_solver_lists_avail) return;

  if (!_extra_device) send_owner(owner);

  const double polmin=0.00000001;
  for (int i=0; i<ainum; i++) _pcg_poli[i]=(pol[i]>polmin) ? pol[i] : polmin;
  _pcg_poli.update_device(ainum,false);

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
// Factors of the dipole tensors, they do not change during the iterations
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
bool HippoT::solver_pairs(const SolverParams &p) {
  int ainum=this->ans->inum();
  int _nall=this->atom->nall();
  int nbor_pitch=this->nbor->nbor_pitch();
  const int BX=this->block_size();
  const int GX=static_cast<int>(ceil(static_cast<double>(ainum)/(BX/this->_threads_per_atom)));

  build_short_nbor(this->_off2_polar);

  k_pair_factors.set_size(GX,BX);
  for (int precond=0; precond<(p.precond ? 2 : 1); precond++) {
    UCL_D_Vec<int> &list=precond ? dev_precond_nbor : this->dev_short_nbor;
    UCL_D_Vec<numtyp> &factors=precond ? _pair_precond : _pair_field;
    if (2*list.cols()>factors.cols()) {
      factors.clear();
      if (factors.alloc(2*list.cols(),*(this->ucl_device),UCL_READ_WRITE)!=UCL_SUCCESS)
        return this->pme_fail("not enough memory for the induced dipole solver on the GPU");
    }
    k_pair_factors.run(&this->atom->x, &this->atom->extra, &coeff_amtype, &coeff_amclass,
                       &sp_polar, &this->nbor->dev_nbor, &this->_nbor_data->begin(), &list,
                       &factors, &ainum, &_nall, &nbor_pitch, &this->_threads_per_atom,
                       &this->_aewald, &precond);
  }
  return true;
}

// ---------------------------------------------------------------------------
// Mutual field of the dipoles in vec, stored in the first half of _fieldp
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
bool HippoT::solver_field(const SolverParams &p, UCL_D_Vec<acctyp> &vec) {
  int _nall=this->atom->nall();
  const int BX=this->block_size();
  k_pcg_scatter.set_size(static_cast<int>(ceil(static_cast<double>(_nall)/BX)),BX);
  k_pcg_scatter.run(&vec, &_pcg_owner, &this->atom->extra, &_nall);

  int ainum=this->ans->inum();
  int nbor_pitch=this->nbor->nbor_pitch();
  k_dipole_field.set_size(static_cast<int>(ceil(static_cast<double>(ainum)/
                                                (BX/this->_threads_per_atom))),BX);
  k_dipole_field.run(&this->atom->x, &this->atom->extra, &this->nbor->dev_nbor,
                     &this->_nbor_data->begin(), &this->dev_short_nbor, &_pair_field,
                     &this->_fieldp, &ainum, &_nall, &nbor_pitch, &this->_threads_per_atom);
  return this->compute_umutual1(p.nx,p.ny,p.nz,p.qfac,p.qfac_version,p.a,p.self,1);
}

// ---------------------------------------------------------------------------
// Apply the preconditioner to the residual
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
void HippoT::solver_precond(const SolverParams &p) {
  int ainum=this->ans->inum();
  int nbor_pitch=this->nbor->nbor_pitch();
  numtyp udiag=p.udiag;
  const int BX=this->block_size();
  const int GX=static_cast<int>(ceil(static_cast<double>(ainum)/(BX/this->_threads_per_atom)));

  k_precond.set_size(GX,BX);
  k_precond.run(&this->atom->x, &this->nbor->dev_nbor, &this->_nbor_data->begin(),
                &dev_precond_nbor, &_pair_precond, &_pcg_owner, &_pcg_poli, &_pcg_rsd,
                &_pcg_zrsd, &ainum, &nbor_pitch, &this->_threads_per_atom, &udiag);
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
                            const int start, double **udir, double **uind, int &iter,
                            double &eps, double &epsold) {
  #ifndef LAL_HIPPO_SOLVER
  return false;
  #else
  int ainum=this->ans->inum();
  if (ainum==0 || this->_pme_failed || !FFT3d::available()) return false;

  solver_setup(p,owner,pol);
  this->_aewald=p.aewald;
  this->_off2_polar=p.off2_polar;

  const int BX=this->block_size();
  const int GX=static_cast<int>(ceil(static_cast<double>(ainum)/BX));

  if (start==0) {
    for (int i=0; i<ainum; i++)
      for (int j=0; j<3; j++) _pcg_udir[3*i+j]=udir[i][j];
    _pcg_udir.update_device(3*ainum,true);
  } else {
    if (this->_max_tep_size>this->_max_fieldp_size) {
      this->_max_fieldp_size=this->_max_tep_size;
      this->_fieldp.resize(this->_max_fieldp_size*6);
    }
    udirect2b(this->_eflag,this->_vflag);
    acctyp gscale=1.0/p.felec, self=p.self;
    k_pcg_udir.set_size(GX,BX);
    k_pcg_udir.run(&this->atom->extra, &_tq_field, &this->_fieldp, &_pcg_poli, &_pcg_udir,
                   &_pcg_uind, &ainum, &gscale, &self);
  }
  if (start<2) {
    for (int i=0; i<ainum; i++)
      for (int j=0; j<3; j++) _pcg_uind[3*i+j]=uind[i][j];
    _pcg_uind.update_device(3*ainum,true);
  }

  // number of partial sums

  const int GXsum=static_cast<int>(ceil(1024.0/BX));
  int nsum=GXsum*BX;
  if (_pcg_sum.cols()==0)
    _pcg_sum.alloc(2*nsum,*(this->ucl_device),UCL_READ_ONLY,UCL_WRITE_ONLY);

  if (!solver_pairs(p)) return false;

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

  // leave the dipoles on the device for the polar terms

  if (_extra_device) {
    int _nall=this->atom->nall();
    k_pcg_scatter.set_size(static_cast<int>(ceil(static_cast<double>(_nall)/BX)),BX);
    k_pcg_scatter.run(&_pcg_uind, &_pcg_owner, &this->atom->extra, &_nall);
  }

  if (start>0) {
    _pcg_udir.update_host(3*ainum,false);
    for (int i=0; i<ainum; i++)
      for (int j=0; j<3; j++) udir[i][j]=_pcg_udir[3*i+j];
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

  send_extra(nullptr, nullptr, nullptr, host_uind, host_uinp, nullptr);

  *tep_ptr=this->_tep.host.begin();

  this->_off2_polar = off2_polar;
  this->_felec = felec;
  this->_aewald = aewald;
  const int red_blocks=polar_real(this->_eflag,this->_vflag);

  // only copy answers (forces, energies and virial) back from the device
  //   in the last kernel in a timestep (which is polar_real here,
  //   unless compute_polar_kspace() is called next)
  if (_tq_collect) {
    _red_blocks=red_blocks;
    _eflag_in=eflag_in;
    _vflag_in=vflag_in;
    _eatom=eatom;
    _vatom=vatom;
  } else {
    this->ans->copy_answers(eflag_in,vflag_in,eatom,vatom,red_blocks);
    this->device->add_ans_object(this->ans);
  }
  finish_torques();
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

  build_short_nbor(this->_off2_polar);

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

  // The atoms move before the next use of the short neighbor list

  _short_off2=(numtyp)-1;

  return GX;
}

// ---------------------------------------------------------------------------
// Collect the torques of all terms on the device
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
bool HippoT::collect_torques(const bool on) {
  _tq_collect=false;
  #ifdef LAL_HIPPO_SOLVER
  _tq_collect=on && !this->_pme_failed && FFT3d::available();
  #endif
  _tq_first=true;
  _extra_device=false;
  return _tq_collect;
}

template <class numtyp, class acctyp>
void HippoT::finish_torques() {
  if (!_tq_collect) {
    // copy tep from device to host
    this->_tep.update_host(this->_max_tep_size*3,false);
    return;
  }

  int ainum=this->ans->inum();
  if (ainum==0) return;
  if (3*ainum>(int)_tq.cols()) {
    // only grows in the first term of a step, when there is nothing to keep
    _tq.clear();
    _tq.alloc(3*(static_cast<int>(static_cast<double>(ainum)*1.10)+1),*(this->ucl_device),
              UCL_READ_ONLY,UCL_READ_WRITE);
  }

  int first=_tq_first ? 1 : 0;
  const int BX=this->block_size();
  const int GX=static_cast<int>(ceil(static_cast<double>(ainum)/BX));
  k_tq_add.set_size(GX,BX);
  k_tq_add.run(&this->_tep, &_tq, &ainum, &first);
  _tq_first=false;
}

template <class numtyp, class acctyp>
void HippoT::collected_torques(void **tq_ptr) {
  _tq.update_host(3*this->ans->inum(),false);
  *tq_ptr=_tq.host.begin();
  _tq_collect=false;
}

// ---------------------------------------------------------------------------
// Reciprocal space part of the multipole term
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
bool HippoT::compute_mpole_kspace(const typename BaseAmoeba<numtyp,acctyp>::PMEGrid &g,
                                  const double *frac, const int *igrid, const double *mat,
                                  const double felec) {
  int ainum=this->ans->inum();
  if (!_tq_collect || _tq_first || ainum==0) return false;
  if (g.order>this->PME_MAX_ORDER || g.order<4) return false;
  if (!this->pme_setup(g.nx,g.ny,g.nz,this->_pme_fft)) return false;

  UCL_Device &dev=*(this->ucl_device);
  if (10*ainum>(int)_tq_fmp.cols()) {
    const int n=static_cast<int>(static_cast<double>(ainum)*1.10)+1;
    _tq_ev.clear();
    _tq_fmp.clear();
    _tq_fphi.clear();
    _tq_field.clear();
    _tq_ev.alloc(7*n,dev,UCL_READ_WRITE);
    _tq_fmp.alloc(10*n,dev,UCL_READ_WRITE);
    _tq_fphi.alloc(20*n,dev,UCL_READ_WRITE);
    _tq_field.alloc(3*n,dev,UCL_READ_WRITE);
  }

  int nx=g.nx, ny=g.ny, nz=g.nz, _nall=this->atom->nall();
  const int numel=nx*ny*nz;
  this->pme_factors(this->_pme_qfac,this->_pme_qfac_version,g.qfac,numel,g.version);
  this->pme_splines(frac,igrid,g.order);

  // pme_splines() waits for the device, so the previous copy has finished

  const int nmat=218;
  if (_tq_mat.cols()==0) _tq_mat.alloc(nmat,dev,UCL_WRITE_ONLY,UCL_READ_ONLY);
  for (int i=0; i<nmat; i++) _tq_mat[i]=mat[i];
  _tq_mat.update_device(nmat,true);

  const int BX=this->block_size();
  const int GX=static_cast<int>(ceil(static_cast<double>(ainum)/BX));
  int dipole=0;
  k_fmp.set_size(GX,BX);
  k_fmp.run(&this->atom->extra, &_tq_mat, &_tq_fmp, &ainum, &_nall, &dipole);

  this->_pme_grid.zero(numel);
  this->k_pme_grid_mpole.set_size(GX,BX);
  this->k_pme_grid_mpole.run(&_tq_fmp, &this->_thetai1, &this->_thetai2, &this->_thetai3,
                             &this->_igrid, &this->_pme_grid, &this->_bsorder, &ainum,
                             &nx, &ny, &nz);

  if (!this->pme_solve(g,this->_pme_fft,this->_pme_qfac,this->_pme_vfac,false,true))
    return false;

  this->k_pme_fphi_mpole.set_size(GX,BX);
  this->k_pme_fphi_mpole.run(&this->_thetai1, &this->_thetai2, &this->_thetai3, &this->_igrid,
                             &this->_pme_grid, &_tq_fphi, &this->_bsorder, &ainum,
                             &nx, &ny, &nz);

  numtyp qfelec=felec;
  k_mpole_force.set_size(GX,BX);
  k_mpole_force.run(&this->atom->extra, &_tq_mat, &_tq_fmp, &_tq_fphi, &this->ans->force, &_tq,
                    &_tq_ev, &_tq_field, &ainum, &_nall, &qfelec);
  return true;
}

// ---------------------------------------------------------------------------
// Reciprocal space part of the polar term, and forces from all torques
// ---------------------------------------------------------------------------
template <class numtyp, class acctyp>
bool HippoT::compute_polar_kspace(const typename BaseAmoeba<numtyp,acctyp>::PMEGrid &g,
                                  const double felec, const double self, double *evgrid,
                                  double *ev) {
  int ainum=this->ans->inum();
  if (!this->pme_setup(g.nx,g.ny,g.nz,this->_pme_fft)) return false;

  UCL_Device &dev=*(this->ucl_device);
  int nx=g.nx, ny=g.ny, nz=g.nz, _nall=this->atom->nall();
  const int numel=nx*ny*nz;
  this->pme_factors(this->_pme_qfac,this->_pme_qfac_version,g.qfac,numel,g.version);
  if (evgrid)
    this->pme_factors(this->_pme_vfac,this->_pme_vfac_version,g.vfac,numel,g.version);
  this->pme_resize(this->_pme_fphi,40*this->_max_thetai_size,UCL_READ_ONLY,UCL_WRITE_ONLY);

  const int BX=this->block_size();
  const int GX=static_cast<int>(ceil(static_cast<double>(ainum)/BX));

  // potentials of the induced dipoles

  numtyp a00=_tq_mat[200], a01=_tq_mat[201], a02=_tq_mat[202];
  numtyp a10=_tq_mat[203], a11=_tq_mat[204], a12=_tq_mat[205];
  numtyp a20=_tq_mat[206], a21=_tq_mat[207], a22=_tq_mat[208];

  int nset=2;
  this->_pme_grid.zero(numel);
  this->k_pme_grid_uind.set_size(GX,BX);
  this->k_pme_grid_uind.run(&this->atom->extra, &this->_thetai1, &this->_thetai2,
                            &this->_thetai3, &this->_igrid, &this->_pme_grid,
                            &this->_bsorder, &ainum, &_nall, &nx, &ny, &nz,
                            &a00, &a01, &a02, &a10, &a11, &a12, &a20, &a21, &a22, &nset);

  if (!this->pme_solve(g,this->_pme_fft,this->_pme_qfac,this->_pme_vfac,false,true))
    return false;

  this->k_pme_fphi_uind.set_size(GX,BX);
  this->k_pme_fphi_uind.run(&this->_thetai1, &this->_thetai2, &this->_thetai3, &this->_igrid,
                            &this->_pme_grid, &this->_pme_fphi, &this->_bsorder, &ainum,
                            &nx, &ny, &nz);

  // forces on the atoms, and forces from all torques

  numtyp qfelec=felec, qself=self;
  k_polar_force.set_size(GX,BX);
  k_polar_force.run(&this->atom->extra, &_tq_mat, &_tq_fmp, &_tq_fphi, &this->_pme_fphi,
                    &this->ans->force, &_tq, &_tq_ev, &ainum, &_nall, &qfelec, &qself);

  k_tq_force.set_size(GX,BX);
  k_tq_force.run(&this->atom->x, &_tq_frame, &_tq, &this->ans->force, &_tq_ev, &ainum);

  this->ans->copy_answers(_eflag_in,_vflag_in,_eatom,_vatom,_red_blocks);
  this->device->add_ans_object(this->ans);

  const int GXsum=static_cast<int>(ceil(1024.0/BX));
  int nsum=GXsum*BX;
  if (_tq_sum.cols()==0) _tq_sum.alloc(7*nsum,dev,UCL_READ_ONLY,UCL_WRITE_ONLY);
  k_tq_sum.set_size(GXsum,BX);
  k_tq_sum.run(&_tq_ev, &_tq_sum, &ainum, &nsum);

  // virial of the multipoles and induced dipoles on the grid

  if (evgrid) {
    int dipole=1;
    k_fmp.set_size(GX,BX);
    k_fmp.run(&this->atom->extra, &_tq_mat, &_tq_fmp, &ainum, &_nall, &dipole);
    this->_pme_grid.zero(numel);
    this->k_pme_grid_mpole.set_size(GX,BX);
    this->k_pme_grid_mpole.run(&_tq_fmp, &this->_thetai1, &this->_thetai2, &this->_thetai3,
                               &this->_igrid, &this->_pme_grid, &this->_bsorder, &ainum,
                               &nx, &ny, &nz);
    if (!this->pme_solve(g,this->_pme_fft,this->_pme_qfac,this->_pme_vfac,true,false))
      return false;
    this->pme_sum_ev(g,evgrid);
  }

  _tq_sum.update_host(7*nsum,false);
  for (int k=0; k<7; k++) ev[k]=0.0;
  for (int i=0; i<nsum; i++)
    for (int k=0; k<7; k++) ev[k]+=_tq_sum[7*i+k];
  return true;
}

template class Hippo<PRECISION,ACC_PRECISION>;
}
