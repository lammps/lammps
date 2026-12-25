/***************************************************************************
                                base_amoeba.h
                             -------------------
                        Trung Dac Nguyen (Northwestern)

  Base class for pair styles needing per-particle data for position,
  charge, and type.

 __________________________________________________________________________
    This file is part of the LAMMPS Accelerator Library (LAMMPS_AL)
 __________________________________________________________________________

    begin                :
    email                : trung.nguyen@northwestern.edu
 ***************************************************************************/

#ifndef LAL_BASE_AMOEBA_H
#define LAL_BASE_AMOEBA_H

#include "lal_device.h"
#include "lal_fft3d.h"
#include "mpi.h"

#if defined(USE_OPENCL)
#include "geryon/ocl_texture.h"
#elif defined(USE_CUDART)
#include "geryon/nvc_texture.h"
#elif defined(USE_HIP)
#include "geryon/hip_texture.h"
#else
#include "geryon/nvd_texture.h"
#endif

//#define ASYNC_DEVICE_COPY

namespace LAMMPS_AL {

template <class numtyp, class acctyp>
class BaseAmoeba {
 public:
  BaseAmoeba();
  virtual ~BaseAmoeba();

  /// Clear any previous data and set up for a new LAMMPS run
  /** \param max_nbors initial number of rows in the neighbor matrix
    * \param cell_size cutoff + skin
    * \param k_name name for the kernel for force calculation
    *
    * Returns:
    * -  0 if successful
    * - -1 if fix gpu not found
    * - -3 if there is an out of memory error
    * - -4 if the GPU library was not compiled for GPU
    * - -5 Double precision is not supported on card **/
  int init_atomic(const int nlocal, const int nall, const int max_nbors,
                  const int maxspecial, const int maxspecial15, const double cell_size,
                  FILE *screen, const void *pair_program,
                  const char *kname_multipole, const char *kname_udirect2b,
                  const char *kname_umutual2b, const char *kname_polar,
                  const char *kname_fphi_uind, const char *kname_fphi_mpole,
                  const char *kname_short_nbor, const char* kname_special15);

  /// Estimate the overhead for GPU context changes and CPU driver
  void estimate_gpu_overhead(const int add_kernels=0);

  /// Check if there is enough storage for atom arrays and realloc if not
  /** \param success set to false if insufficient memory **/
  inline void resize_atom(const int inum, const int nall, bool &success) {
    if (atom->resize(nall, success)) {
      pos_tex.bind_float(atom->x,4);
      q_tex.bind_float(atom->q,1);
    }
    ans->resize(inum,success);
  }

  /// Check if there is enough storage for neighbors and realloc if not
  /** \param nlocal number of particles whose nbors must be stored on device
    * \param host_inum number of particles whose nbors need to copied to host
    * \param current maximum number of neighbors
    * \note olist_size=total number of local particles **/
  inline void resize_local(const int inum, const int max_nbors, bool &success) {
    nbor->resize(inum,max_nbors,success);
  }

  /// Check if there is enough storage for neighbors and realloc if not
  /** \param nlocal number of particles whose nbors must be stored on device
    * \param host_inum number of particles whose nbors need to copied to host
    * \param current maximum number of neighbors
    * \note host_inum is 0 if the host is performing neighboring
    * \note nlocal+host_inum=total number local particles
    * \note olist_size=0 **/
  inline void resize_local(const int inum, const int host_inum,
                           const int max_nbors, bool &success) {
    nbor->resize(inum,host_inum,max_nbors,success);
  }

  /// Clear all host and device data
  /** \note This is called at the beginning of the init() routine **/
  void clear_atomic();

  /// Returns memory usage on device per atom
  int bytes_per_atom_atomic(const int max_nbors) const;

  /// Total host memory used by library for pair style
  double host_memory_usage_atomic() const;

  /// Accumulate timers
  inline void acc_timers() {
    if (device->time_device()) {
      nbor->acc_timers(screen);
      time_pair.add_to_total();
      atom->acc_timers();
      ans->acc_timers();
    }
  }

  /// Zero timers
  inline void zero_timers() {
    time_pair.zero();
    atom->zero_timers();
    ans->zero_timers();
  }

  /// Copy neighbor list from host
  int * reset_nbors(const int nall, const int inum, int *ilist, int *numj,
                    int **firstneigh, bool &success);

  /// Build neighbor list on device
  int build_nbor_list(const int inum, const int host_inum,
                       const int nall, double **host_x, int *host_type,
                       double *sublo, double *subhi, tagint *tag, int **nspecial,
                       tagint **special, int *nspecial15, tagint **special15,
                       bool &success);

  /// Reallocate per-atom arrays if needed, and build neighbor lists once, if needed
  virtual int** precompute(const int ago, const int inum_full, const int nall,
                double **host_x, int *host_type, int *host_amtype,
                int *host_amgroup, double **host_rpole, double **host_uind,
                double **host_uinp, double *host_pval, double *sublo, double *subhi,
                tagint *tag, int **nspecial, tagint **special,
                int *nspecial15, tagint **special15,
                const bool eflag, const bool vflag,
                const bool eatom, const bool vatom, int **&ilist, int **&numj, bool &success,
                double *charge, double *boxlo, double *prd);

  /// Compute multipole real-space with device neighboring
  virtual void compute_multipole_real(const int ago, const int inum_full, const int nall,
                double **host_x, int *host_type, int *host_amtype,
                int *host_amgroup, double **host_rpole, double *host_pval,
                double *sublo, double *subhi, tagint *tag,
                int **nspecial, tagint **special, int *nspecial15, tagint **special15,
                const bool eflag, const bool vflag, const bool eatom, const bool vatom,
                int **ilist, int **numj, bool &success, const double aewald, const double felec,
                const double off2_mpole, double *charge, double *boxlo,
                double *prd, void **tep_ptr);

  /// Compute the real space part of the permanent field (udirect2b) with device neighboring
  virtual void compute_udirect2b(int *host_amtype, int *host_amgroup, double **host_rpole,
                double **host_uind, double **host_uinp, double *host_pval,
                const double aewald, const double off2_polar, void **fieldp_ptr);

  /// Compute the real space part of the induced field (umutual2b) with device neighboring
  virtual void compute_umutual2b(int *host_amtype, int *host_amgroup, double **host_rpole,
                double **host_uind, double **host_uinp, double *host_pval,
                const double aewald, const double off2_polar, void **fieldp_ptr);

  /// Allocate/resize per-atom arrays before the kspace parts in induce() and polar
  virtual void precompute_kspace(const int inum_full, const int bsorder,
                                 double ***host_thetai1, double ***host_thetai2,
                                 double ***host_thetai3, int** igrid,
                                 const int nzlo_out, const int nzhi_out,
                                 const int nylo_out, const int nyhi_out,
                                 const int nxlo_out, const int nxhi_out);
  /// Interpolate the induced potential from the grid
  /// (grid_t = double or float, depending on the FFT precision of the host)
  template <class grid_t>
  void compute_fphi_uind(grid_t ****host_grid_brick,
                         void **host_fdip_phi1, void **host_fdip_phi2,
                         void **host_fdip_sum_phi);

  /// Interpolate the multipolar potential from the grid
  template <class grid_t>
  void compute_fphi_mpole(grid_t ***host_grid_brick, void **host_fphi,
                          const double felec);

  /// Compute polar real-space with device neighboring
  virtual void compute_polar_real(int *host_amtype, int *host_amgroup, double **host_rpole,
                double **host_uind, double **host_uinp, double *host_pval,
                const bool eflag, const bool vflag,
                const bool eatom, const bool vatom,
                const double aewald, const double felec, const double off2_polar,
                void **tep_ptr);

  // copy field and fieldp from device to host after umutual2b
  virtual void update_fieldp(void **fieldp_ptr) {
    *fieldp_ptr=_fieldp.host.begin();
     // _fieldp store both arrays, one after another
    _fieldp.update_host(ans->inum()*6,false);
  }

  /// setup a plan for FFT, where size is the number of elements

  void setup_fft(const int size, const int element_type=0);

  /// compute forward/backward FFT on the device

  void compute_fft1d(void* in, void* out, const int numel, const int mode);

  /// Add the reciprocal space and self terms of the mutual field on the device
  /// to the real space part from compute_umutual2b(), only for a single MPI rank
  /** \param nx,ny,nz size of the grid, the same as for the host solver
    * \param qfac convolution pre-factors, x is the fastest index
    * \param qfac_version changes whenever the values of qfac change
    * \param a conversion matrix from Cartesian to fractional coordinates
    * \param self coefficient of the self term
    * \param nset 2 = uind and uinp, 1 = only uind and its field
    * \return false if not available: the field is unchanged and
    *         must be computed on the host **/
  bool compute_umutual1(const int nx, const int ny, const int nz,
                        const double *qfac, const int qfac_version,
                        const double a[3][3], const double self, const int nset=2);

  /// Description of a grid for the entire box, and what is needed for its convolution
  struct PMEGrid {
    int nx, ny, nz;           ///< size of the grid
    int order;                ///< B-spline order
    const double *qfac;       ///< convolution pre-factors, x is the fastest index
    const double *vfac;       ///< pre-factors for the virial, only used if ev is set
    int version;              ///< changes whenever the pre-factors change
    double recip[3][3];       ///< reciprocal box matrix
  };

  /// Largest B-spline order of the kernels
  static constexpr int PME_MAX_ORDER = 8;

  /// Reciprocal space potential of the multipoles, only for a single MPI rank
  /** \param frac 4 values per atom, the first 3 are the distances to the grid point below
    *             in units of the grid spacing
    * \param igrid 4 values per atom, the first 3 are the indices of this grid point
    *              (frac and igrid can be null, if they are the same as in the last call)
    * \param fmp 10 fractional multipoles per atom
    * \param ev null or 7 sums over the grid, see k_pme_convolution_ev
    * \param fphi null or 20 values per atom
    * \return false if not available, then nothing was computed **/
  bool compute_pme_mpole(const PMEGrid &g, const double *frac, const int *igrid,
                         double **fmp, double *ev, double **fphi);

  /// Reciprocal space potentials of the induced dipoles, only for a single MPI rank
  /** uind and uinp must be on the device already, the grid and the B-splines are those
    * of the last call to compute_pme_mpole()
    * \param a conversion matrix from Cartesian to fractional coordinates
    * \param fphid,fphip,fphidp 10, 10, and 20 values per atom for uind, uinp, and the sum
    * \return false if not available, then nothing was computed **/
  bool compute_pme_uind(const PMEGrid &g, const double a[3][3], double **fphid,
                        double **fphip, double **fphidp);

  /// Reciprocal space forces for one coefficient per atom, only for a single MPI rank
  /** The forces are added to those on the device
    * \param frac same as in compute_pme_mpole(), and the coefficient as 4th value
    * \return false if not available, then nothing was computed **/
  bool compute_pme_coeff(const PMEGrid &g, const double *frac, const int *igrid, double *ev);

  // -------------------------- DEVICE DATA -------------------------

  /// Device Properties and Atom and Neighbor storage
  Device<numtyp,acctyp> *device;

  /// Geryon device
  UCL_Device *ucl_device;

  /// Device Timers
  UCL_Timer time_pair;

  /// Host device load balancer

  /// LAMMPS pointer for screen output
  FILE *screen;

  // --------------------------- ATOM DATA --------------------------

  /// Atom Data
  Atom<numtyp,acctyp> *atom;

  UCL_Vector<numtyp,numtyp> polar1, polar2, polar3, polar4, polar5;

  /// cast host arrays into a single array for atom->extra
  void cast_extra_data(int* amtype, int* amgroup, double** rpole,
    double** uind, double** uinp, double* pval=nullptr);

  /// Per-atom arrays
  UCL_Vector<acctyp,acctyp> _tep, _fieldp;
  int _nmax, _max_tep_size, _max_fieldp_size;

  int _bsorder;
  UCL_Vector<numtyp4,numtyp4> _thetai1, _thetai2, _thetai3;
  UCL_Vector<int,int> _igrid;
  UCL_Vector<numtyp2,numtyp2> _cgrid_brick;
  UCL_Vector<acctyp,acctyp> _fdip_phi1, _fdip_phi2, _fdip_sum_phi;
  int _max_thetai_size;
  int _nzlo_out, _nzhi_out, _nylo_out, _nyhi_out, _nxlo_out, _nxhi_out;
  int _ngridx, _ngridy, _ngridz, _num_grid_points;

  /// Grid for the entire box, FFTs and convolution pre-factors for compute_umutual1()
  UCL_D_Vec<numtyp2> _pme_grid;
  UCL_Vector<numtyp,numtyp> _pme_qfac;
  FFT3d _pme_fft;
  int _pme_qfac_version;
  bool _pme_failed;

  /// The same for a second grid of compute_pme_coeff(), and pre-factors for the virial
  UCL_Vector<numtyp,numtyp> _pme_qfac2, _pme_vfac, _pme_vfac2;
  FFT3d _pme_fft2;
  int _pme_qfac2_version, _pme_vfac_version, _pme_vfac2_version;

  /// Per-atom input and output, and sums over the rows of the grid
  UCL_Vector<numtyp4,numtyp4> _pme_frac;
  UCL_Vector<numtyp,numtyp> _pme_fmp, _pme_fphi;
  UCL_Vector<acctyp,acctyp> _pme_ev;

  int _end_command_queue;

  // ------------------------ FORCE/ENERGY DATA -----------------------

  Answer<numtyp,acctyp> *ans;

  // --------------------------- NBOR DATA ----------------------------

  /// Neighbor data
  Neighbor *nbor;
  /// Device storage for 1-5 special neighbor counts
  UCL_D_Vec<int> dev_nspecial15;
  /// Device storage for special neighbors
  UCL_D_Vec<tagint> dev_special15, dev_special15_t;

  int add_onefive_neighbors();

  UCL_D_Vec<int> dev_short_nbor;

  // ------------------------- DEVICE KERNELS -------------------------
  UCL_Program *pair_program, *pme_program;
  UCL_Kernel k_multipole, k_udirect2b, k_umutual2b, k_polar;
  UCL_Kernel k_fphi_uind, k_fphi_mpole;
  UCL_Kernel k_special15, k_short_nbor;
  UCL_Kernel k_pme_grid_uind, k_pme_convolution, k_pme_field_uind;
  UCL_Kernel k_pme_bspline, k_pme_grid_mpole, k_pme_grid_coeff, k_pme_convolution_ev;
  UCL_Kernel k_pme_fphi_mpole, k_pme_fphi_uind, k_pme_force_coeff;
  inline int block_size() { return _block_size; }
  inline void set_kernel(const int /*eflag*/, const int /*vflag*/) {}

  // --------------------------- TEXTURES -----------------------------
  UCL_Texture pos_tex;
  UCL_Texture q_tex;

 protected:
  bool _compiled;
  int _block_size, _block_bio_size, _threads_per_atom;
  int _extra_fields;
  double _max_bytes, _max_an_bytes, _maxspecial, _maxspecial15, _max_nbors;
  double _gpu_overhead, _driver_overhead;
  int _timestep;
  bool short_nbor_polar_avail;
  bool _solver_lists_avail;   ///< false after the neighbor lists have changed
  UCL_D_Vec<int> *_nbor_data;

  numtyp _aewald,_felec;
  numtyp _off2_hal,_off2_repulse,_off2_disp,_off2_mpole,_off2_polar;

  int _eflag, _vflag;

  void compile_kernels(UCL_Device &dev, const void *pair_string,
     const char *kname_multipole, const char *kname_udirect2b,
     const char *kname_umutual2b, const char *kname_polar,
     const char *kname_fphi_uind, const char *kname_fphi_mpole,
     const char *kname_short_nbor, const char* kname_special15);

  virtual int multipole_real(const int eflag, const int vflag) = 0;
  virtual int udirect2b(const int eflag, const int vflag) = 0;
  virtual int umutual2b(const int eflag, const int vflag) = 0;
  /// Allocate or resize the arrays for the B-spline coefficients
  void alloc_splines(const int inum_full, const int bsorder);

  // building blocks of the compute_pme functions
  bool pme_setup(const int nx, const int ny, const int nz, FFT3d &fft);
  void pme_factors(UCL_Vector<numtyp,numtyp> &dev, int &dev_version, const double *host,
                   const int numel, const int version);
  void pme_splines(const double *frac, const int *igrid, const int bsorder);
  bool pme_solve(const PMEGrid &g, FFT3d &fft, UCL_Vector<numtyp,numtyp> &qfac,
                 UCL_Vector<numtyp,numtyp> &vfac, const bool ev, const bool backward);
  void pme_sum_ev(const PMEGrid &g, double *ev);
  bool pme_fail(const char *msg);
  template <class vec_t> void pme_resize(vec_t &vec, const int n, const enum UCL_MEMOPT host_opt,
                                         const enum UCL_MEMOPT dev_opt) {
    if (vec.cols()==0) vec.alloc(n,*ucl_device,host_opt,dev_opt);
    else if (n>(int)vec.cols()) vec.resize(n);
  }

  virtual int fphi_uind();
  virtual int fphi_mpole();
  virtual int polar_real(const int eflag, const int vflag) = 0;
};

}

#endif
