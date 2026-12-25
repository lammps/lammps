/***************************************************************************
                                  hippo.h
                             -------------------
                          Trung Dac Nguyen (Northwestern)

  Class for acceleration of the hippo pair style.

 __________________________________________________________________________
    This file is part of the LAMMPS Accelerator Library (LAMMPS_AL)
 __________________________________________________________________________

    begin                :
    email                : trung.nguyen@northwestern.edu
 ***************************************************************************/

#ifndef LAL_HIPPO_H
#define LAL_HIPPO_H

#include "lal_base_amoeba.h"

namespace LAMMPS_AL {

template <class numtyp, class acctyp>
class Hippo : public BaseAmoeba<numtyp, acctyp> {
 public:
  Hippo();
  ~Hippo();

  /// Clear any previous data and set up for a new LAMMPS run
  /** \param max_nbors initial number of rows in the neighbor matrix
    * \param cell_size cutoff + skin
    *
    * Returns:
    * -  0 if successful
    * - -1 if fix gpu not found
    * - -3 if there is an out of memory error
    * - -4 if the GPU library was not compiled for GPU
    * - -5 Double precision is not supported on card **/
  int init(const int ntypes, const int max_amtype, const int max_amclass,
           const double *host_pdamp, const double *host_thole,
           const double *host_dirdamp, const int *host_amtype2class,
           const double *host_special_mpole,
           const double *host_special_repel,
           const double *host_special_disp,
           const double *host_special_polar_wscale,
           const double *host_special_polar_piscale,
           const double *host_special_polar_pscale,
           const double *host_sizpr, const double *host_dmppr, const double *host_elepr,
           const double *host_csix, const double *host_adisp,
           const double *host_pcore, const double *host_palpha,
           const double *host_chgct, const double *host_dmpct,
           const int nlocal, const int nall, const int max_nbors,
           const int maxspecial, const int maxspecial15, const double cell_size,
           FILE *_screen,
           const double polar_dscale, const double polar_uscale);

  /// Compute repulsion with device neighboring
  virtual void compute_repulsion(const int ago, const int inum_full,
                          const int nall, double **host_x,
                          int *host_type, int *host_amtype,
                          int *host_amgroup, double **host_rpole,
                          double *sublo, double *subhi, tagint *tag,
                          int **nspecial, tagint **special,
                          int *nspecial15, tagint **special15,
                          const bool eflag_in, const bool vflag_in,
                          const bool eatom, const bool vatom,
                          int **ilist, int **jnum,
                          bool &success,
                          const double aewald, const double off2_repulse,
                          double *host_q, double *boxlo, double *prd,
                          double cut2, double c0, double c1, double c2,
                          double c3, double c4, double c5,void** tep_ptr);

  /// Compute dispersion real-space with device neighboring
  virtual void compute_dispersion_real(int *host_amtype,  int *host_amgroup,
                                double **host_rpole, const double aewald,
                                const double off2_disp);

  /// Compute charge transfer with device neighboring
  /** Must be called before compute_polar_real(), which copies the answers of all terms
    * \param off cutoff
    * \param cut distance where the energy switching to the cutoff begins **/
  void compute_charge_transfer(const double felec, const double off, const double cut);

  /// Compute multipole real-space with device neighboring
  virtual void compute_multipole_real(const int ago, const int inum_full, const int nall,
                double **host_x, int *host_type, int *host_amtype,
                int *host_amgroup, double **host_rpole, double *host_pval,
                double *sublo, double *subhi, tagint *tag, int **nspecial, tagint **special,
                int *nspecial15, tagint **special15,
                const bool eflag, const bool vflag,
                const bool eatom, const bool vatom,
                int **ilist, int **numj, bool &success,
                const double aewald, const double felec, const double off2_mpole, double *charge,
                double *boxlo, double *prd, void **tep_ptr);

   /// Compute the real space part of the permanent field (udirect2b) with device neighboring
   virtual void compute_udirect2b(int *host_amtype, int *host_amgroup, double **host_rpole,
                  double **host_uind, double **host_uinp, double* host_pval,
                  const double aewald, const double off2_polar, void** fieldp_ptr);

   /// Compute the real space part of the induced field (umutual2b) with device neighboring
   virtual void compute_umutual2b(int *host_amtype, int *host_amgroup, double **host_rpole,
                                   double **host_uind, double **host_uinp, double *host_pval,
                                   const double aewald, const double off2_polar,
                                   void** fieldp_ptr);

  /// Compute polar real-space with device neighboring
  virtual void compute_polar_real(int *host_amtype, int *host_amgroup, double **host_rpole,
                double **host_uind, double **host_uinp, double *host_pval,
                const bool eflag_in, const bool vflag_in,
                const bool eatom, const bool vatom,
                const double aewald, const double felec, const double off2_polar,
                void **tep_ptr);

  /// Settings of the induced dipole solver
  struct SolverParams {
    int nx, ny, nz;          ///< size of the grid
    const double *qfac;      ///< convolution pre-factors
    int qfac_version;        ///< changes whenever the pre-factors change
    double a[3][3];          ///< conversion from Cartesian to fractional coordinates
    double self;             ///< factor of the self term of the field
    double aewald;           ///< Ewald coefficient
    double off2_polar;       ///< square of the cutoff for the real space field
    double off2_precond;     ///< square of the cutoff for the preconditioner
    bool precond;            ///< use the preconditioner
    bool guess;              ///< start from the dipoles in uind
    double udiag;            ///< diagonal factor of the preconditioner
    double peek;             ///< factor of the last update from the residual
    int maxiter;             ///< maximum number of iterations
    double tolerance;        ///< converged, if eps is smaller
    double scale;            ///< eps = scale times the norm of the residual
    double felec;            ///< energy conversion factor used in compute_mpole_kspace()
  };

  /// Solve for the induced dipoles on the device, only for a single MPI rank
  /** The direct and the mutual field of HIPPO are the same for uind and uinp,
    * so that only one set of dipoles is needed.
    * Must be called with the B-splines on the device
    * \param owner index of the owned atom for each owned and ghost atom,
    *              only used after the neighbor lists have changed
    * \param pol polarizability of the owned atoms
    * \param start 0 = use udir and uind from the host, after compute_udirect2b()
    *              1 = compute udir on the device, use uind from the host
    *              2 = compute udir on the device and start with uind = udir
    *              1 and 2 need compute_mpole_kspace() in the same step, and return udir
    * \param udir direct field times polarizability for the owned atoms
    * \param uind initial guess on input and dipoles on output for the owned atoms
    * \param iter number of iterations
    * \param eps,epsold error estimates of the last two iterations
    * \return false if not available, then uind was not changed **/
  bool compute_induce(const SolverParams &p, const int *owner, const double *pol,
                      const int start, double **udir, double **uind, int &iter, double &eps,
                      double &epsold);

  /// Collect the torques of all terms on the device, only for a single MPI rank
  /** If on, the torques of the pairwise terms are not copied to the host, and the
    * answers are copied to the host by compute_polar_kspace() and not by
    * compute_polar_real(). Must be set before compute_repulsion().
    * \return false if not available **/
  bool collect_torques(const bool on);

  /// Stop collecting torques and return the sum of those collected so far, 3 per atom
  void collected_torques(void **tq_ptr);

  /// Rotate the multipoles to the global frame for owned and ghost atoms
  /** Replaces the copies of multipoles, types, and induced dipoles from the host
    * until the next call of collect_torques() or update_extra().
    * Must be called after collect_torques() has returned true
    * \param version changes whenever one of the other arguments changes
    * \param frame 8 values per owned atom, see k_tq_force
    * \param mpole 16 values per owned atom, see k_rotate_mpole
    * \param owner index of the owned atom for each owned and ghost atom **/
  void rotate_multipoles(const int version, const int *frame, const double *mpole,
                         const int *owner);

  /// Copy the multipoles from the host, also after rotate_multipoles()
  void update_extra(int *amtype, int *amgroup, double **rpole, double *pval);

  /// Forces and torques from the reciprocal space part of the multipole term
  /** Same grid for multipoles and induced dipoles, collect_torques() must be on
    * \param frac,igrid same as in compute_pme_mpole()
    * \param mat 218 values, see lal_amoeba_pme.cu
    * \return false if not available, then nothing was computed **/
  bool compute_mpole_kspace(const typename BaseAmoeba<numtyp,acctyp>::PMEGrid &g,
                            const double *frac, const int *igrid, const double *mat,
                            const double felec);

  /// Forces from the reciprocal space part of the polar term and from all torques
  /** Must be called after compute_mpole_kspace() and compute_polar_real(),
    * copies the answers of all terms to the host
    * \param self factor of the self term of the torque
    * \param evgrid null or 7 sums over the grid for the virial of all multipoles
    * \param ev energy of compute_mpole_kspace(), and virial (xx, yy, zz, xy, xz, yz)
    *           of all torques and reciprocal space terms, without the one from evgrid
    * \return false if a FFT failed **/
  bool compute_polar_kspace(const typename BaseAmoeba<numtyp,acctyp>::PMEGrid &g,
                            const double felec, const double self, double *evgrid, double *ev);

  /// Clear all host and device data
  /** \note This is called at the beginning of the init() routine **/
  void clear();

  /// Returns memory usage on device per atom
  int bytes_per_atom(const int max_nbors) const;

  /// Total host memory used by library for pair style
  double host_memory_usage() const;

  // --------------------------- TYPE DATA --------------------------

  /// pdamp = coeff_amtype.x; thole = coeff_amtype.y;
  /// dirdamp = coeff_amtype.z; amtype2class = coeff_amtype.w
  UCL_D_Vec<numtyp4> coeff_amtype;
  /// csix = coeff_amclass.x; adisp = coeff_amclass.y;
  UCL_D_Vec<numtyp4> coeff_amclass;
  /// chgct = coeff_qxfer.x; dmpct = coeff_qxfer.y;
  UCL_D_Vec<numtyp4> coeff_qxfer;
  /// sizpr = coeff_rep.x; dmppr = coeff_rep.y; elepr = coeff_rep.z;
  UCL_D_Vec<numtyp4> coeff_rep;
  /// Special polar values [0-4]:
  ///   sp_polar.x = special_polar_wscale
  ///   sp_polar.y special_polar_pscale,
  ///   sp_polar.z = special_polar_piscale
  ///   sp_polar.w = special_mpole
  UCL_D_Vec<numtyp4> sp_polar;
  /// Special nonpolar values [0-4]:
  ///   sp_nonpolar.x = special_hal
  ///   sp_nonpolar.y special_repel
  ///   sp_nonpolar.z = special_disp
  UCL_D_Vec<numtyp4> sp_nonpolar;

  /// If atom type constants fit in shared memory, use fast kernels
  bool shared_types;

  /// Number of atom types
  int _lj_types;

  numtyp _cut2,_c0,_c1,_c2,_c3,_c4,_c5;
  numtyp _polar_dscale, _polar_uscale;
  numtyp _qqrd2e;

  UCL_Kernel k_repulsion, k_dispersion, k_charge_transfer;

  // --------------------- INDUCED DIPOLE SOLVER ----------------------

  UCL_Kernel k_pair_factors, k_dipole_field;
  UCL_Kernel k_precond, k_pcg_scatter, k_pcg_residual, k_pcg_product, k_pcg_update;
  UCL_Kernel k_pcg_norm, k_pcg_direction, k_pcg_peek, k_pcg_udir;

  /// 3 values per owned atom, _pcg_poli has 1 value
  UCL_Vector<acctyp,acctyp> _pcg_udir, _pcg_uind, _pcg_poli;
  UCL_D_Vec<acctyp> _pcg_rsd, _pcg_zrsd, _pcg_conj, _pcg_vec;
  /// Partial sums for the dot products
  UCL_Vector<acctyp,acctyp> _pcg_sum;
  /// Index of the owned atom for each atom
  UCL_Vector<int,int> _pcg_owner;
  /// Neighbor list of the preconditioner, same layout as dev_short_nbor
  UCL_D_Vec<int> dev_precond_nbor;
  /// Factors of the dipole tensors for the pairs in dev_short_nbor and dev_precond_nbor
  UCL_D_Vec<numtyp> _pair_field, _pair_precond;

  // ------------------ TORQUES AND GRID FORCES -----------------------

  UCL_Kernel k_fmp, k_mpole_force, k_polar_force, k_tq_add, k_tq_force, k_tq_sum;
  UCL_Kernel k_rotate_mpole;

  /// Sum of the torques, 3 values per atom
  UCL_Vector<acctyp,acctyp> _tq;
  /// Energy and virial, 7 values per atom, and their partial sums
  UCL_D_Vec<acctyp> _tq_ev;
  UCL_Vector<acctyp,acctyp> _tq_sum;
  /// Fractional multipoles and their potential, 10 and 20 values per atom
  UCL_D_Vec<numtyp> _tq_fmp, _tq_fphi;
  /// Gradient of the potential, 3 values per atom
  UCL_D_Vec<numtyp> _tq_field;
  /// Conversion matrices, and definition of the local frames
  UCL_Vector<numtyp,numtyp> _tq_mat;
  UCL_Vector<int,int> _tq_frame;
  int _tq_frame_version;
  /// Multipoles in the local frame, 16 values per atom
  UCL_Vector<acctyp,acctyp> _mpole;

 protected:
  bool _allocated;
  numtyp _short_off2;                 ///< cutoff of dev_short_nbor, negative if out of date
  bool _tq_collect;                   ///< true if the torques are collected on the device
  bool _extra_device;                 ///< true if atom->extra was set on the device
  bool _tq_first;                     ///< true if there are no torques in this step yet
  int _red_blocks;                    ///< for copying the answers after compute_polar_real()
  bool _eflag_in, _vflag_in, _eatom, _vatom;

  // copy the torques of a pairwise term to the host or collect them
  void finish_torques();
  void build_short_nbor(numtyp off2);
  void send_extra(int *amtype, int *amgroup, double **rpole, double **uind, double **uinp,
                  double *pval);
  void send_owner(const int *owner);
  int repulsion(const int eflag, const int vflag);
  int dispersion_real(const int eflag, const int vflag);
  int multipole_real(const int eflag, const int vflag);
  int udirect2b(const int eflag, const int vflag);
  int umutual2b(const int eflag, const int vflag);
  int polar_real(const int eflag, const int vflag);

  // parts of compute_induce()
  void solver_setup(const SolverParams &p, const int *owner, const double *pol);
  bool solver_pairs(const SolverParams &p);
  bool solver_field(const SolverParams &p, UCL_D_Vec<acctyp> &vec);
  void solver_precond(const SolverParams &p);
  void solver_sums(const int nsum, double &sum0, double &sum1);

};

}

#endif
