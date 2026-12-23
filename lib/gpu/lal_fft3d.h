/***************************************************************************
                                  fft3d.h
                             -------------------
                          Trung Dac Nguyen (U Chicago)

  Class for in-place complex 3d FFTs on the device

 __________________________________________________________________________
    This file is part of the LAMMPS Accelerator Library (LAMMPS_AL)
 __________________________________________________________________________

    begin                :
    email                : trung.nguyen@northwestern.edu
 ***************************************************************************/

#ifndef LAL_FFT3D_H
#define LAL_FFT3D_H

namespace LAMMPS_AL {

/// In-place complex-to-complex 3d FFTs on the device, not normalized in either direction
/** The FFT library header is only included in the .cpp file, since its vector
  * types are in conflict with those of lal_precision.h **/
class FFT3d {
 public:
  FFT3d() : _ready(false), _plan(0), _nx(0), _ny(0), _nz(0), _dbl(false) {}
  ~FFT3d() { clear(); }

  /// True if the library was compiled with an FFT library for the device
  static bool available();

  /// Create the plan, if it differs from the current one
  /** \param nx number of grid points for the fastest varying index
    * \param dbl true for double precision, false for single precision
    * \param queue pointer to the command queue to run the FFTs in
    * \return true if successful **/
  bool setup(const int nx, const int ny, const int nz, const bool dbl, void *queue);

  /// Launch a forward or backward FFT asynchronously
  /** \param data pointer to the device pointer of the grid
    * \return true if successful **/
  bool compute(void *data, const bool forward);

  /// Destroy the plan
  void clear();

 private:
  bool _ready;
  int _plan;
  int _nx, _ny, _nz;
  bool _dbl;
};

}

#endif
