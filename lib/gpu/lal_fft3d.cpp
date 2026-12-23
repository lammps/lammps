/***************************************************************************
                                 fft3d.cpp
                             -------------------
                          Trung Dac Nguyen (U Chicago)

  Class for in-place complex 3d FFTs on the device

 __________________________________________________________________________
    This file is part of the LAMMPS Accelerator Library (LAMMPS_AL)
 __________________________________________________________________________

    begin                :
    email                : trung.nguyen@northwestern.edu
 ***************************************************************************/

#include "lal_fft3d.h"

#if defined(USE_CUDA) && !defined(USE_OPENCL) && !defined(USE_HIP)
#define LAL_USE_CUFFT
#include <cuda.h>
#include <cufft.h>
#endif

namespace LAMMPS_AL {

#ifdef LAL_USE_CUFFT

bool FFT3d::available() { return true; }

bool FFT3d::setup(const int nx, const int ny, const int nz, const bool dbl, void *queue) {
  if (_ready && nx==_nx && ny==_ny && nz==_nz && dbl==_dbl) return true;
  clear();

  cufftHandle plan;
  if (cufftPlan3d(&plan, nz, ny, nx, dbl ? CUFFT_Z2Z : CUFFT_C2C) != CUFFT_SUCCESS)
    return false;
  if (cufftSetStream(plan, *(CUstream *)queue) != CUFFT_SUCCESS) {
    cufftDestroy(plan);
    return false;
  }

  _plan=plan;
  _nx=nx;
  _ny=ny;
  _nz=nz;
  _dbl=dbl;
  _ready=true;
  return true;
}

bool FFT3d::compute(void *data, const bool forward) {
  if (!_ready) return false;
  const int dir = forward ? CUFFT_FORWARD : CUFFT_INVERSE;
  const CUdeviceptr ptr = *(CUdeviceptr *)data;
  cufftResult result;
  if (_dbl) {
    auto *grid = (cufftDoubleComplex *)ptr;
    result = cufftExecZ2Z(_plan, grid, grid, dir);
  } else {
    auto *grid = (cufftComplex *)ptr;
    result = cufftExecC2C(_plan, grid, grid, dir);
  }
  return (result == CUFFT_SUCCESS);
}

void FFT3d::clear() {
  if (_ready) cufftDestroy(_plan);
  _ready=false;
}

#else

bool FFT3d::available() { return false; }

bool FFT3d::setup(const int, const int, const int, const bool, void *) { return false; }

bool FFT3d::compute(void *, const bool) { return false; }

void FFT3d::clear() { _ready=false; }

#endif

}
