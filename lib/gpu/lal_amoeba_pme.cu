// **************************************************************************
//                               amoeba_pme.cu
//                             -------------------
//                          Trung Dac Nguyen (U Chicago)
//
//  Device code for the particle mesh Ewald grids of the AMOEBA and HIPPO styles
//
// __________________________________________________________________________
//    This file is part of the LAMMPS Accelerator Library (LAMMPS_AL)
// __________________________________________________________________________
//
//    begin                :
//    email                : trung.nguyen@northwestern.edu
// ***************************************************************************

// The FFTs in between these kernels use cuFFT, there is no OpenCL version yet

#if defined(NV_KERNEL) || defined(USE_HIP)

#include "lal_preprocessor.h"

// The grid covers the entire periodic box (one MPI rank), x is the fastest index.
// The stencil of an atom can stick out of the box by less than one box length

#define pme_wrap(i, n) (((i) < 0) ? (i)+(n) : (((i) >= (n)) ? (i)-(n) : (i)))

/* ----------------------------------------------------------------------
   pme_grid_uind = spread the induced dipoles onto the grid
   uind goes to the real part and uinp to the imaginary part of the grid
   a = conversion from Cartesian to fractional coordinates
------------------------------------------------------------------------- */

__kernel void k_pme_grid_uind(const __global numtyp4 *restrict extra,
                              const __global numtyp4 *restrict thetai1,
                              const __global numtyp4 *restrict thetai2,
                              const __global numtyp4 *restrict thetai3,
                              const __global int *restrict igrid,
                              __global numtyp2 *restrict grid,
                              const int bsorder, const int inum, const int nall,
                              const int nx, const int ny, const int nz,
                              const numtyp a00, const numtyp a01, const numtyp a02,
                              const numtyp a10, const numtyp a11, const numtyp a12,
                              const numtyp a20, const numtyp a21, const numtyp a22)
{
  int ii=GLOBAL_ID_X;

  if (ii<inum) {
    const int nlpts = (bsorder-1) / 2;
    const int ix0 = igrid[4*ii] - nlpts;
    const int iy0 = igrid[4*ii+1] - nlpts;
    const int iz0 = igrid[4*ii+2] - nlpts;
    const int istart = fast_mul(ii,bsorder);

    const numtyp4 d = extra[3*nall+ii];
    const numtyp4 p = extra[4*nall+ii];

    const numtyp fd0 = a00*d.x + a01*d.y + a02*d.z;
    const numtyp fd1 = a10*d.x + a11*d.y + a12*d.z;
    const numtyp fd2 = a20*d.x + a21*d.y + a22*d.z;
    const numtyp fp0 = a00*p.x + a01*p.y + a02*p.z;
    const numtyp fp1 = a10*p.x + a11*p.y + a12*p.z;
    const numtyp fp2 = a20*p.x + a21*p.y + a22*p.z;

    for (int kb=0; kb<bsorder; kb++) {
      const numtyp4 v = thetai3[istart+kb];
      const int iz = pme_wrap(iz0+kb,nz);

      for (int jb=0; jb<bsorder; jb++) {
        const numtyp4 u = thetai2[istart+jb];
        const int iy = pme_wrap(iy0+jb,ny);
        const int row = (iz*ny + iy)*nx;

        const numtyp uv10 = u.y*v.x;
        const numtyp uv01 = u.x*v.y;
        const numtyp uv00 = u.x*v.x;
        const numtyp term0d = fd1*uv10 + fd2*uv01;
        const numtyp term1d = fd0*uv00;
        const numtyp term0p = fp1*uv10 + fp2*uv01;
        const numtyp term1p = fp0*uv00;

        for (int ib=0; ib<bsorder; ib++) {
          const numtyp4 t = thetai1[istart+ib];
          __global numtyp2 *g = &grid[row + pme_wrap(ix0+ib,nx)];
          atomicAdd(&g->x, term0d*t.x + term1d*t.y);
          atomicAdd(&g->y, term0p*t.x + term1p*t.y);
        }
      }
    }
  }
}

/* ----------------------------------------------------------------------
   pme_convolution = multiply the transformed grid with real pre-factors
------------------------------------------------------------------------- */

__kernel void k_pme_convolution(__global numtyp2 *restrict grid,
                                const __global numtyp *restrict qfac,
                                const int numel)
{
  int i=GLOBAL_ID_X;

  if (i<numel) {
    numtyp2 g = grid[i];
    const numtyp q = qfac[i];
    g.x *= q;
    g.y *= q;
    grid[i] = g;
  }
}

/* ----------------------------------------------------------------------
   pme_field_uind = add the reciprocal space and self terms of the mutual field
   to the real space field and fieldp of umutual2b
   only needs the first derivatives of the potentials on the grid
------------------------------------------------------------------------- */

__kernel void k_pme_field_uind(const __global numtyp4 *restrict extra,
                               const __global numtyp4 *restrict thetai1,
                               const __global numtyp4 *restrict thetai2,
                               const __global numtyp4 *restrict thetai3,
                               const __global int *restrict igrid,
                               const __global numtyp2 *restrict grid,
                               __global acctyp3 *restrict fieldp,
                               const int bsorder, const int inum, const int nall,
                               const int nx, const int ny, const int nz,
                               const numtyp a00, const numtyp a01, const numtyp a02,
                               const numtyp a10, const numtyp a11, const numtyp a12,
                               const numtyp a20, const numtyp a21, const numtyp a22,
                               const numtyp self)
{
  int ii=GLOBAL_ID_X;

  if (ii<inum) {
    const int nlpts = (bsorder-1) / 2;
    const int ix0 = igrid[4*ii] - nlpts;
    const int iy0 = igrid[4*ii+1] - nlpts;
    const int iz0 = igrid[4*ii+2] - nlpts;
    const int istart = fast_mul(ii,bsorder);

    numtyp d100=(numtyp)0, d010=(numtyp)0, d001=(numtyp)0;
    numtyp p100=(numtyp)0, p010=(numtyp)0, p001=(numtyp)0;

    for (int kb=0; kb<bsorder; kb++) {
      const numtyp4 v = thetai3[istart+kb];
      const int iz = pme_wrap(iz0+kb,nz);
      numtyp d00=(numtyp)0, d10=(numtyp)0, d01=(numtyp)0;
      numtyp p00=(numtyp)0, p10=(numtyp)0, p01=(numtyp)0;

      for (int jb=0; jb<bsorder; jb++) {
        const numtyp4 u = thetai2[istart+jb];
        const int iy = pme_wrap(iy0+jb,ny);
        const int row = (iz*ny + iy)*nx;
        numtyp d0=(numtyp)0, d1=(numtyp)0;
        numtyp p0=(numtyp)0, p1=(numtyp)0;

        for (int ib=0; ib<bsorder; ib++) {
          const numtyp4 t = thetai1[istart+ib];
          const numtyp2 g = grid[row + pme_wrap(ix0+ib,nx)];
          d0 += g.x*t.x;
          d1 += g.x*t.y;
          p0 += g.y*t.x;
          p1 += g.y*t.y;
        }
        d00 += d0*u.x;
        d10 += d1*u.x;
        d01 += d0*u.y;
        p00 += p0*u.x;
        p10 += p1*u.x;
        p01 += p0*u.y;
      }
      d100 += d10*v.x;
      d010 += d01*v.x;
      d001 += d00*v.y;
      p100 += p10*v.x;
      p010 += p01*v.x;
      p001 += p00*v.y;
    }

    const numtyp4 d = extra[3*nall+ii];
    const numtyp4 p = extra[4*nall+ii];

    acctyp3 f = fieldp[ii];
    f.x += self*d.x - (a00*d100 + a01*d010 + a02*d001);
    f.y += self*d.y - (a10*d100 + a11*d010 + a12*d001);
    f.z += self*d.z - (a20*d100 + a21*d010 + a22*d001);
    fieldp[ii] = f;

    f = fieldp[ii+inum];
    f.x += self*p.x - (a00*p100 + a01*p010 + a02*p001);
    f.y += self*p.y - (a10*p100 + a11*p010 + a12*p001);
    f.z += self*p.z - (a20*p100 + a21*p010 + a22*p001);
    fieldp[ii+inum] = f;
  }
}

#endif
