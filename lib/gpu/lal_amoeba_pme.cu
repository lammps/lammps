// **************************************************************************
//                               amoeba_pme.cu
//                             -------------------
//                          Trung Dac Nguyen (U Chicago)
//
//  Device code for the particle mesh Ewald grids of the AMOEBA and HIPPO styles
//  and for the vector operations of the induced dipole solver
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

/* ----------------------------------------------------------------------
   pme_bspline = B-spline coefficients and their first 3 derivatives
   adapted from Tinker bsplgen() routine
   frac = distance to the grid point below in units of the grid spacing
------------------------------------------------------------------------- */

#define PME_MAX_ORDER 8

ucl_inline void pme_bsplgen(const numtyp w, const int n, __global numtyp4 *restrict theta)
{
  // b[i][k] = i-th coefficient of the order k+1 recursion, then of the derivatives

  numtyp b[PME_MAX_ORDER][PME_MAX_ORDER];
  for (int i=0; i<PME_MAX_ORDER; i++)
    for (int k=0; k<PME_MAX_ORDER; k++) b[i][k]=(numtyp)0;

  // 2nd and 3rd order recursion

  b[1][1] = w;
  b[0][1] = (numtyp)1.0 - w;
  b[2][2] = (numtyp)0.5 * w * b[1][1];
  b[1][2] = (numtyp)0.5 * (((numtyp)1.0+w)*b[0][1] + ((numtyp)2.0-w)*b[1][1]);
  b[0][2] = (numtyp)0.5 * ((numtyp)1.0-w) * b[0][1];

  // standard B-spline recursion to desired order

  for (int i=4; i<=n; i++) {
    const int k = i-1;
    const numtyp denom = ucl_recip((numtyp)k);
    b[i-1][i-1] = denom * w * b[k-1][k-1];
    for (int j=1; j<=i-2; j++)
      b[i-j-1][i-1] = denom * ((w+(numtyp)j)*b[i-j-2][k-1] + ((numtyp)(i-j)-w)*b[i-j-1][k-1]);
    b[0][i-1] = denom * ((numtyp)1.0-w) * b[0][k-1];
  }

  // derivative d is built from the order n-d recursion by d differences

  for (int d=1; d<=3; d++) {
    const int k = n-d-1;
    for (int m=n-d; m<n; m++) {
      b[m][k] = b[m-1][k];
      for (int i=m-1; i>=1; i--) b[i][k] = b[i-1][k] - b[i][k];
      b[0][k] = -b[0][k];
    }
  }

  for (int i=0; i<n; i++) {
    numtyp4 v;
    v.x = b[i][n-1];
    v.y = b[i][n-2];
    v.z = b[i][n-3];
    v.w = b[i][n-4];
    theta[i] = v;
  }
}

__kernel void k_pme_bspline(const __global numtyp4 *restrict frac,
                            __global numtyp4 *restrict thetai1,
                            __global numtyp4 *restrict thetai2,
                            __global numtyp4 *restrict thetai3,
                            const int bsorder, const int inum)
{
  int ii=GLOBAL_ID_X;

  if (ii<inum) {
    const numtyp4 w = frac[ii];
    const int istart = fast_mul(ii,bsorder);
    pme_bsplgen(w.x,bsorder,&thetai1[istart]);
    pme_bsplgen(w.y,bsorder,&thetai2[istart]);
    pme_bsplgen(w.z,bsorder,&thetai3[istart]);
  }
}

/* ----------------------------------------------------------------------
   pme_grid_mpole = spread fractional multipoles onto the real part of the grid
   fmp = 10 values per atom
------------------------------------------------------------------------- */

__kernel void k_pme_grid_mpole(const __global numtyp *restrict fmp,
                               const __global numtyp4 *restrict thetai1,
                               const __global numtyp4 *restrict thetai2,
                               const __global numtyp4 *restrict thetai3,
                               const __global int *restrict igrid,
                               __global numtyp2 *restrict grid,
                               const int bsorder, const int inum,
                               const int nx, const int ny, const int nz)
{
  int ii=GLOBAL_ID_X;

  if (ii<inum) {
    const int nlpts = (bsorder-1) / 2;
    const int ix0 = igrid[4*ii] - nlpts;
    const int iy0 = igrid[4*ii+1] - nlpts;
    const int iz0 = igrid[4*ii+2] - nlpts;
    const int istart = fast_mul(ii,bsorder);

    numtyp q[10];
    for (int m=0; m<10; m++) q[m] = fmp[10*ii+m];

    for (int kb=0; kb<bsorder; kb++) {
      const numtyp4 v = thetai3[istart+kb];
      const int iz = pme_wrap(iz0+kb,nz);

      for (int jb=0; jb<bsorder; jb++) {
        const numtyp4 u = thetai2[istart+jb];
        const int iy = pme_wrap(iy0+jb,ny);
        const int row = (iz*ny + iy)*nx;

        const numtyp term0 = q[0]*u.x*v.x + q[2]*u.y*v.x + q[3]*u.x*v.y +
          q[5]*u.z*v.x + q[6]*u.x*v.z + q[9]*u.y*v.y;
        const numtyp term1 = q[1]*u.x*v.x + q[7]*u.y*v.x + q[8]*u.x*v.y;
        const numtyp term2 = q[4]*u.x*v.x;

        for (int ib=0; ib<bsorder; ib++) {
          const numtyp4 t = thetai1[istart+ib];
          __global numtyp2 *g = &grid[row + pme_wrap(ix0+ib,nx)];
          atomicAdd(&g->x, term0*t.x + term1*t.y + term2*t.z);
        }
      }
    }
  }
}

/* ----------------------------------------------------------------------
   pme_grid_coeff = spread one coefficient per atom, stored in frac.w
------------------------------------------------------------------------- */

__kernel void k_pme_grid_coeff(const __global numtyp4 *restrict frac,
                               const __global numtyp4 *restrict thetai1,
                               const __global numtyp4 *restrict thetai2,
                               const __global numtyp4 *restrict thetai3,
                               const __global int *restrict igrid,
                               __global numtyp2 *restrict grid,
                               const int bsorder, const int inum,
                               const int nx, const int ny, const int nz)
{
  int ii=GLOBAL_ID_X;

  if (ii<inum) {
    const int nlpts = (bsorder-1) / 2;
    const int ix0 = igrid[4*ii] - nlpts;
    const int iy0 = igrid[4*ii+1] - nlpts;
    const int iz0 = igrid[4*ii+2] - nlpts;
    const int istart = fast_mul(ii,bsorder);
    const numtyp c = frac[ii].w;

    for (int kb=0; kb<bsorder; kb++) {
      const numtyp v0 = c*thetai3[istart+kb].x;
      const int iz = pme_wrap(iz0+kb,nz);
      for (int jb=0; jb<bsorder; jb++) {
        const numtyp term = v0*thetai2[istart+jb].x;
        const int iy = pme_wrap(iy0+jb,ny);
        const int row = (iz*ny + iy)*nx;
        for (int ib=0; ib<bsorder; ib++) {
          __global numtyp2 *g = &grid[row + pme_wrap(ix0+ib,nx)];
          atomicAdd(&g->x, term*thetai1[istart+ib].x);
        }
      }
    }
  }
}

/* ----------------------------------------------------------------------
   pme_convolution_ev = same as pme_convolution, but also sums up, with the
   squared structure factor S2 = |grid|^2 and the reciprocal vector h,
     ev[0]   = sum qfac*S2
     ev[1-6] = sum vfac*S2 * (hx*hx, hy*hy, hz*hz, hx*hy, hx*hz, hy*hz)
   one work item per row of the grid, the host adds up the rows
------------------------------------------------------------------------- */

__kernel void k_pme_convolution_ev(__global numtyp2 *restrict grid,
                                   const __global numtyp *restrict qfac,
                                   const __global numtyp *restrict vfac,
                                   __global acctyp *restrict ev,
                                   const int nx, const int ny, const int nz,
                                   const numtyp r00, const numtyp r01, const numtyp r02,
                                   const numtyp r10, const numtyp r11, const numtyp r12,
                                   const numtyp r20, const numtyp r21, const numtyp r22)
{
  int row=GLOBAL_ID_X;

  if (row<ny*nz) {
    const int k = row/ny;
    const int j = row-k*ny;
    const numtyp r2 = (j >= (ny+1)/2) ? j-ny : j;
    const numtyp r3 = (k >= (nz+1)/2) ? k-nz : k;

    acctyp sum[7];
    for (int m=0; m<7; m++) sum[m]=(acctyp)0;

    for (int i=0; i<nx; i++) {
      const int n = row*nx+i;
      const numtyp r1 = (i >= (nx+1)/2) ? i-nx : i;
      const numtyp h1 = r00*r1 + r01*r2 + r02*r3;
      const numtyp h2 = r10*r1 + r11*r2 + r12*r3;
      const numtyp h3 = r20*r1 + r21*r2 + r22*r3;

      numtyp2 g = grid[n];
      const numtyp q = qfac[n];
      const numtyp struc2 = g.x*g.x + g.y*g.y;
      const numtyp vterm = vfac[n]*struc2;
      sum[0] += q*struc2;
      sum[1] += h1*h1*vterm;
      sum[2] += h2*h2*vterm;
      sum[3] += h3*h3*vterm;
      sum[4] += h1*h2*vterm;
      sum[5] += h1*h3*vterm;
      sum[6] += h2*h3*vterm;
      g.x *= q;
      g.y *= q;
      grid[n] = g;
    }

    for (int m=0; m<7; m++) ev[7*row+m] = sum[m];
  }
}

/* ----------------------------------------------------------------------
   potential on the grid and its derivatives at an atom, in the order of Tinker
   uses the real part of the grid for part = 0, otherwise the imaginary part
------------------------------------------------------------------------- */

ucl_inline void pme_fphi(const __global numtyp4 *restrict thetai1,
                         const __global numtyp4 *restrict thetai2,
                         const __global numtyp4 *restrict thetai3,
                         const __global int *restrict igrid,
                         const __global numtyp2 *restrict grid, const int part,
                         const int bsorder, const int ii,
                         const int nx, const int ny, const int nz, numtyp *phi)
{
  const int nlpts = (bsorder-1) / 2;
  const int ix0 = igrid[4*ii] - nlpts;
  const int iy0 = igrid[4*ii+1] - nlpts;
  const int iz0 = igrid[4*ii+2] - nlpts;
  const int istart = fast_mul(ii,bsorder);

  for (int m=0; m<20; m++) phi[m]=(numtyp)0;

  for (int kb=0; kb<bsorder; kb++) {
    const numtyp4 v = thetai3[istart+kb];
    const int iz = pme_wrap(iz0+kb,nz);
    numtyp tu00=(numtyp)0, tu10=(numtyp)0, tu01=(numtyp)0, tu20=(numtyp)0, tu11=(numtyp)0;
    numtyp tu02=(numtyp)0, tu30=(numtyp)0, tu21=(numtyp)0, tu12=(numtyp)0, tu03=(numtyp)0;

    for (int jb=0; jb<bsorder; jb++) {
      const numtyp4 u = thetai2[istart+jb];
      const int iy = pme_wrap(iy0+jb,ny);
      const int row = (iz*ny + iy)*nx;
      numtyp t0=(numtyp)0, t1=(numtyp)0, t2=(numtyp)0, t3=(numtyp)0;

      for (int ib=0; ib<bsorder; ib++) {
        const numtyp4 t = thetai1[istart+ib];
        const numtyp2 g = grid[row + pme_wrap(ix0+ib,nx)];
        const numtyp tq = (part==0) ? g.x : g.y;
        t0 += tq*t.x;
        t1 += tq*t.y;
        t2 += tq*t.z;
        t3 += tq*t.w;
      }

      tu00 += t0*u.x;
      tu10 += t1*u.x;
      tu01 += t0*u.y;
      tu20 += t2*u.x;
      tu11 += t1*u.y;
      tu02 += t0*u.z;
      tu30 += t3*u.x;
      tu21 += t2*u.y;
      tu12 += t1*u.z;
      tu03 += t0*u.w;
    }

    phi[0] += tu00*v.x;
    phi[1] += tu10*v.x;
    phi[2] += tu01*v.x;
    phi[3] += tu00*v.y;
    phi[4] += tu20*v.x;
    phi[5] += tu02*v.x;
    phi[6] += tu00*v.z;
    phi[7] += tu11*v.x;
    phi[8] += tu10*v.y;
    phi[9] += tu01*v.y;
    phi[10] += tu30*v.x;
    phi[11] += tu03*v.x;
    phi[12] += tu00*v.w;
    phi[13] += tu21*v.x;
    phi[14] += tu20*v.y;
    phi[15] += tu12*v.x;
    phi[16] += tu02*v.y;
    phi[17] += tu10*v.z;
    phi[18] += tu01*v.z;
    phi[19] += tu11*v.y;
  }
}

/* ----------------------------------------------------------------------
   pme_fphi_mpole = potential of the multipoles, 20 values per atom
------------------------------------------------------------------------- */

__kernel void k_pme_fphi_mpole(const __global numtyp4 *restrict thetai1,
                               const __global numtyp4 *restrict thetai2,
                               const __global numtyp4 *restrict thetai3,
                               const __global int *restrict igrid,
                               const __global numtyp2 *restrict grid,
                               __global numtyp *restrict fphi,
                               const int bsorder, const int inum,
                               const int nx, const int ny, const int nz)
{
  int ii=GLOBAL_ID_X;

  if (ii<inum) {
    numtyp phi[20];
    pme_fphi(thetai1,thetai2,thetai3,igrid,grid,0,bsorder,ii,nx,ny,nz,phi);
    for (int m=0; m<20; m++) fphi[20*ii+m] = phi[m];
  }
}

/* ----------------------------------------------------------------------
   pme_fphi_uind = potentials of the induced dipoles, 40 values per atom:
   10 for uind, 10 for uinp, and 20 for the sum of both
------------------------------------------------------------------------- */

__kernel void k_pme_fphi_uind(const __global numtyp4 *restrict thetai1,
                              const __global numtyp4 *restrict thetai2,
                              const __global numtyp4 *restrict thetai3,
                              const __global int *restrict igrid,
                              const __global numtyp2 *restrict grid,
                              __global numtyp *restrict fphi,
                              const int bsorder, const int inum,
                              const int nx, const int ny, const int nz)
{
  int ii=GLOBAL_ID_X;

  if (ii<inum) {
    numtyp phid[20], phip[20];
    pme_fphi(thetai1,thetai2,thetai3,igrid,grid,0,bsorder,ii,nx,ny,nz,phid);
    pme_fphi(thetai1,thetai2,thetai3,igrid,grid,1,bsorder,ii,nx,ny,nz,phip);
    for (int m=0; m<10; m++) {
      fphi[40*ii+m] = phid[m];
      fphi[40*ii+10+m] = phip[m];
    }
    for (int m=0; m<20; m++) fphi[40*ii+20+m] = phid[m]+phip[m];
  }
}

/* ----------------------------------------------------------------------
   pme_force_coeff = add the forces of one coefficient per atom, stored in frac.w
   b = conversion from fractional to Cartesian derivatives
------------------------------------------------------------------------- */

__kernel void k_pme_force_coeff(const __global numtyp4 *restrict frac,
                                const __global numtyp4 *restrict thetai1,
                                const __global numtyp4 *restrict thetai2,
                                const __global numtyp4 *restrict thetai3,
                                const __global int *restrict igrid,
                                const __global numtyp2 *restrict grid,
                                __global acctyp3 *restrict ans,
                                const int bsorder, const int inum,
                                const int nx, const int ny, const int nz,
                                const numtyp b00, const numtyp b01, const numtyp b02,
                                const numtyp b10, const numtyp b11, const numtyp b12,
                                const numtyp b20, const numtyp b21, const numtyp b22)
{
  int ii=GLOBAL_ID_X;

  if (ii<inum) {
    const int nlpts = (bsorder-1) / 2;
    const int ix0 = igrid[4*ii] - nlpts;
    const int iy0 = igrid[4*ii+1] - nlpts;
    const int iz0 = igrid[4*ii+2] - nlpts;
    const int istart = fast_mul(ii,bsorder);
    const numtyp c = frac[ii].w;

    numtyp de1=(numtyp)0, de2=(numtyp)0, de3=(numtyp)0;

    for (int kb=0; kb<bsorder; kb++) {
      const numtyp4 v = thetai3[istart+kb];
      const int iz = pme_wrap(iz0+kb,nz);
      for (int jb=0; jb<bsorder; jb++) {
        const numtyp4 u = thetai2[istart+jb];
        const int iy = pme_wrap(iy0+jb,ny);
        const int row = (iz*ny + iy)*nx;
        numtyp t0=(numtyp)0, t1=(numtyp)0;
        for (int ib=0; ib<bsorder; ib++) {
          const numtyp4 t = thetai1[istart+ib];
          const numtyp g = grid[row + pme_wrap(ix0+ib,nx)].x;
          t0 += g*t.x;
          t1 += g*t.y;
        }
        de1 += t1*u.x*v.x;
        de2 += t0*u.y*v.x;
        de3 += t0*u.x*v.y;
      }
    }

    acctyp3 f = ans[ii];
    f.x -= c*(b00*de1 + b01*de2 + b02*de3);
    f.y -= c*(b10*de1 + b11*de2 + b12*de3);
    f.z -= c*(b20*de1 + b21*de2 + b22*de3);
    ans[ii] = f;
  }
}

/* ----------------------------------------------------------------------
   kernels for the conjugate gradient solver of the induced dipoles
   the vectors have 3 values for each owned atom
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   pcg_scatter = copy a vector to uind and uinp of the owned and the ghost atoms
   owner = index of the owned atom for each atom
------------------------------------------------------------------------- */

__kernel void k_pcg_scatter(const __global acctyp3 *restrict vec,
                            const __global int *restrict owner,
                            __global numtyp4 *restrict extra,
                            const int nall)
{
  int i=GLOBAL_ID_X;

  if (i<nall) {
    const acctyp3 v = vec[owner[i]];
    numtyp4 u;
    u.x = v.x;
    u.y = v.y;
    u.z = v.z;
    u.w = (numtyp)0;
    extra[3*nall+i] = u;
    extra[4*nall+i] = u;
  }
}

/* ----------------------------------------------------------------------
   pcg_residual = initial residual
   without a guess for the dipoles, only the direct field contributes
------------------------------------------------------------------------- */

__kernel void k_pcg_residual(const __global acctyp3 *restrict udir,
                             const __global acctyp3 *restrict uind,
                             const __global acctyp3 *restrict field,
                             const __global acctyp *restrict poli,
                             __global acctyp3 *restrict rsd,
                             const int inum, const int guess)
{
  int i=GLOBAL_ID_X;

  if (i<inum) {
    const acctyp pinv = (acctyp)1.0/poli[i];
    acctyp3 r = udir[i];
    if (guess) {
      const acctyp3 u = uind[i];
      const acctyp3 f = field[i];
      r.x = (r.x-u.x)*pinv + f.x;
      r.y = (r.y-u.y)*pinv + f.y;
      r.z = (r.z-u.z)*pinv + f.z;
    } else {
      r.x *= pinv;
      r.y *= pinv;
      r.z *= pinv;
    }
    rsd[i] = r;
  }
}

/* ----------------------------------------------------------------------
   pcg_product = matrix times conjugate vector, from the field of that vector
   also partial sums of conj*vec and rsd*zrsd over every nsum-th atom
------------------------------------------------------------------------- */

__kernel void k_pcg_product(const __global acctyp3 *restrict conj,
                            const __global acctyp3 *restrict field,
                            const __global acctyp *restrict poli,
                            const __global acctyp3 *restrict rsd,
                            const __global acctyp3 *restrict zrsd,
                            __global acctyp3 *restrict vec,
                            __global acctyp *restrict sum,
                            const int inum, const int nsum)
{
  int m=GLOBAL_ID_X;

  if (m<nsum) {
    acctyp s0=(acctyp)0, s1=(acctyp)0;
    for (int i=m; i<inum; i+=nsum) {
      const acctyp pinv = (acctyp)1.0/poli[i];
      const acctyp3 c = conj[i];
      const acctyp3 f = field[i];
      acctyp3 v;
      v.x = c.x*pinv - f.x;
      v.y = c.y*pinv - f.y;
      v.z = c.z*pinv - f.z;
      vec[i] = v;
      s0 += c.x*v.x + c.y*v.y + c.z*v.z;
      const acctyp3 r = rsd[i];
      const acctyp3 z = zrsd[i];
      s1 += r.x*z.x + r.y*z.y + r.z*z.z;
    }
    sum[2*m] = s0;
    sum[2*m+1] = s1;
  }
}

/* ----------------------------------------------------------------------
   pcg_update = new dipoles and residual
------------------------------------------------------------------------- */

__kernel void k_pcg_update(const __global acctyp3 *restrict conj,
                           const __global acctyp3 *restrict vec,
                           __global acctyp3 *restrict uind,
                           __global acctyp3 *restrict rsd,
                           const int inum, const acctyp a)
{
  int i=GLOBAL_ID_X;

  if (i<inum) {
    const acctyp3 c = conj[i];
    const acctyp3 v = vec[i];
    acctyp3 u = uind[i];
    acctyp3 r = rsd[i];
    u.x += a*c.x;
    u.y += a*c.y;
    u.z += a*c.z;
    r.x -= a*v.x;
    r.y -= a*v.y;
    r.z -= a*v.z;
    uind[i] = u;
    rsd[i] = r;
  }
}

/* ----------------------------------------------------------------------
   pcg_norm = partial sums of rsd*zrsd and rsd*rsd over every nsum-th atom
------------------------------------------------------------------------- */

__kernel void k_pcg_norm(const __global acctyp3 *restrict rsd,
                         const __global acctyp3 *restrict zrsd,
                         __global acctyp *restrict sum,
                         const int inum, const int nsum)
{
  int m=GLOBAL_ID_X;

  if (m<nsum) {
    acctyp s0=(acctyp)0, s1=(acctyp)0;
    for (int i=m; i<inum; i+=nsum) {
      const acctyp3 r = rsd[i];
      const acctyp3 z = zrsd[i];
      s0 += r.x*z.x + r.y*z.y + r.z*z.z;
      s1 += r.x*r.x + r.y*r.y + r.z*r.z;
    }
    sum[2*m] = s0;
    sum[2*m+1] = s1;
  }
}

/* ----------------------------------------------------------------------
   pcg_direction = new conjugate vector, the old one is not used if b is zero
------------------------------------------------------------------------- */

__kernel void k_pcg_direction(const __global acctyp3 *restrict zrsd,
                              __global acctyp3 *restrict conj,
                              const int inum, const acctyp b)
{
  int i=GLOBAL_ID_X;

  if (i<inum) {
    acctyp3 z = zrsd[i];
    if (b != (acctyp)0) {
      const acctyp3 c = conj[i];
      z.x += b*c.x;
      z.y += b*c.y;
      z.z += b*c.z;
    }
    conj[i] = z;
  }
}

/* ----------------------------------------------------------------------
   pcg_peek = add the scaled residual to the converged dipoles
------------------------------------------------------------------------- */

__kernel void k_pcg_peek(const __global acctyp3 *restrict rsd,
                         const __global acctyp *restrict poli,
                         __global acctyp3 *restrict uind,
                         const int inum, const acctyp peek)
{
  int i=GLOBAL_ID_X;

  if (i<inum) {
    const acctyp term = peek*poli[i];
    const acctyp3 r = rsd[i];
    acctyp3 u = uind[i];
    u.x += term*r.x;
    u.y += term*r.y;
    u.z += term*r.z;
    uind[i] = u;
  }
}

#endif
