// **************************************************************************
//                               amoeba_pme.cu
//                             -------------------
//                          Trung Dac Nguyen (U Chicago)
//
//  Device code for the particle mesh Ewald grids of the AMOEBA and HIPPO styles
//  and for the vector operations of the induced dipole solver,
//  and conversion of the torques to forces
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
   with nset = 1, uinp is not used and the imaginary part remains zero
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
                              const numtyp a20, const numtyp a21, const numtyp a22,
                              const int nset)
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
          if (nset>1) atomicAdd(&g->y, term0p*t.x + term1p*t.y);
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
                               const numtyp self, const int nset)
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
          if (nset>1) {
            p0 += g.y*t.x;
            p1 += g.y*t.y;
          }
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

    if (nset>1) {
      f = fieldp[ii+inum];
      f.x += self*p.x - (a00*p100 + a01*p010 + a02*p001);
      f.y += self*p.y - (a10*p100 + a11*p010 + a12*p001);
      f.z += self*p.z - (a20*p100 + a21*p010 + a22*p001);
      fieldp[ii+inum] = f;
    }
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
   pcg_udir = direct field times polarizability, also the first guess for uind
   grad   = gradient of the potential of the multipoles on the grid
   fieldp = direct field of the real space term
   scale  = removes the energy conversion factor from grad
   self   = factor of the self term
------------------------------------------------------------------------- */

__kernel void k_pcg_udir(const __global numtyp4 *restrict extra,
                         const __global numtyp *restrict grad,
                         const __global acctyp3 *restrict fieldp,
                         const __global acctyp *restrict poli,
                         __global acctyp3 *restrict udir,
                         __global acctyp3 *restrict uind,
                         const int inum, const acctyp scale, const acctyp self)
{
  int i=GLOBAL_ID_X;

  if (i<inum) {
    const numtyp4 p = extra[i];
    const acctyp a = poli[i];
    acctyp3 f = fieldp[i];
    f.x = a*(f.x + self*p.y - scale*grad[3*i]);
    f.y = a*(f.y + self*p.z - scale*grad[3*i+1]);
    f.z = a*(f.z + self*p.w - scale*grad[3*i+2]);
    udir[i] = f;
    uind[i] = f;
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

/* ----------------------------------------------------------------------
   The next kernels compute the forces of the grids and collect the torques
   of all terms, so that they are converted to forces only once per time step.

   mat = conversion matrices from the host, 218 values:
     mat[0-99]    = Cartesian to fractional multipoles, 10x10
     mat[100-199] = fractional to Cartesian potential, 10x10
     mat[200-208] = Cartesian to fractional dipoles, 3x3
     mat[209-217] = derivatives on the grid to Cartesian forces, 3x3
   ev = energy and virial (xx, yy, zz, xy, xz, yz) per atom, 7 values
   tq = sum of the torques per atom
   the order of multipoles and potentials is that of Tinker
------------------------------------------------------------------------- */

#define PME_FTC 100
#define PME_A 200
#define PME_B 209

// multipoles of an atom from the global frame multipoles in extra

ucl_inline void pme_cmp(const __global numtyp4 *restrict extra, const int i, const int nall,
                        numtyp *c)
{
  const numtyp4 p1 = extra[i];
  const numtyp4 p2 = extra[nall+i];
  const numtyp4 p3 = extra[2*nall+i];
  c[0] = p1.x;
  c[1] = p1.y;
  c[2] = p1.z;
  c[3] = p1.w;
  c[4] = p2.x;
  c[5] = p2.w;
  c[6] = p3.y;
  c[7] = (numtyp)2.0*p2.y;
  c[8] = (numtyp)2.0*p2.z;
  c[9] = (numtyp)2.0*p3.x;
}

// multiply with one of the 10x10 matrices, which do not mix different moments

ucl_inline void pme_matvec(const __global numtyp *restrict m, const numtyp *in, numtyp *out)
{
  out[0] = m[0]*in[0];
  for (int j=1; j<4; j++) {
    out[j] = (numtyp)0;
    for (int k=1; k<4; k++) out[j] += m[10*j+k]*in[k];
  }
  for (int j=4; j<10; j++) {
    out[j] = (numtyp)0;
    for (int k=4; k<10; k++) out[j] += m[10*j+k]*in[k];
  }
}

// contributions of multipoles c in the potential p to the torque and virial

ucl_inline void pme_torque(const numtyp *c, const numtyp *p, acctyp3 *t)
{
  const numtyp two = (numtyp)2.0;
  t->x += c[3]*p[2] - c[2]*p[3] + two*(c[6]-c[5])*p[9] + c[8]*p[7] + c[9]*p[5] -
    c[7]*p[8] - c[9]*p[6];
  t->y += c[1]*p[3] - c[3]*p[1] + two*(c[4]-c[6])*p[8] + c[7]*p[9] + c[8]*p[6] -
    c[8]*p[4] - c[9]*p[7];
  t->z += c[2]*p[1] - c[1]*p[2] + two*(c[5]-c[4])*p[7] + c[7]*p[4] + c[9]*p[8] -
    c[7]*p[5] - c[8]*p[9];
}

ucl_inline void pme_virial(const numtyp *c, const numtyp *p, __global acctyp *restrict v)
{
  const numtyp two = (numtyp)2.0;
  const numtyp half = (numtyp)0.5;
  v[0] -= c[1]*p[1] + two*c[4]*p[4] + c[7]*p[7] + c[8]*p[8];
  v[1] -= c[2]*p[2] + two*c[5]*p[5] + c[7]*p[7] + c[9]*p[9];
  v[2] -= c[3]*p[3] + two*c[6]*p[6] + c[8]*p[8] + c[9]*p[9];
  v[3] -= half*(c[2]*p[1] + c[1]*p[2]) + (c[4]+c[5])*p[7] +
    half*(c[7]*(p[4]+p[5]) + c[8]*p[9] + c[9]*p[8]);
  v[4] -= half*(c[3]*p[1] + c[1]*p[3]) + (c[4]+c[6])*p[8] +
    half*(c[8]*(p[4]+p[6]) + c[7]*p[9] + c[9]*p[7]);
  v[5] -= half*(c[3]*p[2] + c[2]*p[3]) + (c[5]+c[6])*p[9] +
    half*(c[9]*(p[5]+p[6]) + c[7]*p[8] + c[8]*p[7]);
}

// add q times the 3 derivatives of term k of the potential

ucl_inline void pme_deriv(const numtyp q, const __global numtyp *restrict phi, const int k,
                          numtyp *d)
{
  const int deriv1[10] = {1, 4, 7, 8, 10, 15, 17, 13, 14, 19};
  const int deriv2[10] = {2, 7, 5, 9, 13, 11, 18, 15, 19, 16};
  const int deriv3[10] = {3, 8, 9, 6, 14, 16, 12, 19, 17, 18};
  d[0] += q*phi[deriv1[k]];
  d[1] += q*phi[deriv2[k]];
  d[2] += q*phi[deriv3[k]];
}

ucl_inline void pme_add_force(const __global numtyp *restrict b, const numtyp scale,
                              const numtyp *d, __global acctyp3 *restrict ans)
{
  acctyp3 f = *ans;
  f.x -= scale*(b[0]*d[0] + b[1]*d[1] + b[2]*d[2]);
  f.y -= scale*(b[3]*d[0] + b[4]*d[1] + b[5]*d[2]);
  f.z -= scale*(b[6]*d[0] + b[7]*d[1] + b[8]*d[2]);
  *ans = f;
}

/* ----------------------------------------------------------------------
   pme_fmp = fractional multipoles, with dipole != 0 including the induced dipoles
------------------------------------------------------------------------- */

__kernel void k_pme_fmp(const __global numtyp4 *restrict extra,
                        const __global numtyp *restrict mat,
                        __global numtyp *restrict fmp,
                        const int inum, const int nall, const int dipole)
{
  int i=GLOBAL_ID_X;

  if (i<inum) {
    numtyp c[10], q[10];
    pme_cmp(extra,i,nall,c);
    if (dipole) {
      const numtyp4 p = extra[4*nall+i];
      c[1] += p.x;
      c[2] += p.y;
      c[3] += p.z;
    }
    pme_matvec(mat,c,q);
    for (int m=0; m<10; m++) fmp[10*i+m] = q[m];
  }
}

/* ----------------------------------------------------------------------
   pme_mpole_force = forces and torques of the multipoles in their own potential
   sets ev, and field = potential gradient for the direct field
------------------------------------------------------------------------- */

__kernel void k_pme_mpole_force(const __global numtyp4 *restrict extra,
                                const __global numtyp *restrict mat,
                                const __global numtyp *restrict fmp,
                                const __global numtyp *restrict fphi,
                                __global acctyp3 *restrict ans,
                                __global acctyp3 *restrict tq,
                                __global acctyp *restrict ev,
                                __global numtyp *restrict field,
                                const int inum, const int nall, const numtyp felec)
{
  int i=GLOBAL_ID_X;

  if (i<inum) {
    const __global numtyp *q = &fmp[10*i];
    const __global numtyp *phi = &fphi[20*i];
    numtyp c[10], phi10[10], cphi[10];
    numtyp d[3] = {(numtyp)0, (numtyp)0, (numtyp)0};

    acctyp e = (acctyp)0;
    for (int k=0; k<10; k++) {
      phi10[k] = felec*phi[k];
      e += q[k]*phi10[k];
      pme_deriv(q[k],phi,k,d);
    }
    pme_add_force(&mat[PME_B],felec,d,&ans[i]);

    pme_cmp(extra,i,nall,c);
    pme_matvec(&mat[PME_FTC],phi10,cphi);
    for (int k=0; k<3; k++) field[3*i+k] = cphi[k+1];

    ev[7*i] = (acctyp)0.5*e;
    for (int m=1; m<7; m++) ev[7*i+m] = (acctyp)0;
    pme_virial(c,cphi,&ev[7*i+1]);

    acctyp3 t = tq[i];
    pme_torque(c,cphi,&t);
    tq[i] = t;
  }
}

/* ----------------------------------------------------------------------
   pme_polar_force = forces and torques between multipoles and induced dipoles
   fphi  = potential of the multipoles, 20 values per atom
   fphiu = potentials of the induced dipoles from pme_fphi_uind, 40 values per atom
   self  = factor of the self term of the torque
------------------------------------------------------------------------- */

__kernel void k_pme_polar_force(const __global numtyp4 *restrict extra,
                                const __global numtyp *restrict mat,
                                const __global numtyp *restrict fmp,
                                const __global numtyp *restrict fphi,
                                const __global numtyp *restrict fphiu,
                                __global acctyp3 *restrict ans,
                                __global acctyp3 *restrict tq,
                                __global acctyp *restrict ev,
                                const int inum, const int nall,
                                const numtyp felec, const numtyp self)
{
  int i=GLOBAL_ID_X;

  if (i<inum) {
    const __global numtyp *q = &fmp[10*i];
    const __global numtyp *phi = &fphi[20*i];
    const __global numtyp *phid = &fphiu[40*i];
    const __global numtyp *phip = &fphiu[40*i+10];
    const __global numtyp *phidp = &fphiu[40*i+20];
    const __global numtyp *a = &mat[PME_A];
    const numtyp4 ud = extra[3*nall+i];
    const numtyp4 up = extra[4*nall+i];

    numtyp d[3] = {(numtyp)0, (numtyp)0, (numtyp)0};
    for (int k=0; k<3; k++) {
      const numtyp fd = a[3*k]*ud.x + a[3*k+1]*ud.y + a[3*k+2]*ud.z;
      const numtyp fp = a[3*k]*up.x + a[3*k+1]*up.y + a[3*k+2]*up.z;
      pme_deriv(fd+fp,phi,k+1,d);
      pme_deriv(fd,phip,k+1,d);
      pme_deriv(fp,phid,k+1,d);
    }
    for (int k=0; k<10; k++) pme_deriv(q[k],phidp,k,d);
    pme_add_force(&mat[PME_B],(numtyp)0.5*felec,d,&ans[i]);

    // Cartesian potentials, for the induced dipoles the average of both sets

    numtyp c[10], phi10[10], cphi[10], cphidp[10], cd[4], cp[4];
    pme_cmp(extra,i,nall,c);
    for (int k=0; k<10; k++) phi10[k] = (numtyp)0.5*felec*phidp[k];
    pme_matvec(&mat[PME_FTC],phi10,cphidp);
    for (int k=0; k<10; k++) phi10[k] = felec*phi[k];
    pme_matvec(&mat[PME_FTC],phi10,cphi);
    for (int j=1; j<4; j++) {
      cd[j] = cp[j] = (numtyp)0;
      for (int k=1; k<4; k++) {
        const numtyp m = felec*mat[PME_FTC+10*j+k];
        cd[j] += m*phid[k];
        cp[j] += m*phip[k];
      }
    }

    __global acctyp *v = &ev[7*i+1];
    pme_virial(c,cphidp,v);
    const numtyp half = (numtyp)0.5;
    const numtyp quarter = (numtyp)0.25;
    const numtyp sx = ud.x+up.x, sy = ud.y+up.y, sz = ud.z+up.z;
    v[0] -= half*(sx*cphi[1] + cd[1]*up.x + cp[1]*ud.x);
    v[1] -= half*(sy*cphi[2] + cd[2]*up.y + cp[2]*ud.y);
    v[2] -= half*(sz*cphi[3] + cd[3]*up.z + cp[3]*ud.z);
    v[3] -= quarter*(sy*cphi[1] + sx*cphi[2] + cd[1]*up.y + cp[1]*ud.y + cd[2]*up.x + cp[2]*ud.x);
    v[4] -= quarter*(sz*cphi[1] + sx*cphi[3] + cd[1]*up.z + cp[1]*ud.z + cd[3]*up.x + cp[3]*ud.x);
    v[5] -= quarter*(sz*cphi[2] + sy*cphi[3] + cd[2]*up.z + cp[2]*ud.z + cd[3]*up.y + cp[3]*ud.y);

    acctyp3 t = tq[i];
    pme_torque(c,cphidp,&t);
    t.x += half*self*(c[2]*sz - c[3]*sy);
    t.y += half*self*(c[3]*sx - c[1]*sz);
    t.z += half*self*(c[1]*sy - c[2]*sx);
    tq[i] = t;
  }
}

/* ----------------------------------------------------------------------
   tq_add = add the torques of a pairwise term, start a new sum with first != 0
------------------------------------------------------------------------- */

__kernel void k_tq_add(const __global acctyp3 *restrict tep,
                       __global acctyp3 *restrict tq,
                       const int inum, const int first)
{
  int i=GLOBAL_ID_X;

  if (i<inum) {
    acctyp3 t = tep[i];
    if (!first) {
      const acctyp3 t0 = tq[i];
      t.x += t0.x;
      t.y += t0.y;
      t.z += t0.z;
    }
    tq[i] = t;
  }
}

/* ----------------------------------------------------------------------
   tq_force = convert the torques to forces on the atoms that define the local
   frames, and add their virial to ev
   same as PairAmoeba::torque2force(), adapted from Tinker torque() routine
   frame = 8 values per atom: index of the atoms for the z, x, and y axis,
           type of the frame, the owned atoms of those 3 atoms,
           and the sign of the y axis for chiral sites, else 0
   different atoms add to the force of the same atom: needs atomic operations
------------------------------------------------------------------------- */

// same as in amoeba_utils.cpp

#define TQ_NOFRAME 0
#define TQ_ZONLY 1
#define TQ_ZTHENX 2
#define TQ_BISECTOR 3
#define TQ_ZBISECT 4
#define TQ_THREEFOLD 5

ucl_inline acctyp3 tq_vec(const acctyp x, const acctyp y, const acctyp z)
{
  acctyp3 v;
  v.x = x;
  v.y = y;
  v.z = z;
  return v;
}

ucl_inline acctyp tq_dot(const acctyp3 a, const acctyp3 b)
{
  return a.x*b.x + a.y*b.y + a.z*b.z;
}

ucl_inline acctyp3 tq_cross(const acctyp3 a, const acctyp3 b)
{
  return tq_vec(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x);
}

// return s*a + t*b

ucl_inline acctyp3 tq_comb(const acctyp s, const acctyp3 a, const acctyp t, const acctyp3 b)
{
  return tq_vec(s*a.x + t*b.x, s*a.y + t*b.y, s*a.z + t*b.z);
}

// normalize a vector and return its length

ucl_inline acctyp tq_norm(acctyp3 *a)
{
  const acctyp r = sqrt(tq_dot(*a,*a));
  a->x /= r;
  a->y /= r;
  a->z /= r;
  return r;
}

ucl_inline acctyp tq_sin(const acctyp c)
{
  return sqrt((acctyp)1.0 - c*c);
}

// force on the end of axis w for the 3-fold frame, u and v are the other two axes
// wpcos = cosine between w and the sum of all axes, which has the length psiz

ucl_inline acctyp3 tq_threefold(const acctyp3 trq, const acctyp3 u, const acctyp3 v,
                                const acctyp3 w, const acctyp wsiz, const acctyp wpcos,
                                const acctyp psiz)
{
  acctyp3 r = tq_comb((acctyp)1.0,u,(acctyp)1.0,v);
  tq_norm(&r);
  const acctyp rwsin = tq_sin(tq_dot(r,w));
  const acctyp dphidr = -tq_dot(trq,r);
  acctyp3 del = tq_cross(r,w);
  tq_norm(&del);
  const acctyp dphiddel = -tq_dot(trq,del);
  const acctyp3 eps = tq_cross(del,w);
  return tq_comb(dphidr/(wsiz*rwsin),del,dphiddel*wpcos/(wsiz*psiz),eps);
}

ucl_inline void tq_add_force(__global acctyp3 *restrict ans, const int i, const acctyp3 f)
{
  atomicAdd(&ans[i].x,f.x);
  atomicAdd(&ans[i].y,f.y);
  atomicAdd(&ans[i].z,f.z);
}

__kernel void k_tq_force(const __global numtyp4 *restrict x_,
                         const __global int *restrict frame,
                         const __global acctyp3 *restrict tq,
                         __global acctyp3 *restrict ans,
                         __global acctyp *restrict ev,
                         const int inum)
{
  int i=GLOBAL_ID_X;

  if (i<inum && frame[8*i+3]!=TQ_NOFRAME) {
    const int axetyp = frame[8*i+3];
    const acctyp3 trq = tq[i];
    const acctyp one = (acctyp)1.0;
    const acctyp half = (acctyp)0.5;

    // vectors to the atoms on the z, x, and y axis

    const numtyp4 xi = x_[i];
    const numtyp4 xa = x_[frame[8*i]];
    const numtyp4 xc = x_[frame[8*i+1]];
    const numtyp4 xd = x_[frame[8*i+2]];
    const acctyp3 ra = tq_vec(xa.x-xi.x, xa.y-xi.y, xa.z-xi.z);
    const acctyp3 rc = tq_vec(xc.x-xi.x, xc.y-xi.y, xc.z-xi.z);
    const acctyp3 rd = tq_vec(xd.x-xi.x, xd.y-xi.y, xd.z-xi.z);

    // construct the three rotation axes for the local frame

    acctyp3 u = ra;
    const acctyp usiz = tq_norm(&u);

    acctyp3 v = rc;
    if (axetyp==TQ_ZONLY)
      v = (fabs(u.x) > (acctyp)0.866) ? tq_vec((acctyp)0,one,(acctyp)0) :
        tq_vec(one,(acctyp)0,(acctyp)0);
    const acctyp vsiz = tq_norm(&v);

    acctyp3 w = (axetyp==TQ_ZBISECT || axetyp==TQ_THREEFOLD) ? rd : tq_cross(u,v);
    const acctyp wsiz = tq_norm(&w);

    // negative of dot product of torque with unit vectors gives
    // result of infinitesimal rotation along these vectors

    const acctyp dphidu = -tq_dot(trq,u);
    const acctyp dphidv = -tq_dot(trq,v);
    const acctyp dphidw = -tq_dot(trq,w);

    // forces on the atoms on the z, x, and y axis, with opposite sign

    acctyp3 fz = tq_vec((acctyp)0,(acctyp)0,(acctyp)0);
    acctyp3 fx = fz, fy = fz;

    if (axetyp==TQ_ZONLY || axetyp==TQ_ZTHENX || axetyp==TQ_BISECTOR) {
      acctyp3 uv = tq_cross(v,u);
      acctyp3 uw = tq_cross(w,u);
      tq_norm(&uv);
      tq_norm(&uw);
      const acctyp uvsin = tq_sin(tq_dot(u,v));
      const acctyp scale = (axetyp==TQ_BISECTOR) ? half : one;
      fz = tq_comb(dphidv/(usiz*uvsin),uv,scale*dphidw/usiz,uw);
      if (axetyp==TQ_BISECTOR) {
        acctyp3 vw = tq_cross(w,v);
        tq_norm(&vw);
        fx = tq_comb(-dphidu/(vsiz*uvsin),uv,half*dphidw/vsiz,vw);
      } else if (axetyp==TQ_ZTHENX) {
        fx = tq_comb(-dphidu/(vsiz*uvsin),uv,(acctyp)0,uv);
      }

    } else if (axetyp==TQ_ZBISECT) {

      // additional axes, and the projection of v and w onto the ru-plane

      acctyp3 r = tq_comb(one,v,one,w);
      tq_norm(&r);
      acctyp3 s = tq_cross(u,r);
      tq_norm(&s);
      acctyp3 ur = tq_cross(r,u);
      acctyp3 us = tq_cross(s,u);
      tq_norm(&ur);
      tq_norm(&us);
      const acctyp ursin = tq_sin(tq_dot(u,r));
      const acctyp vscos = tq_dot(v,s);
      const acctyp wscos = tq_dot(w,s);
      const acctyp vssin = tq_sin(vscos);
      const acctyp wssin = tq_sin(wscos);
      acctyp3 t1 = tq_comb(one,v,-vscos,s);
      acctyp3 t2 = tq_comb(one,w,-wscos,s);
      tq_norm(&t1);
      tq_norm(&t2);
      const acctyp utsin = tq_sin(tq_dot(u,t1)) + tq_sin(tq_dot(u,t2));
      const acctyp dphidr = -tq_dot(trq,r);
      const acctyp dphids = -tq_dot(trq,s);
      fz = tq_comb(dphidr/(usiz*ursin),ur,dphids/usiz,us);
      const acctyp tv = dphidu/(vsiz*utsin);
      const acctyp tw = dphidu/(wsiz*utsin);
      fx = tq_comb(vssin*tv,s,-vscos*tv,t1);
      fy = tq_comb(wssin*tw,s,-wscos*tw,t2);

    } else if (axetyp==TQ_THREEFOLD) {
      acctyp3 p = tq_vec(u.x+v.x+w.x, u.y+v.y+w.y, u.z+v.z+w.z);
      const acctyp psiz = tq_norm(&p);
      fy = tq_threefold(trq,u,v,w,wsiz,tq_dot(w,p),psiz);
      fz = tq_threefold(trq,v,w,u,usiz,tq_dot(u,p),psiz);
      fx = tq_threefold(trq,u,w,v,vsiz,tq_dot(v,p),psiz);
    }

    tq_add_force(ans,frame[8*i+4],tq_vec(-fz.x,-fz.y,-fz.z));
    if (axetyp!=TQ_ZONLY)
      tq_add_force(ans,frame[8*i+5],tq_vec(-fx.x,-fx.y,-fx.z));
    if (axetyp==TQ_ZBISECT || axetyp==TQ_THREEFOLD)
      tq_add_force(ans,frame[8*i+6],tq_vec(-fy.x,-fy.y,-fy.z));
    tq_add_force(ans,i,tq_vec(fz.x+fx.x+fy.x, fz.y+fx.y+fy.y, fz.z+fx.z+fy.z));

    __global acctyp *vir = &ev[7*i+1];
    vir[0] += rc.x*fx.x + rd.x*fy.x + ra.x*fz.x;
    vir[1] += rc.y*fx.y + rd.y*fy.y + ra.y*fz.y;
    vir[2] += rc.z*fx.z + rd.z*fy.z + ra.z*fz.z;
    vir[3] += half*(rc.y*fx.x + rd.y*fy.x + ra.y*fz.x + rc.x*fx.y + rd.x*fy.y + ra.x*fz.y);
    vir[4] += half*(rc.z*fx.x + rd.z*fy.x + ra.z*fz.x + rc.x*fx.z + rd.x*fy.z + ra.x*fz.z);
    vir[5] += half*(rc.z*fx.y + rd.z*fy.y + ra.z*fz.y + rc.y*fx.z + rd.y*fy.z + ra.y*fz.z);
  }
}

/* ----------------------------------------------------------------------
   rotate_mpole = rotate the multipoles from the local to the global frame
   same as PairAmoeba::chkpole(), rotmat(), and rotsite()
   sets everything in extra except for uind and uinp. Ghost atoms use the data
   of their owned atom, since periodic images have the same orientation
   mpole = 16 values per owned atom: charge, dipole, 3x3 quadrupole, pval,
           amtype, amgroup
   chiral sites: the signs in mpole belong to the sign of the y axis in frame
------------------------------------------------------------------------- */

__kernel void k_rotate_mpole(const __global numtyp4 *restrict x_,
                             const __global int *restrict frame,
                             const __global acctyp *restrict mpole,
                             const __global int *restrict owner,
                             __global numtyp4 *restrict extra,
                             const int nall)
{
  int ig=GLOBAL_ID_X;

  if (ig<nall) {
    const int i = owner[ig];
    const __global int *fr = &frame[8*i];
    const int axetyp = fr[3];
    const acctyp one = (acctyp)1.0;
    const acctyp zero = (acctyp)0.0;

    acctyp p[13];
    for (int k=0; k<13; k++) p[k] = mpole[16*i+k];

    acctyp3 ax = tq_vec(one,zero,zero);
    acctyp3 az = tq_vec(zero,zero,one);

    if (axetyp!=TQ_NOFRAME) {
      const numtyp4 xi = x_[i];
      const numtyp4 xa = x_[fr[0]];
      const numtyp4 xc = x_[fr[1]];
      const numtyp4 xd = x_[fr[2]];
      acctyp3 ra = tq_vec(xa.x-xi.x, xa.y-xi.y, xa.z-xi.z);
      acctyp3 rc = tq_vec(xc.x-xi.x, xc.y-xi.y, xc.z-xi.z);
      acctyp3 rd = tq_vec(xd.x-xi.x, xd.y-xi.y, xd.z-xi.z);

      // invert the components with the y axis, if the chirality is different

      if (axetyp==TQ_ZTHENX && fr[7]!=0) {
        const acctyp3 bd = tq_comb(one,ra,-one,rd);
        const acctyp3 cd = tq_comb(one,rc,-one,rd);
        const acctyp vol = -tq_dot(rd,tq_cross(bd,cd));
        if ((fr[7]<0 && vol>zero) || (fr[7]>0 && vol<zero)) {
          p[2] = -p[2];
          p[5] = -p[5];
          p[7] = -p[7];
          p[9] = -p[9];
          p[11] = -p[11];
        }
      }

      // z axis, and a vector in the plane of the z and x axis

      tq_norm(&ra);
      if (axetyp==TQ_ZONLY) {
        az = ra;
        if (fabs(az.x) > (acctyp)0.866) ax = tq_vec(zero,one,zero);
      } else if (axetyp==TQ_ZTHENX) {
        az = ra;
        ax = rc;
      } else if (axetyp==TQ_BISECTOR) {
        tq_norm(&rc);
        az = tq_comb(one,ra,one,rc);
        tq_norm(&az);
        ax = rc;
      } else if (axetyp==TQ_ZBISECT) {
        tq_norm(&rc);
        tq_norm(&rd);
        az = ra;
        ax = tq_comb(one,rc,one,rd);
        tq_norm(&ax);
      } else if (axetyp==TQ_THREEFOLD) {
        tq_norm(&rc);
        tq_norm(&rd);
        az = tq_vec(ra.x+rc.x+rd.x, ra.y+rc.y+rd.y, ra.z+rc.z+rd.z);
        tq_norm(&az);
        ax = rc;
      }
      ax = tq_comb(one,ax,-tq_dot(ax,az),az);
      tq_norm(&ax);
    }
    const acctyp3 ay = tq_cross(az,ax);

    // rows are the x, y, and z axis

    acctyp r[9];
    r[0] = ax.x; r[1] = ax.y; r[2] = ax.z;
    r[3] = ay.x; r[4] = ay.y; r[5] = ay.z;
    r[6] = az.x; r[7] = az.y; r[8] = az.z;

    acctyp d[3], t[9], q[9];
    for (int j=0; j<3; j++) {
      d[j] = p[1]*r[j] + p[2]*r[3+j] + p[3]*r[6+j];
      for (int k=0; k<3; k++)
        t[3*k+j] = p[4+3*k]*r[j] + p[5+3*k]*r[3+j] + p[6+3*k]*r[6+j];
    }
    for (int k=0; k<3; k++)
      for (int j=0; j<3; j++)
        q[3*k+j] = r[k]*t[j] + r[3+k]*t[3+j] + r[6+k]*t[6+j];

    // same order as in BaseAmoeba::cast_extra_data()

    numtyp4 e;
    e.x = p[0];
    e.y = d[0];
    e.z = d[1];
    e.w = d[2];
    extra[ig] = e;
    e.x = q[0];
    e.y = q[1];
    e.z = q[2];
    e.w = q[4];
    extra[nall+ig] = e;
    e.x = q[5];
    e.y = q[8];
    e.z = mpole[16*i+14];
    e.w = mpole[16*i+15];
    extra[2*nall+ig] = e;
    e.x = mpole[16*i+13];
    e.y = (numtyp)0;
    e.z = (numtyp)0;
    e.w = (numtyp)0;
    extra[5*nall+ig] = e;
  }
}

/* ----------------------------------------------------------------------
   tq_sum = partial sums of ev, the host adds them up
------------------------------------------------------------------------- */

__kernel void k_tq_sum(const __global acctyp *restrict ev,
                       __global acctyp *restrict sum,
                       const int inum, const int nsum)
{
  int m=GLOBAL_ID_X;

  if (m<nsum) {
    acctyp s[7];
    for (int k=0; k<7; k++) s[k] = (acctyp)0;
    for (int i=m; i<inum; i+=nsum)
      for (int k=0; k<7; k++) s[k] += ev[7*i+k];
    for (int k=0; k<7; k++) sum[7*m+k] = s[k];
  }
}

#endif
