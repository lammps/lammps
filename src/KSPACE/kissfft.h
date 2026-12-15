/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

/*
   we use a stripped down KISS FFT as default FFT for LAMMPS
   this code is adapted from KISS FFT version 131.2.0 plus the later
   checks of the FFT size in kiss_fft_alloc() from the development version
   homepage: https://github.com/mborgerding/kissfft

   changes 2008-2026 by Axel Kohlmeyer <akohlmey@gmail.com>
   - only the complex-to-complex transform of the float or double type is kept
   - the butterflies and the recursion are templates, so that the same code
     can transform several 1d FFTs at once, one per SIMD vector lane
   - kiss_fft_many() performs all 1d FFTs of one direction of a 3d FFT in place
     with buffers that are allocated only once, optionally with OpenMP threads
     (FFT_KISS_THREADS) and SIMD vectorization across the 1d FFTs (FFT_KISS_SIMD)
*/

#ifndef LMP_FFT_KISSFFT
#define LMP_FFT_KISSFFT

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>

#if defined(_OPENMP)
#include <omp.h>
#endif

#ifndef M_PI
#define M_PI 3.141592653589793238462643383279502884197169399375105820974944
#endif

/*
  Copyright (c) 2003-2010, Mark Borgerding

  All rights reserved.

  Redistribution and use in source and binary forms, with or without
  modification, are permitted provided that the following conditions are
  met:

    * Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.

    * Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in
      the documentation and/or other materials provided with the
      distribution.

    * Neither the author nor the names of any contributors may be used
      to endorse or promote products derived from this software without
      specific prior written permission.

  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
  "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
  LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
  A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
  OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
  SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
  LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
  DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
  THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
  (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
  OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

#define KISS_FFT_MALLOC malloc
#define KISS_FFT_FREE free
#define MAXFACTORS 32
/* e.g. an fft of length 128 has 4 factors
 as far as kissfft is concerned: 4*4*4*2  */
struct kiss_fft_state {
  int nfft;
  int inverse;
  int factors[2 * MAXFACTORS];
  FFT_DATA twiddles[1];
};

/* SIMD vectorization across 1d FFTs: each vector lane holds the data of a
   different 1d FFT, so all lanes perform the same operations.  This needs
   the vector extensions of GCC and compatible compilers (Clang, Intel oneAPI);
   lmpfftsettings.h removes FFT_KISS_SIMD for other compilers.
   The vector width follows the instruction set the code is compiled for:
   32 bytes with AVX or later (64-byte vectors were not faster in tests),
   else 16 bytes (SSE2, ARM NEON).  It can be overridden by defining
   KISS_FFT_VEC_BYTES. */

#if defined(FFT_KISS_SIMD)
#if !defined(KISS_FFT_VEC_BYTES)
#if defined(__AVX__)
#define KISS_FFT_VEC_BYTES 32
#else
#define KISS_FFT_VEC_BYTES 16
#endif
#endif

#if defined(FFT_SINGLE)
#define KISS_FFT_LANES (KISS_FFT_VEC_BYTES / 4)
#define KISS_FFT_INDEX_TYPE int32_t
#else
#define KISS_FFT_LANES (KISS_FFT_VEC_BYTES / 8)
#define KISS_FFT_INDEX_TYPE int64_t
#endif

typedef kiss_fft_scalar kiss_fft_vec __attribute__((vector_size(KISS_FFT_VEC_BYTES)));
static_assert(sizeof(kiss_fft_vec) == KISS_FFT_LANES * sizeof(kiss_fft_scalar),
              "Inconsistent number of SIMD lanes for KISS FFT");
struct kiss_fft_vcpx {
  kiss_fft_vec re;
  kiss_fft_vec im;
};

/* the data of KISS_FFT_LANES 1d FFTs is transposed in blocks of
   KISS_FFT_LANES x KISS_FFT_LANES scalars with log2(KISS_FFT_LANES) stages
   of vector shuffles.  in stage b, rows i and i+b exchange blocks of b scalars.
   the index lists select from the concatenation of both rows. */

#if KISS_FFT_LANES == 2
#define KISS_FFT_LO1 0, 2
#define KISS_FFT_HI1 1, 3
#elif KISS_FFT_LANES == 4
#define KISS_FFT_LO1 0, 4, 2, 6
#define KISS_FFT_HI1 1, 5, 3, 7
#define KISS_FFT_LO2 0, 1, 4, 5
#define KISS_FFT_HI2 2, 3, 6, 7
#elif KISS_FFT_LANES == 8
#define KISS_FFT_LO1 0, 8, 2, 10, 4, 12, 6, 14
#define KISS_FFT_HI1 1, 9, 3, 11, 5, 13, 7, 15
#define KISS_FFT_LO2 0, 1, 8, 9, 4, 5, 12, 13
#define KISS_FFT_HI2 2, 3, 10, 11, 6, 7, 14, 15
#define KISS_FFT_LO4 0, 1, 2, 3, 8, 9, 10, 11
#define KISS_FFT_HI4 4, 5, 6, 7, 12, 13, 14, 15
#elif KISS_FFT_LANES == 16
#define KISS_FFT_LO1 0, 16, 2, 18, 4, 20, 6, 22, 8, 24, 10, 26, 12, 28, 14, 30
#define KISS_FFT_HI1 1, 17, 3, 19, 5, 21, 7, 23, 9, 25, 11, 27, 13, 29, 15, 31
#define KISS_FFT_LO2 0, 1, 16, 17, 4, 5, 20, 21, 8, 9, 24, 25, 12, 13, 28, 29
#define KISS_FFT_HI2 2, 3, 18, 19, 6, 7, 22, 23, 10, 11, 26, 27, 14, 15, 30, 31
#define KISS_FFT_LO4 0, 1, 2, 3, 16, 17, 18, 19, 8, 9, 10, 11, 24, 25, 26, 27
#define KISS_FFT_HI4 4, 5, 6, 7, 20, 21, 22, 23, 12, 13, 14, 15, 28, 29, 30, 31
#define KISS_FFT_LO8 0, 1, 2, 3, 4, 5, 6, 7, 16, 17, 18, 19, 20, 21, 22, 23
#define KISS_FFT_HI8 8, 9, 10, 11, 12, 13, 14, 15, 24, 25, 26, 27, 28, 29, 30, 31
#else
#error "Unsupported number of SIMD lanes for KISS FFT"
#endif

#if defined(__clang__) || (__GNUC__ >= 12)
#define KISS_FFT_SHUFFLE(a, b, idx) __builtin_shufflevector(a, b, idx)
#else
typedef KISS_FFT_INDEX_TYPE kiss_fft_ivec __attribute__((vector_size(KISS_FFT_VEC_BYTES)));
#define KISS_FFT_SHUFFLE(a, b, idx) __builtin_shuffle(a, b, (kiss_fft_ivec) {idx})
#endif

/* without unrolling the loops over the rows of a block, GCC keeps the rows
   in memory instead of registers */
#if defined(__clang__)
#define KISS_FFT_UNROLL _Pragma("unroll")
#elif (__GNUC__ >= 8)
#define KISS_FFT_UNROLL _Pragma("GCC unroll 16")
#else
#define KISS_FFT_UNROLL
#endif

#define KISS_FFT_TPAIR(i, j, b)                                           \
  do {                                                                    \
    const kiss_fft_vec lo = KISS_FFT_SHUFFLE(r[i], r[j], KISS_FFT_LO##b); \
    r[j] = KISS_FFT_SHUFFLE(r[i], r[j], KISS_FFT_HI##b);                  \
    r[i] = lo;                                                            \
  } while (0)

static inline void kiss_fft_transpose(kiss_fft_vec *r)
{
#if KISS_FFT_LANES == 2
  KISS_FFT_TPAIR(0, 1, 1);
#elif KISS_FFT_LANES == 4
  KISS_FFT_TPAIR(0, 1, 1);
  KISS_FFT_TPAIR(2, 3, 1);
  KISS_FFT_TPAIR(0, 2, 2);
  KISS_FFT_TPAIR(1, 3, 2);
#elif KISS_FFT_LANES == 8
  KISS_FFT_TPAIR(0, 1, 1);
  KISS_FFT_TPAIR(2, 3, 1);
  KISS_FFT_TPAIR(4, 5, 1);
  KISS_FFT_TPAIR(6, 7, 1);
  KISS_FFT_TPAIR(0, 2, 2);
  KISS_FFT_TPAIR(1, 3, 2);
  KISS_FFT_TPAIR(4, 6, 2);
  KISS_FFT_TPAIR(5, 7, 2);
  KISS_FFT_TPAIR(0, 4, 4);
  KISS_FFT_TPAIR(1, 5, 4);
  KISS_FFT_TPAIR(2, 6, 4);
  KISS_FFT_TPAIR(3, 7, 4);
#elif KISS_FFT_LANES == 16
  for (int i = 0; i < 16; i += 2) KISS_FFT_TPAIR(i, i + 1, 1);
  for (int i = 0; i < 16; i += 4) {
    KISS_FFT_TPAIR(i, i + 2, 2);
    KISS_FFT_TPAIR(i + 1, i + 3, 2);
  }
  for (int i = 0; i < 16; i += 8) {
    for (int k = 0; k < 4; ++k) KISS_FFT_TPAIR(i + k, i + k + 4, 4);
  }
  for (int k = 0; k < 8; ++k) KISS_FFT_TPAIR(k, k + 8, 8);
#endif
}
#endif

/*
  Explanation of macros dealing with complex math:

   C_MUL(m,a,b)         : m = a*b
   C_SUB( res, a,b)     : res = a - b
   C_ADDTO( res , a)    : res += a

  The first argument of C_MUL and the arguments of C_SUB and C_ADDTO may be
  of a SIMD vector type.  The second argument of C_MUL is always a twiddle
  factor and thus a regular complex number, which is broadcast to all lanes.
 * */

#define S_MUL(a, b) ((a) * (b))
#define C_MUL(m, a, b)                          \
  do {                                          \
    (m).re = (a).re * (b).re - (a).im * (b).im; \
    (m).im = (a).re * (b).im + (a).im * (b).re; \
  } while (0)
#define C_MULBYSCALAR(c, s) \
  do {                      \
    (c).re *= (s);          \
    (c).im *= (s);          \
  } while (0)

#define C_ADD(res, a, b)        \
  do {                          \
    (res).re = (a).re + (b).re; \
    (res).im = (a).im + (b).im; \
  } while (0)
#define C_SUB(res, a, b)        \
  do {                          \
    (res).re = (a).re - (b).re; \
    (res).im = (a).im - (b).im; \
  } while (0)
#define C_ADDTO(res, a) \
  do {                  \
    (res).re += (a).re; \
    (res).im += (a).im; \
  } while (0)

#define KISS_FFT_COS(phase) (kiss_fft_scalar) cos(phase)
#define KISS_FFT_SIN(phase) (kiss_fft_scalar) sin(phase)
#define HALF_OF(x) ((x) * ((kiss_fft_scalar) 0.5))

#define kf_cexp(x, phase)          \
  do {                             \
    (x)->re = KISS_FFT_COS(phase); \
    (x)->im = KISS_FFT_SIN(phase); \
  } while (0)

template <typename CPX>
static void kf_bfly2(CPX *Fout, const size_t fstride, kiss_fft_cfg st, int m)
{
  CPX *Fout2;
  const FFT_DATA *tw1 = st->twiddles;
  CPX t;

  Fout2 = Fout + m;
  do {
    C_MUL(t, *Fout2, *tw1);
    tw1 += fstride;
    C_SUB(*Fout2, *Fout, t);
    C_ADDTO(*Fout, t);
    ++Fout2;
    ++Fout;
  } while (--m);
}

template <typename CPX>
static void kf_bfly4(CPX *Fout, const size_t fstride, kiss_fft_cfg st, const size_t m)
{
  const FFT_DATA *tw1, *tw2, *tw3;
  CPX scratch[6];
  size_t k = m;
  const size_t m2 = 2 * m;
  const size_t m3 = 3 * m;

  tw3 = tw2 = tw1 = st->twiddles;

  do {
    C_MUL(scratch[0], Fout[m], *tw1);
    C_MUL(scratch[1], Fout[m2], *tw2);
    C_MUL(scratch[2], Fout[m3], *tw3);

    C_SUB(scratch[5], *Fout, scratch[1]);
    C_ADDTO(*Fout, scratch[1]);
    C_ADD(scratch[3], scratch[0], scratch[2]);
    C_SUB(scratch[4], scratch[0], scratch[2]);
    C_SUB(Fout[m2], *Fout, scratch[3]);
    tw1 += fstride;
    tw2 += fstride * 2;
    tw3 += fstride * 3;
    C_ADDTO(*Fout, scratch[3]);

    if (st->inverse) {
      Fout[m].re = scratch[5].re - scratch[4].im;
      Fout[m].im = scratch[5].im + scratch[4].re;
      Fout[m3].re = scratch[5].re + scratch[4].im;
      Fout[m3].im = scratch[5].im - scratch[4].re;
    } else {
      Fout[m].re = scratch[5].re + scratch[4].im;
      Fout[m].im = scratch[5].im - scratch[4].re;
      Fout[m3].re = scratch[5].re - scratch[4].im;
      Fout[m3].im = scratch[5].im + scratch[4].re;
    }
    ++Fout;
  } while (--k);
}

template <typename CPX>
static void kf_bfly3(CPX *Fout, const size_t fstride, kiss_fft_cfg st, size_t m)
{
  size_t k = m;
  const size_t m2 = 2 * m;
  const FFT_DATA *tw1, *tw2;
  CPX scratch[5];
  const FFT_DATA epi3 = st->twiddles[fstride * m];

  tw1 = tw2 = st->twiddles;

  do {
    C_MUL(scratch[1], Fout[m], *tw1);
    C_MUL(scratch[2], Fout[m2], *tw2);

    C_ADD(scratch[3], scratch[1], scratch[2]);
    C_SUB(scratch[0], scratch[1], scratch[2]);
    tw1 += fstride;
    tw2 += fstride * 2;

    Fout[m].re = Fout->re - HALF_OF(scratch[3].re);
    Fout[m].im = Fout->im - HALF_OF(scratch[3].im);

    C_MULBYSCALAR(scratch[0], epi3.im);

    C_ADDTO(*Fout, scratch[3]);

    Fout[m2].re = Fout[m].re + scratch[0].im;
    Fout[m2].im = Fout[m].im - scratch[0].re;

    Fout[m].re -= scratch[0].im;
    Fout[m].im += scratch[0].re;

    ++Fout;
  } while (--k);
}

template <typename CPX>
static void kf_bfly5(CPX *Fout, const size_t fstride, kiss_fft_cfg st, int m)
{
  CPX *Fout0, *Fout1, *Fout2, *Fout3, *Fout4;
  int u;
  CPX scratch[13];
  const FFT_DATA *twiddles = st->twiddles;
  const FFT_DATA *tw;
  const FFT_DATA ya = twiddles[fstride * m];
  const FFT_DATA yb = twiddles[fstride * 2 * m];

  Fout0 = Fout;
  Fout1 = Fout0 + m;
  Fout2 = Fout0 + 2 * m;
  Fout3 = Fout0 + 3 * m;
  Fout4 = Fout0 + 4 * m;

  tw = st->twiddles;
  for (u = 0; u < m; ++u) {
    scratch[0] = *Fout0;

    C_MUL(scratch[1], *Fout1, tw[u * fstride]);
    C_MUL(scratch[2], *Fout2, tw[2 * u * fstride]);
    C_MUL(scratch[3], *Fout3, tw[3 * u * fstride]);
    C_MUL(scratch[4], *Fout4, tw[4 * u * fstride]);

    C_ADD(scratch[7], scratch[1], scratch[4]);
    C_SUB(scratch[10], scratch[1], scratch[4]);
    C_ADD(scratch[8], scratch[2], scratch[3]);
    C_SUB(scratch[9], scratch[2], scratch[3]);

    Fout0->re += scratch[7].re + scratch[8].re;
    Fout0->im += scratch[7].im + scratch[8].im;

    scratch[5].re = scratch[0].re + S_MUL(scratch[7].re, ya.re) + S_MUL(scratch[8].re, yb.re);
    scratch[5].im = scratch[0].im + S_MUL(scratch[7].im, ya.re) + S_MUL(scratch[8].im, yb.re);

    scratch[6].re = S_MUL(scratch[10].im, ya.im) + S_MUL(scratch[9].im, yb.im);
    scratch[6].im = -S_MUL(scratch[10].re, ya.im) - S_MUL(scratch[9].re, yb.im);

    C_SUB(*Fout1, scratch[5], scratch[6]);
    C_ADD(*Fout4, scratch[5], scratch[6]);

    scratch[11].re = scratch[0].re + S_MUL(scratch[7].re, yb.re) + S_MUL(scratch[8].re, ya.re);
    scratch[11].im = scratch[0].im + S_MUL(scratch[7].im, yb.re) + S_MUL(scratch[8].im, ya.re);
    scratch[12].re = -S_MUL(scratch[10].im, yb.im) + S_MUL(scratch[9].im, ya.im);
    scratch[12].im = S_MUL(scratch[10].re, yb.im) - S_MUL(scratch[9].re, ya.im);

    C_ADD(*Fout2, scratch[11], scratch[12]);
    C_SUB(*Fout3, scratch[11], scratch[12]);

    ++Fout0;
    ++Fout1;
    ++Fout2;
    ++Fout3;
    ++Fout4;
  }
}

/* perform the butterfly for one stage of a mixed radix FFT
   scratch must have space for p elements */
template <typename CPX>
static void kf_bfly_generic(CPX *Fout, const size_t fstride, kiss_fft_cfg st, int m, int p,
                            CPX *scratch)
{
  int u, k, q1, q;
  const FFT_DATA *twiddles = st->twiddles;
  CPX t;
  int Norig = st->nfft;

  for (u = 0; u < m; ++u) {
    k = u;
    for (q1 = 0; q1 < p; ++q1) {
      scratch[q1] = Fout[k];
      k += m;
    }

    k = u;
    for (q1 = 0; q1 < p; ++q1) {
      int twidx = 0;
      Fout[k] = scratch[0];
      for (q = 1; q < p; ++q) {
        twidx += fstride * k;
        if (twidx >= Norig) twidx -= Norig;
        C_MUL(t, scratch[q], twiddles[twidx]);
        C_ADDTO(Fout[k], t);
      }
      k += m;
    }
  }
}

template <typename CPX>
static void kf_work(CPX *Fout, const CPX *f, const size_t fstride, int in_stride,
                    const int *factors, kiss_fft_cfg st, CPX *scratch)
{
  CPX *Fout_beg = Fout;
  const int p = *factors++; /* the radix  */
  const int m = *factors++; /* stage's fft length/p */
  const CPX *Fout_end = Fout + p * m;

  if (m == 1) {
    do {
      *Fout = *f;
      f += fstride * in_stride;
    } while (++Fout != Fout_end);
  } else {
    do {
      /* recursive call:
               DFT of size m*p performed by doing
               p instances of smaller DFTs of size m,
               each one takes a decimated version of the input */
      kf_work(Fout, f, fstride * p, in_stride, factors, st, scratch);
      f += fstride * in_stride;
    } while ((Fout += m) != Fout_end);
  }

  Fout = Fout_beg;

  /* recombine the p smaller DFTs */
  switch (p) {
    case 2:
      kf_bfly2(Fout, fstride, st, m);
      break;
    case 3:
      kf_bfly3(Fout, fstride, st, m);
      break;
    case 4:
      kf_bfly4(Fout, fstride, st, m);
      break;
    case 5:
      kf_bfly5(Fout, fstride, st, m);
      break;
    default:
      kf_bfly_generic(Fout, fstride, st, m, p, scratch);
      break;
  }
}

/*  facbuf is populated by p1,m1,p2,m2, ...
    where
    p[i] * m[i] = m[i-1]
    m0 = n                  */
static void kf_factor(int n, int *facbuf)
{
  int p = 4, nf = 0;
  double floor_sqrt;
  floor_sqrt = floor(sqrt((double) n));

  /* factor out the remaining powers of 4, powers of 2,
       and then any other remaining primes */
  do {
    if (nf == MAXFACTORS) p = n; /* make certain that we don't run out of space */
    while (n % p) {
      switch (p) {
        case 4:
          p = 2;
          break;
        case 2:
          p = 3;
          break;
        default:
          p += 2;
          break;
      }
      if (p > floor_sqrt) p = n; /* no more factors, skip to end */
    }
    n /= p;
    *facbuf++ = p;
    *facbuf++ = n;
    ++nf;
  } while (n > 1);
}

/*
 * User-callable function to allocate all necessary storage space for the fft.
 *
 * The return value is a contiguous block of memory, allocated with malloc.  As such,
 * It can be freed with free(), rather than a kiss_fft-specific function.
 * Returns a null pointer for invalid sizes or when the allocation fails.
 */
static kiss_fft_cfg kiss_fft_alloc(int nfft, int inverse_fft, void *mem, size_t *lenmem)
{
  kiss_fft_cfg st = nullptr;

  // reject empty or negative sizes and sizes for which memneeded would overflow
  if ((nfft <= 0) ||
      ((size_t) nfft >= (SIZE_MAX - 2 * sizeof(struct kiss_fft_state)) / sizeof(FFT_DATA)))
    return nullptr;

  size_t memneeded =
      sizeof(struct kiss_fft_state) + sizeof(FFT_DATA) * (nfft - 1); /* twiddle factors */

  if (lenmem == nullptr) {
    st = (kiss_fft_cfg) KISS_FFT_MALLOC(memneeded);
  } else {
    if (mem != nullptr && *lenmem >= memneeded) st = (kiss_fft_cfg) mem;
    *lenmem = memneeded;
  }

  if (st) {
    int i;
    st->nfft = nfft;
    st->inverse = inverse_fft;

    for (i = 0; i < nfft; ++i) {
      const double phase = (st->inverse ? 2.0 * M_PI : -2.0 * M_PI) * i / nfft;
      kf_cexp(st->twiddles + i, phase);
    }

    kf_factor(nfft, st->factors);
  }
  return st;
}

/* transform nlanes <= KISS_FFT_LANES consecutive nfft-element 1d FFTs in place.
   each vector lane transforms a different 1d FFT, so the data is transposed
   into and out of buffers of nfft kiss_fft_vcpx elements.  for a full set of
   lanes this is done in blocks of KISS_FFT_LANES / 2 complex numbers, the rest
   is copied element by element and unused lanes are set to zero. */

#if defined(FFT_KISS_SIMD)
/* return a pointer into raw that is aligned to 64 bytes.  raw must have 63 bytes
   more space than needed */
static inline void *kiss_fft_align64(void *raw)
{
  return (void *) (((uintptr_t) raw + 63) & ~((uintptr_t) 63));
}

static void kiss_fft_lanes(kiss_fft_cfg st, FFT_DATA *data, int nlanes, kiss_fft_vcpx *vin,
                           kiss_fft_vcpx *vout, kiss_fft_vcpx *vscratch)
{
  constexpr int L = KISS_FFT_LANES;
  constexpr int H = L / 2;
  const int nfft = st->nfft;
  const int nblock = (nlanes == L) ? (nfft / H) * H : 0;

  auto *vecin = (kiss_fft_vec *) vin;
  for (int j = 0; j < nblock; j += H) {
    kiss_fft_vec rows[L];
    KISS_FFT_UNROLL
    for (int l = 0; l < L; ++l)
      memcpy(&rows[l], data + (size_t) l * nfft + j, sizeof(kiss_fft_vec));
    kiss_fft_transpose(rows);
    KISS_FFT_UNROLL
    for (int l = 0; l < L; ++l) vecin[2 * j + l] = rows[l];
  }

  if (nlanes < L) memset((void *) vin, 0, sizeof(kiss_fft_vcpx) * nfft);
  auto *in = (kiss_fft_scalar *) vin;
  for (int l = 0; l < nlanes; ++l) {
    const FFT_DATA *src = data + (size_t) l * nfft;
    for (int j = nblock; j < nfft; ++j) {
      in[(2 * j) * L + l] = src[j].re;
      in[(2 * j + 1) * L + l] = src[j].im;
    }
  }

  kf_work(vout, vin, 1, 1, st->factors, st, vscratch);

  const auto *vecout = (const kiss_fft_vec *) vout;
  for (int j = 0; j < nblock; j += H) {
    kiss_fft_vec rows[L];
    KISS_FFT_UNROLL
    for (int l = 0; l < L; ++l) rows[l] = vecout[2 * j + l];
    kiss_fft_transpose(rows);
    KISS_FFT_UNROLL
    for (int l = 0; l < L; ++l)
      memcpy(data + (size_t) l * nfft + j, &rows[l], sizeof(kiss_fft_vec));
  }

  const auto *out = (const kiss_fft_scalar *) vout;
  for (int l = 0; l < nlanes; ++l) {
    FFT_DATA *dst = data + (size_t) l * nfft;
    for (int j = nblock; j < nfft; ++j) {
      dst[j].re = out[(2 * j) * L + l];
      dst[j].im = out[(2 * j + 1) * L + l];
    }
  }
}
#endif

/* perform all 1d FFTs of length st->nfft that are stored contiguously in the
   first "total" elements of data in place.  the temporary buffers are allocated
   once per call (and per thread). */

static void kiss_fft_many(kiss_fft_cfg st, FFT_DATA *data, int total)
{
  const int nfft = st->nfft;
  const int nffts = total / nfft;
  if (nffts < 1) return;

#if defined(FFT_KISS_SIMD)
  const int nwork = (nffts + KISS_FFT_LANES - 1) / KISS_FFT_LANES;
  const size_t bufsize = 3 * sizeof(kiss_fft_vcpx) * nfft + 63;
#else
  const int nwork = nffts;
  const size_t bufsize = 2 * sizeof(FFT_DATA) * nfft;
#endif

#if defined(FFT_KISS_THREADS) && defined(_OPENMP)
#pragma omp parallel if (nwork > 1)
#endif
  {
    void *raw = KISS_FFT_MALLOC(bufsize);
#if defined(FFT_KISS_SIMD)
    auto *vin = (kiss_fft_vcpx *) kiss_fft_align64(raw);
    kiss_fft_vcpx *vout = vin + nfft;
    kiss_fft_vcpx *vscratch = vout + nfft;
#else
    auto *tmpbuf = (FFT_DATA *) raw;
    FFT_DATA *scratch = tmpbuf + nfft;
#endif

#if defined(FFT_KISS_THREADS) && defined(_OPENMP)
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < nwork; ++i) {
#if defined(FFT_KISS_SIMD)
      const int first = i * KISS_FFT_LANES;
      const int nlanes = (nffts - first < KISS_FFT_LANES) ? nffts - first : KISS_FFT_LANES;
      kiss_fft_lanes(st, data + (size_t) first * nfft, nlanes, vin, vout, vscratch);
#else
      FFT_DATA *fft = data + (size_t) i * nfft;
      kf_work(tmpbuf, fft, 1, 1, st->factors, st, scratch);
      memcpy(fft, tmpbuf, sizeof(FFT_DATA) * nfft);
#endif
    }
    KISS_FFT_FREE(raw);
  }
}

#endif
