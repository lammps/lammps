/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   Kernels and build of NeighClusterKokkos (see neigh_cluster_kokkos.h).
   Included from pair_compact_kokkos_impl.h.
------------------------------------------------------------------------- */

#ifndef LMP_NEIGH_CLUSTER_KOKKOS_IMPL_H
#define LMP_NEIGH_CLUSTER_KOKKOS_IMPL_H

#include "neigh_cluster_kokkos.h"
#include "pair_compact_kokkos.h"

#include "atom_kokkos.h"
#include "atom_masks.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "math_const.h"
#include "neigh_list_kokkos.h"
#include "neighbor.h"
#include "pair.h"
#include "utils.h"

#include <Kokkos_Sort.hpp>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <type_traits>
#include <vector>

namespace LAMMPS_NS {

/* ----------------------------------------------------------------------
   sort key of an atom: column (31 bits), ghost flag (1 bit), z (32 bits),
   so that each column holds its local atoms, then its ghost atoms, by z
------------------------------------------------------------------------- */

template <class DeviceType> struct NeighClusterKeyFunctor {
  typedef DeviceType device_type;
  typename ArrayTypes<DeviceType>::t_kkfloat_1d_3_lr_randomread x;
  Kokkos::View<uint64_t *, DeviceType> key;
  Kokkos::View<int *, DeviceType> perm, cntl, cntg;
  double glo[3], icw[2], izq;
  int ncx, ncy, nlocal;

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(const int i) const
  {
    int cx = static_cast<int>(Kokkos::floor((x(i, 0) - glo[0]) * icw[0]));
    int cy = static_cast<int>(Kokkos::floor((x(i, 1) - glo[1]) * icw[1]));
    cx = cx < 0 ? 0 : (cx >= ncx ? ncx - 1 : cx);
    cy = cy < 0 ? 0 : (cy >= ncy ? ncy - 1 : cy);
    double zf = (x(i, 2) - glo[2]) * izq;
    const double zmax = 4294967295.0;
    zf = zf < 0.0 ? 0.0 : (zf > zmax ? zmax : zf);
    const uint64_t col = static_cast<uint64_t>(cx + ncx * cy);
    const uint64_t ghost = (i >= nlocal) ? 1 : 0;
    key(i) = (col << 33) | (ghost << 32) | static_cast<uint64_t>(zf);
    perm(i) = i;
    if (ghost)
      Kokkos::atomic_inc(&cntg(col));
    else
      Kokkos::atomic_inc(&cntl(col));
  }
};

template <class DeviceType> struct NeighClusterSlotFunctor {
  typedef DeviceType device_type;
  Kokkos::View<uint64_t *, DeviceType> key;
  Kokkos::View<int *, DeviceType> perm, first, cntl, slotl, slotg, atom;
  int nslot_local;

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(const int p) const
  {
    const int col = static_cast<int>(key(p) >> 33);
    const int r = p - first(col);
    if ((key(p) >> 32) & 1)
      atom(nslot_local + slotg(col) + r - cntl(col)) = perm(p);
    else
      atom(slotl(col) + r) = perm(p);
  }
};

template <class DeviceType> struct NeighClusterGatherFunctor {
  typedef DeviceType device_type;
  typename ArrayTypes<DeviceType>::t_kkfloat_1d_3_lr_randomread x;
  typename ArrayTypes<DeviceType>::t_kkfloat_1d_randomread q;
  typename ArrayTypes<DeviceType>::t_int_1d_randomread type;
  Kokkos::View<int *, DeviceType> atom;
  Kokkos::View<PairCompactXQ *, DeviceType> xq;
  Kokkos::View<unsigned char *, DeviceType> type8;
  int qflag;

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(const int s) const
  {
    const int a = atom(s);
    PairCompactXQ r;
    if (a >= 0) {
      r.x = x(a, 0);
      r.y = x(a, 1);
      r.z = x(a, 2);
      r.q = qflag ? q(a) : static_cast<KK_FLOAT>(0.0);
      type8(s) = static_cast<unsigned char>(type(a));
    } else {
      r.x = r.y = r.z = r.q = static_cast<KK_FLOAT>(0.0);
      type8(s) = 1;
    }
    xq(s) = r;
  }
};

template <class DeviceType> struct NeighClusterBoxFunctor {
  typedef DeviceType device_type;
  Kokkos::View<int *, DeviceType> atom;
  Kokkos::View<PairCompactXQ *, DeviceType> xq;
  Kokkos::View<NeighClusterBox *, DeviceType> jbb;

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(const int jc) const
  {
    constexpr int CJ = NeighClusterKokkos<DeviceType>::CJ;
    NeighClusterBox b;
    for (int d = 0; d < 3; d++) {
      b.lo[d] = 1.0e30f;
      b.hi[d] = -1.0e30f;
    }
    for (int k = 0; k < CJ; k++) {
      const int s = jc * CJ + k;
      if (atom(s) < 0) continue;
      const PairCompactXQ r = xq(s);
      const float c[3] = {static_cast<float>(r.x), static_cast<float>(r.y),
                          static_cast<float>(r.z)};
      for (int d = 0; d < 3; d++) {
        b.lo[d] = c[d] < b.lo[d] ? c[d] : b.lo[d];
        b.hi[d] = c[d] > b.hi[d] ? c[d] : b.hi[d];
      }
    }
    jbb(jc) = b;
  }
};

// squared distance between box a and box b shifted by (sx,sy,sz)
KOKKOS_INLINE_FUNCTION
float neigh_cluster_bbdist2(const NeighClusterBox &a, const NeighClusterBox &b, const float sx,
                            const float sy, const float sz)
{
  const float sh[3] = {sx, sy, sz};
  float d2 = 0.0f;
  for (int d = 0; d < 3; d++) {
    float g = (b.lo[d] + sh[d]) - a.hi[d];
    const float g2 = a.lo[d] - (b.hi[d] + sh[d]);
    g = g > g2 ? g : g2;
    if (g > 0.0f) d2 += g * g;
  }
  return d2;
}

// shift vector of a periodic shift index 0..26
KOKKOS_INLINE_FUNCTION
void neigh_cluster_shift(const int shift, const float *prd, float &sx, float &sy, float &sz)
{
  sx = static_cast<float>(shift % 3 - 1) * prd[0];
  sy = static_cast<float>((shift / 3) % 3 - 1) * prd[1];
  sz = static_cast<float>(shift / 9 - 1) * prd[2];
}

/* ----------------------------------------------------------------------
   tile search, one warp per i-cluster: the 32 lanes take 32 j-clusters of
   a column at a time, test their bounding boxes, then all CI x CJ slot
   pairs at rlist.  SHIFT: shift mode (periodic columns, no ghost slots).
------------------------------------------------------------------------- */

template <class DeviceType, bool SHIFT> struct NeighClusterSearchFunctor {
  typedef DeviceType device_type;
  typedef Kokkos::TeamPolicy<DeviceType, Kokkos::IndexType<int>> policy_type;
  typedef typename policy_type::member_type member_type;
  typedef ArrayTypes<DeviceType> AT;
  static constexpr int CI = NeighClusterKokkos<DeviceType>::CI;
  static constexpr int CJ = NeighClusterKokkos<DeviceType>::CJ;

  Kokkos::View<int *, DeviceType> atom, slotl, slotg, icol, nout, ctl;
  Kokkos::View<PairCompactXQ *, DeviceType> xq;
  Kokkos::View<NeighClusterBox *, DeviceType> jbb;
  Kokkos::View<NeighClusterTile **, Kokkos::LayoutRight, DeviceType> out;
  Kokkos::View<unsigned int *[2], Kokkos::LayoutRight, DeviceType> sc;
  typename AT::t_tagint_1d_randomread tag;
  typename AT::t_tagint_2d_randomread special;
  typename AT::t_int_2d_randomread nspecial;
  double glo[3], cw[2];
  float prd[3];
  float rlist2;
  int ncx, ncy, nx, ny, maxout, maxsc, nslot_local, specialflag;

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  static int shmem_bytes() { return CI * (3 * sizeof(KK_FLOAT) + sizeof(int) + 2 * sizeof(tagint)) + 64; }

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(const member_type &team) const
  {
#if defined(__CUDA_ARCH__)
    char *sh = static_cast<char *>(team.team_shmem().get_shmem(shmem_bytes()));
    tagint *s_lo = reinterpret_cast<tagint *>(sh);
    tagint *s_hi = s_lo + CI;
    KK_FLOAT *s_x = reinterpret_cast<KK_FLOAT *>(s_hi + CI);    // [3][CI]
    int *s_ai = reinterpret_cast<int *>(s_x + 3 * CI);           // atom index, -1 = padding
    const int lane = threadIdx.x;
    const unsigned FULLMASK = 0xffffffffu;
    const unsigned lanelt = (1u << lane) - 1u;
    const int ci = team.league_rank();

    if (lane < CI) {
      const int s = ci * CI + lane;
      const int a = atom(s);
      const PairCompactXQ r = xq(s);
      s_x[lane] = r.x;
      s_x[CI + lane] = r.y;
      s_x[2 * CI + lane] = r.z;
      s_ai[lane] = a;
      tagint lo = MAXTAGINT, hi = 0;
      if ((a >= 0) && specialflag) {
        const int n3 = nspecial(a, 2);
        for (int k = 0; k < n3; k++) {
          const tagint t = special(a, k);
          lo = t < lo ? t : lo;
          hi = t > hi ? t : hi;
        }
      }
      s_lo[lane] = lo;
      s_hi[lane] = hi;
    }
    __syncwarp();

    NeighClusterBox ib;
    {
      const NeighClusterBox b0 = jbb(2 * ci), b1 = jbb(2 * ci + 1);
      for (int d = 0; d < 3; d++) {
        ib.lo[d] = b0.lo[d] < b1.lo[d] ? b0.lo[d] : b1.lo[d];
        ib.hi[d] = b0.hi[d] > b1.hi[d] ? b0.hi[d] : b1.hi[d];
      }
    }
    const int c0 = icol(ci);
    const int cx0 = c0 % ncx, cy0 = c0 / ncx;
    int cnt = 0;    // warp-uniform

    for (int dy = -ny; dy <= ny; dy++) {
      int cy = cy0 + dy, sy = 0;
      if (SHIFT) {
        if (cy < 0) {
          cy += ncy;
          sy = -1;
        } else if (cy >= ncy) {
          cy -= ncy;
          sy = 1;
        }
      } else if ((cy < 0) || (cy >= ncy)) {
        continue;
      }
      const float shy = static_cast<float>(sy) * prd[1];
      // gap in y between the i box and the column (edge columns of the
      // ghost grid are open: they also hold atoms clamped into them)
      float gy = 0.0f;
      {
        const float ylo = static_cast<float>(glo[1] + cy * cw[1]) + shy;
        const float yhi = ylo + static_cast<float>(cw[1]);
        float g1 = ylo - ib.hi[1], g2 = ib.lo[1] - yhi;
        if (!SHIFT && (cy == 0)) g1 = 0.0f;
        if (!SHIFT && (cy == ncy - 1)) g2 = 0.0f;
        gy = g1 > g2 ? g1 : g2;
        gy = gy > 0.0f ? gy : 0.0f;
      }
      if (gy * gy >= rlist2) continue;
      for (int dx = -nx; dx <= nx; dx++) {
        int cx = cx0 + dx, sx = 0;
        if (SHIFT) {
          if (cx < 0) {
            cx += ncx;
            sx = -1;
          } else if (cx >= ncx) {
            cx -= ncx;
            sx = 1;
          }
        } else if ((cx < 0) || (cx >= ncx)) {
          continue;
        }
        const float shx = static_cast<float>(sx) * prd[0];
        float gx = 0.0f;
        {
          const float xlo = static_cast<float>(glo[0] + cx * cw[0]) + shx;
          const float xhi = xlo + static_cast<float>(cw[0]);
          float g1 = xlo - ib.hi[0], g2 = ib.lo[0] - xhi;
          if (!SHIFT && (cx == 0)) g1 = 0.0f;
          if (!SHIFT && (cx == ncx - 1)) g2 = 0.0f;
          gx = g1 > g2 ? g1 : g2;
          gx = gx > 0.0f ? gx : 0.0f;
        }
        if (gx * gx + gy * gy >= rlist2) continue;
        const int col = cx + ncx * cy;

        // the local j-clusters of the column, then (ghost mode) its ghost j-clusters
        for (int part = 0; part < (SHIFT ? 1 : 2); part++) {
          const bool jghost = (part == 1);
          const int jc0 = jghost ? (nslot_local + slotg(col)) / CJ : slotl(col) / CJ;
          const int jc1 = jghost ? (nslot_local + slotg(col + 1)) / CJ : slotl(col + 1) / CJ;
          for (int jb = jc0; jb < jc1; jb += 32) {
            const int jc = jb + lane;
            for (int sz = (SHIFT ? -1 : 0); sz <= (SHIFT ? 1 : 0); sz++) {
              const float shz = static_cast<float>(sz) * prd[2];
              const int shift = (sx + 1) + 3 * (sy + 1) + 9 * (sz + 1);
              unsigned int mask = 0;
              if (jc < jc1) {
                const int own = jc >> 1;    // i-cluster of a local j-cluster
                const bool keep = jghost || (shift > 13) || ((shift == 13) && (own >= ci));
                if (keep && (neigh_cluster_bbdist2(ib, jbb(jc), shx, shy, shz) < rlist2)) {
                  for (int kj = 0; kj < CJ; kj++) {
                    const int js = jc * CJ + kj;
                    if (atom(js) < 0) continue;
                    const PairCompactXQ r = xq(js);
                    const float xj = static_cast<float>(r.x) + shx;
                    const float yj = static_cast<float>(r.y) + shy;
                    const float zj = static_cast<float>(r.z) + shz;
                    for (int ki = 0; ki < CI; ki++) {
                      if (s_ai[ki] < 0) continue;
                      if (jghost) {
                        // the half/bin/newton rule for a ghost j, on the stored coordinates
                        const KK_FLOAT xi = s_x[ki], yi = s_x[CI + ki], zi = s_x[2 * CI + ki];
                        if (r.z < zi) continue;
                        if (r.z == zi) {
                          if (r.y < yi) continue;
                          if ((r.y == yi) && (r.x < xi)) continue;
                        }
                      } else if ((shift == 13) && (own == ci) && (ci * CI + ki >= js)) {
                        continue;
                      }
                      const float ddx = static_cast<float>(s_x[ki]) - xj;
                      const float ddy = static_cast<float>(s_x[CI + ki]) - yj;
                      const float ddz = static_cast<float>(s_x[2 * CI + ki]) - zj;
                      if (ddx * ddx + ddy * ddy + ddz * ddz < rlist2) mask |= 1u << (kj * CI + ki);
                    }
                  }
                }
              }
              // special codes of the slot pairs of this tile, after a check
              // of the tag window of each i atom
              int sidx = -1;
              if (mask && specialflag) {
                unsigned int w0 = 0, w1 = 0;
                for (int kj = 0; kj < CJ; kj++) {
                  if (!((mask >> (kj * CI)) & 0xffu)) continue;
                  const tagint tj = tag(atom(jc * CJ + kj));
                  for (int ki = 0; ki < CI; ki++) {
                    const int b = kj * CI + ki;
                    if (!((mask >> b) & 1u)) continue;
                    if ((tj < s_lo[ki]) || (tj > s_hi[ki])) continue;
                    const int ia = s_ai[ki];
                    const int n1 = nspecial(ia, 0), n2 = nspecial(ia, 1), n3 = nspecial(ia, 2);
                    int code = 0;
                    for (int k = 0; k < n3; k++)
                      if (special(ia, k) == tj) {
                        code = (k < n1) ? 1 : ((k < n2) ? 2 : 3);
                        break;
                      }
                    if (code) {
                      if (b < 16)
                        w0 |= static_cast<unsigned int>(code) << (2 * b);
                      else
                        w1 |= static_cast<unsigned int>(code) << (2 * (b - 16));
                    }
                  }
                }
                if (w0 | w1) {
                  sidx = Kokkos::atomic_fetch_add(&ctl(2), 1);
                  if (sidx < maxsc) {
                    sc(sidx, 0) = w0;
                    sc(sidx, 1) = w1;
                  } else {
                    ctl(3) = 1;
                    sidx = -1;
                  }
                }
              }
              const unsigned bal = __ballot_sync(FULLMASK, mask != 0u);
              if (mask) {
                const int idx = cnt + __popc(bal & lanelt);
                if (idx < maxout) {
                  NeighClusterTile t;
                  t.cj = jc;
                  t.mask = mask;
                  t.sidx = sidx;
                  t.shift = shift;
                  out(ci, idx) = t;
                }
              }
              cnt += __popc(bal);
            }
          }
        }
      }
    }
    if (lane == 0) {
      nout(ci) = cnt < maxout ? cnt : maxout;
      if (cnt > maxout) Kokkos::atomic_max(&ctl(0), cnt);
    }
#else
    (void) team;
    Kokkos::abort("The cluster-pair neighbor list requires the KOKKOS CUDA backend");
#endif
  }
};

/* ----------------------------------------------------------------------
   per step: did any atom move more than delta/2 since the last prune?
------------------------------------------------------------------------- */

template <class DeviceType> struct NeighClusterDispFunctor {
  typedef DeviceType device_type;
  Kokkos::View<int *, DeviceType> atom, ctl;
  Kokkos::View<PairCompactXQ *, DeviceType> xq;
  Kokkos::View<float *[4], Kokkos::LayoutRight, DeviceType> xp;
  float half2;

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(const int s) const
  {
    if (atom(s) < 0) return;
    const PairCompactXQ r = xq(s);
    const float dx = static_cast<float>(r.x) - xp(s, 0);
    const float dy = static_cast<float>(r.y) - xp(s, 1);
    const float dz = static_cast<float>(r.z) - xp(s, 2);
    if (dx * dx + dy * dy + dz * dz > half2) ctl(4) = 1;    // all writers store 1
  }
};

/* ----------------------------------------------------------------------
   prune, one warp per i-cluster: lane = kj*CI + ki tests its slot pair of
   each tile of the outer list against rin, and the tiles with any pair
   left go to the inner list.  Exits at once unless the flag is set.  Also
   stores the slot positions of this prune.
------------------------------------------------------------------------- */

template <class DeviceType> struct NeighClusterPruneFunctor {
  typedef DeviceType device_type;
  typedef Kokkos::TeamPolicy<DeviceType, Kokkos::IndexType<int>> policy_type;
  typedef typename policy_type::member_type member_type;
  static constexpr int CI = NeighClusterKokkos<DeviceType>::CI;
  static constexpr int CJ = NeighClusterKokkos<DeviceType>::CJ;
  static constexpr int WARPS_PER_TEAM = 4;

  struct alignas(16) Header {
    int cj;
    unsigned int mask;
    float sx, sy, sz;
    int pad[3];
  };

  Kokkos::View<int *, DeviceType> nout, nin, ctl, atom;
  Kokkos::View<PairCompactXQ *, DeviceType> xq;
  Kokkos::View<float *[4], Kokkos::LayoutRight, DeviceType> xp;
  Kokkos::View<NeighClusterTile **, Kokkos::LayoutRight, DeviceType> out, in;
  float rin2;
  float prd[3];
  int nicl, nslot_local, nslot;

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  static int shmem_bytes() { return WARPS_PER_TEAM * 32 * (int) sizeof(Header); }

  // NOLINTNEXTLINE
  KOKKOS_INLINE_FUNCTION
  void operator()(const member_type &team) const
  {
#if defined(__CUDA_ARCH__)
    if (!ctl(4)) return;    // launch-uniform
    const int w = team.team_rank();
    const int ci = team.league_rank() * WARPS_PER_TEAM + w;
    const int lane = threadIdx.x;
    // the ghost slots belong to no i-cluster: the warps of the first teams
    // store their positions
    {
      const int nghost = nslot - nslot_local;
      const int stride = team.league_size() * WARPS_PER_TEAM * 32;
      for (int g = (team.league_rank() * WARPS_PER_TEAM + w) * 32 + lane; g < nghost; g += stride) {
        const PairCompactXQ r = xq(nslot_local + g);
        xp(nslot_local + g, 0) = r.x;
        xp(nslot_local + g, 1) = r.y;
        xp(nslot_local + g, 2) = r.z;
      }
    }
    if (ci >= nicl) return;    // warp-uniform
    Header *hdr = static_cast<Header *>(team.team_shmem().get_shmem(shmem_bytes())) + w * 32;
    const unsigned FULLMASK = 0xffffffffu;
    const unsigned lanelt = (1u << lane) - 1u;
    const int ki = lane % CI, kj = lane / CI;
    const PairCompactXQ i4 = xq(ci * CI + ki);
    const float xi = i4.x, yi = i4.y, zi = i4.z;
    const int n = nout(ci);
    int cnt = 0;    // warp-uniform
    for (int t0 = 0; t0 < n; t0 += 32) {
      const int nt = (n - t0 < 32) ? (n - t0) : 32;
      NeighClusterTile mine = {0, 0u, -1, 13};
      __syncwarp();
      if (lane < nt) {
        mine = out(ci, t0 + lane);
        Header h;
        h.cj = mine.cj;
        h.mask = mine.mask;
        neigh_cluster_shift(mine.shift, prd, h.sx, h.sy, h.sz);
        hdr[lane] = h;
      }
      __syncwarp();
      unsigned int newmask = 0u;    // lane s keeps the result of tile s
      for (int s = 0; s < nt; s++) {
        const Header h = hdr[s];
        const PairCompactXQ j4 = xq(h.cj * CJ + kj);
        const float dx = xi - (static_cast<float>(j4.x) + h.sx);
        const float dy = yi - (static_cast<float>(j4.y) + h.sy);
        const float dz = zi - (static_cast<float>(j4.z) + h.sz);
        const bool keep = ((h.mask >> lane) & 1u) && (dx * dx + dy * dy + dz * dz < rin2);
        const unsigned b = __ballot_sync(FULLMASK, keep);
        if (lane == s) newmask = b;
      }
      const unsigned kept = __ballot_sync(FULLMASK, newmask != 0u);
      if (newmask) {
        NeighClusterTile t = mine;
        t.mask = newmask;
        in(ci, cnt + __popc(kept & lanelt)) = t;
      }
      cnt += __popc(kept);
    }
    if (lane == 0) nin(ci) = cnt;
    if (lane < CI) {
      xp(ci * CI + lane, 0) = xi;
      xp(ci * CI + lane, 1) = yi;
      xp(ci * CI + lane, 2) = zi;
    }
#else
    (void) team;
    Kokkos::abort("The cluster-pair neighbor list requires the KOKKOS CUDA backend");
#endif
  }
};

/* ---------------------------------------------------------------------- */

template <class DeviceType> bool NeighClusterKokkos<DeviceType>::current(LAMMPS *lmp) const
{
  return built_ncalls == lmp->neighbor->ncalls;
}

/* ---------------------------------------------------------------------- */

template <class DeviceType>
void NeighClusterKokkos<DeviceType>::gather(LAMMPS *lmp,
                                            const typename DeviceType::execution_space &space)
{
  // the box may change between reneighborings (e.g. fix npt): the periodic
  // shifts use the current box lengths
  for (int d = 0; d < 3; d++) prd[d] = static_cast<float>(lmp->domain->prd[d]);
  AtomKokkos *atomKK = lmp->atomKK;
  NeighClusterGatherFunctor<DeviceType> fg;
  fg.x = atomKK->k_x.template view<DeviceType>();
  fg.q = atomKK->k_q.template view<DeviceType>();
  fg.type = atomKK->k_type.template view<DeviceType>();
  fg.atom = d_atom;
  fg.xq = d_xq;
  fg.type8 = d_type8;
  fg.qflag = atomKK->q_flag;
  Kokkos::parallel_for("NeighClusterKokkos::gather",
                       Kokkos::RangePolicy<DeviceType>(space, 0, nslot), fg);
}

/* ---------------------------------------------------------------------- */

template <class DeviceType> void NeighClusterKokkos<DeviceType>::build(LAMMPS *lmp, double rlist)
{
  using exec = typename DeviceType::execution_space;
  AtomKokkos *atomKK = lmp->atomKK;
  Domain *domain = lmp->domain;
  const int nlocal = atomKK->nlocal;
  const int nall = nlocal + atomKK->nghost;

  atomKK->sync(ExecutionSpaceFromDevice<DeviceType>::space,
               X_MASK | TYPE_MASK | TAG_MASK | (atomKK->q_flag ? Q_MASK : 0) |
                   (atomKK->molecular ? SPECIAL_MASK : 0));

  // ---- column grid with ~cubic i-clusters of CI atoms: over the box in shift
  // mode, over the sub-domain and its ghost region otherwise
  double vol = 1.0, lo[3], ext[3];
  for (int d = 0; d < 3; d++) {
    lo[d] = domain->sublo[d];
    ext[d] = domain->subhi[d] - domain->sublo[d];
    vol *= ext[d];
  }
  const double w = (nlocal > 0) ? cbrt(CI * vol / nlocal) : rlist;

  bool shift_ok = (lmp->comm->nprocs == 1) && !domain->triclinic && domain->xperiodic &&
      domain->yperiodic && domain->zperiodic;
  if (shift_ok) {
    const int sncx = MAX(1, static_cast<int>(domain->prd[0] / w));
    const int sncy = MAX(1, static_cast<int>(domain->prd[1] / w));
    const int snx = static_cast<int>(ceil(rlist / (domain->prd[0] / sncx))) + 1;
    const int sny = static_cast<int>(ceil(rlist / (domain->prd[1] / sncy))) + 1;
    // each column and shift is visited at most once
    shift_ok = (2 * snx + 1 <= sncx) && (2 * sny + 1 <= sncy) &&
        (domain->prd[2] >= 2.0 * rlist + 2.0 * w);
  }
  // TEMPORARY: LMP_CLUSTER_GHOST=1 forces ghost mode, to test it on one rank
  static const bool force_ghost = std::getenv("LMP_CLUSTER_GHOST") != nullptr;
  shift_mode = shift_ok && !force_ghost;

  for (int d = 0; d < 3; d++) {
    if (shift_mode) {
      glo[d] = domain->boxlo[d];
      gext[d] = domain->prd[d];
    } else {
      glo[d] = lo[d] - lmp->comm->cutghost[d];
      gext[d] = ext[d] + 2.0 * lmp->comm->cutghost[d];
    }
    prd[d] = static_cast<float>(domain->prd[d]);
  }
  ncx = MAX(1, static_cast<int>(gext[0] / w));
  ncy = MAX(1, static_cast<int>(gext[1] / w));
  if ((double) ncx * ncy >= 2147483647.0)
    lmp->error->one(FLERR, "Too many grid columns for the cluster-pair neighbor list");
  ncol = ncx * ncy;
  colw[0] = gext[0] / ncx;
  colw[1] = gext[1] / ncy;
  const int nx = static_cast<int>(ceil(rlist / colw[0])) + 1;
  const int ny = static_cast<int>(ceil(rlist / colw[1])) + 1;

  auto d_x = atomKK->k_x.template view<DeviceType>();
  auto d_q = atomKK->k_q.template view<DeviceType>();
  auto d_type = atomKK->k_type.template view<DeviceType>();

  // ---- sort the binned atoms by (column, ghost, z)
  const int nbin = shift_mode ? nlocal : nall;
  if ((int) d_key.extent(0) < nbin) {
    const int cap = nbin + nbin / 10 + 64;
    d_key = Kokkos::View<uint64_t *, DeviceType>();
    d_key = Kokkos::View<uint64_t *, DeviceType>(
        Kokkos::view_alloc("neigh:cluster_key", Kokkos::WithoutInitializing), cap);
    d_perm = Kokkos::View<int *, DeviceType>(
        Kokkos::view_alloc("neigh:cluster_perm", Kokkos::WithoutInitializing), cap);
  }
  if ((int) d_cntl.extent(0) < ncol + 1) {
    d_cntl = Kokkos::View<int *, DeviceType>("neigh:cluster_cntl", ncol + 1);
    d_cntg = Kokkos::View<int *, DeviceType>("neigh:cluster_cntg", ncol + 1);
    d_first = Kokkos::View<int *, DeviceType>("neigh:cluster_first", ncol + 1);
    d_slotl = Kokkos::View<int *, DeviceType>("neigh:cluster_slotl", ncol + 1);
    d_slotg = Kokkos::View<int *, DeviceType>("neigh:cluster_slotg", ncol + 1);
  } else {
    Kokkos::deep_copy(d_cntl, 0);
    Kokkos::deep_copy(d_cntg, 0);
  }
  {
    NeighClusterKeyFunctor<DeviceType> fk;
    fk.x = d_x;
    fk.key = d_key;
    fk.perm = d_perm;
    fk.cntl = d_cntl;
    fk.cntg = d_cntg;
    for (int d = 0; d < 3; d++) fk.glo[d] = glo[d];
    fk.icw[0] = 1.0 / colw[0];
    fk.icw[1] = 1.0 / colw[1];
    fk.izq = 4294967296.0 / gext[2];
    fk.ncx = ncx;
    fk.ncy = ncy;
    fk.nlocal = nlocal;
    Kokkos::parallel_for("NeighClusterKokkos::key", Kokkos::RangePolicy<DeviceType>(0, nbin), fk);
  }
  if (nbin > 0) {
    auto key = Kokkos::subview(d_key, std::make_pair(0, nbin));
    auto perm = Kokkos::subview(d_perm, std::make_pair(0, nbin));
    Kokkos::Experimental::sort_by_key(exec{}, key, perm);
  }
  int ntot[2] = {0, 0};
  {
    auto cntl = d_cntl;
    auto cntg = d_cntg;
    auto first = d_first;
    auto slotl = d_slotl;
    auto slotg = d_slotg;
    const int nc = ncol;
    int tl = 0, tg = 0;
    Kokkos::parallel_scan(
        "NeighClusterKokkos::scan_local", Kokkos::RangePolicy<DeviceType>(0, nc + 1),
        KOKKOS_LAMBDA(const int c, int &upd, const bool final) {
          if (final) slotl(c) = upd;
          if (c < nc) upd += ((cntl(c) + CI - 1) / CI) * CI;
        },
        tl);
    Kokkos::parallel_scan(
        "NeighClusterKokkos::scan_ghost", Kokkos::RangePolicy<DeviceType>(0, nc + 1),
        KOKKOS_LAMBDA(const int c, int &upd, const bool final) {
          if (final) slotg(c) = upd;
          if (c < nc) upd += ((cntg(c) + CJ - 1) / CJ) * CJ;
        },
        tg);
    Kokkos::parallel_scan(
        "NeighClusterKokkos::scan_first", Kokkos::RangePolicy<DeviceType>(0, nc + 1),
        KOKKOS_LAMBDA(const int c, int &upd, const bool final) {
          if (final) first(c) = upd;
          if (c < nc) upd += cntl(c) + cntg(c);
        });
    ntot[0] = tl;
    ntot[1] = tg;
  }
  nslot_local = ntot[0];
  nslot = nslot_local + ntot[1];
  nicl = nslot_local / CI;
  const int njcl = nslot / CJ;

  if ((int) d_atom.extent(0) < nslot) {
    const int cap = nslot + nslot / 10 + 64;
    d_atom = Kokkos::View<int *, DeviceType>();
    d_xq = Kokkos::View<PairCompactXQ *, DeviceType>();
    d_atom = Kokkos::View<int *, DeviceType>(
        Kokkos::view_alloc("neigh:cluster_atom", Kokkos::WithoutInitializing), cap);
    d_xq = Kokkos::View<PairCompactXQ *, DeviceType>(
        Kokkos::view_alloc("neigh:cluster_xq", Kokkos::WithoutInitializing), cap);
    d_type8 = Kokkos::View<unsigned char *, DeviceType>(
        Kokkos::view_alloc("neigh:cluster_type8", Kokkos::WithoutInitializing), cap);
    d_fcl = decltype(d_fcl)();
    d_fcl = decltype(d_fcl)("neigh:cluster_f", cap);
    d_jbb = Kokkos::View<NeighClusterBox *, DeviceType>(
        Kokkos::view_alloc("neigh:cluster_jbb", Kokkos::WithoutInitializing), cap / CJ + 2);
    d_icol = Kokkos::View<int *, DeviceType>(
        Kokkos::view_alloc("neigh:cluster_icol", Kokkos::WithoutInitializing), cap / CI + 1);
    d_nout = Kokkos::View<int *, DeviceType>("neigh:cluster_nout", cap / CI + 1);
    d_nin = Kokkos::View<int *, DeviceType>("neigh:cluster_nin", cap / CI + 1);
    d_xp = decltype(d_xp)();
    d_xp = decltype(d_xp)(Kokkos::view_alloc("neigh:cluster_xp", Kokkos::WithoutInitializing), cap);
    d_out = decltype(d_out)();
    d_in = decltype(d_in)();
  }
  if (d_ctl.extent(0) == 0) d_ctl = Kokkos::View<int *, DeviceType>("neigh:cluster_ctl", 8);
  Kokkos::deep_copy(Kokkos::subview(d_atom, std::make_pair(0, nslot)), -1);
  {
    NeighClusterSlotFunctor<DeviceType> fs;
    fs.key = d_key;
    fs.perm = d_perm;
    fs.first = d_first;
    fs.cntl = d_cntl;
    fs.slotl = d_slotl;
    fs.slotg = d_slotg;
    fs.atom = d_atom;
    fs.nslot_local = nslot_local;
    Kokkos::parallel_for("NeighClusterKokkos::slot", Kokkos::RangePolicy<DeviceType>(0, nbin), fs);
    auto slotl = d_slotl;
    auto icol = d_icol;
    Kokkos::parallel_for(
        "NeighClusterKokkos::icol", Kokkos::RangePolicy<DeviceType>(0, ncol),
        KOKKOS_LAMBDA(const int c) {
          for (int ic = slotl(c) / CI; ic < slotl(c + 1) / CI; ic++) icol(ic) = c;
        });
  }
  {
    NeighClusterGatherFunctor<DeviceType> fg;
    fg.x = d_x;
    fg.q = d_q;
    fg.type = d_type;
    fg.atom = d_atom;
    fg.xq = d_xq;
    fg.type8 = d_type8;
    fg.qflag = atomKK->q_flag;
    Kokkos::parallel_for("NeighClusterKokkos::gather", Kokkos::RangePolicy<DeviceType>(0, nslot),
                         fg);
    NeighClusterBoxFunctor<DeviceType> fb;
    fb.atom = d_atom;
    fb.xq = d_xq;
    fb.jbb = d_jbb;
    Kokkos::parallel_for("NeighClusterKokkos::bbox", Kokkos::RangePolicy<DeviceType>(0, njcl), fb);
  }

  // ---- tile search, with capacities adjusted from one readback per try
  const double density = (vol > 0.0) ? nlocal / vol : 0.0;
  if (maxout == 0) {
    const double pairs = CI * 0.5 * density * 4.0 / 3.0 * MathConst::MY_PI * rlist * rlist * rlist;
    maxout = static_cast<int>(pairs / (32.0 * 0.25)) + 64;
  }
  const int specialflag = (atomKK->molecular && (atomKK->maxspecial > 0)) ? 1 : 0;
  if (maxsc == 0) maxsc = specialflag ? 16 * nicl + 1024 : 1;
  if ((int) d_sc.extent(0) < maxsc)
    d_sc = Kokkos::View<unsigned int *[2], Kokkos::LayoutRight, DeviceType>("neigh:cluster_sc",
                                                                             maxsc);

  auto h_ctl = Kokkos::create_mirror_view(d_ctl);
  for (int attempt = 0;; attempt++) {
    if (((int) d_out.extent(0) < nicl) || ((int) d_out.extent(1) < maxout)) {
      d_out = decltype(d_out)();
      d_in = decltype(d_in)();
      d_out = Kokkos::View<NeighClusterTile **, Kokkos::LayoutRight, DeviceType>(
          Kokkos::view_alloc("neigh:cluster_out", Kokkos::WithoutInitializing),
          d_nout.extent(0), maxout);
      d_in = Kokkos::View<NeighClusterTile **, Kokkos::LayoutRight, DeviceType>(
          Kokkos::view_alloc("neigh:cluster_in", Kokkos::WithoutInitializing),
          d_nout.extent(0), maxout);
    }
    Kokkos::deep_copy(d_ctl, 0);
    auto launch = [&](auto fs) {
      fs.atom = d_atom;
      fs.slotl = d_slotl;
      fs.slotg = d_slotg;
      fs.icol = d_icol;
      fs.nout = d_nout;
      fs.ctl = d_ctl;
      fs.xq = d_xq;
      fs.jbb = d_jbb;
      fs.out = d_out;
      fs.sc = d_sc;
      fs.tag = atomKK->k_tag.template view<DeviceType>();
      if (specialflag) {
        fs.special = atomKK->k_special.template view<DeviceType>();
        fs.nspecial = atomKK->k_nspecial.template view<DeviceType>();
      }
      for (int d = 0; d < 3; d++) {
        fs.glo[d] = glo[d];
        fs.prd[d] = prd[d];
      }
      fs.cw[0] = colw[0];
      fs.cw[1] = colw[1];
      fs.rlist2 = static_cast<float>(rlist * rlist);
      fs.ncx = ncx;
      fs.ncy = ncy;
      fs.nx = nx;
      fs.ny = ny;
      fs.maxout = maxout;
      fs.maxsc = maxsc;
      fs.nslot_local = nslot_local;
      fs.specialflag = specialflag;
      using FS = decltype(fs);
      if (nicl > 0) {
        Kokkos::TeamPolicy<DeviceType, Kokkos::IndexType<int>> policy(nicl, 1, 32);
        policy.set_scratch_size(0, Kokkos::PerTeam(FS::shmem_bytes()));
        Kokkos::parallel_for("NeighClusterKokkos::search", policy, fs);
      }
    };
    if (shift_mode)
      launch(NeighClusterSearchFunctor<DeviceType, true>());
    else
      launch(NeighClusterSearchFunctor<DeviceType, false>());
    Kokkos::deep_copy(h_ctl, d_ctl);
    bool retry = false;
    if (h_ctl(0) > 0) {
      maxout = static_cast<int>(1.15 * h_ctl(0)) + 32;
      retry = true;
    }
    if (h_ctl(3)) {
      maxsc = static_cast<int>(1.5 * h_ctl(2)) + 1024;
      d_sc = Kokkos::View<unsigned int *[2], Kokkos::LayoutRight, DeviceType>("neigh:cluster_sc",
                                                                               maxsc);
      retry = true;
    }
    if (!retry) break;
    if (attempt == 4)
      lmp->error->one(FLERR, "Capacity of the cluster-pair neighbor list did not converge");
  }
  // prune on the first step after the build
  Kokkos::deep_copy(Kokkos::subview(d_ctl, 4), 1);
  built_ncalls = lmp->neighbor->ncalls;
}

/* ---------------------------------------------------------------------- */

template <class DeviceType>
void NeighClusterKokkos<DeviceType>::prune(const typename DeviceType::execution_space &space,
                                           double rin, double delta)
{
  {
    NeighClusterDispFunctor<DeviceType> fd;
    fd.atom = d_atom;
    fd.ctl = d_ctl;
    fd.xq = d_xq;
    fd.xp = d_xp;
    fd.half2 = static_cast<float>(0.25 * delta * delta);
    Kokkos::parallel_for("NeighClusterKokkos::displacement",
                         Kokkos::RangePolicy<DeviceType>(space, 0, nslot), fd);
  }
  using FP = NeighClusterPruneFunctor<DeviceType>;
  FP fp;
  fp.nout = d_nout;
  fp.nin = d_nin;
  fp.ctl = d_ctl;
  fp.atom = d_atom;
  fp.xq = d_xq;
  fp.xp = d_xp;
  fp.out = d_out;
  fp.in = d_in;
  fp.rin2 = static_cast<float>(rin * rin);
  for (int d = 0; d < 3; d++) fp.prd[d] = prd[d];
  fp.nicl = nicl;
  fp.nslot_local = nslot_local;
  fp.nslot = nslot;
  const int nteams = (nicl + FP::WARPS_PER_TEAM - 1) / FP::WARPS_PER_TEAM;
  if (nteams > 0) {
    Kokkos::TeamPolicy<DeviceType, Kokkos::IndexType<int>> policy(space, nteams,
                                                                 FP::WARPS_PER_TEAM, 32);
    policy.set_scratch_size(0, Kokkos::PerTeam(FP::shmem_bytes()));
    Kokkos::parallel_for("NeighClusterKokkos::prune", policy, fp);
  }
  // the prune kernel reads the flag in all teams: clear it in a separate kernel
  auto ctl = d_ctl;
  Kokkos::parallel_for(
      "NeighClusterKokkos::prune_flag", Kokkos::RangePolicy<DeviceType>(space, 0, 1),
      KOKKOS_LAMBDA(const int) { ctl(4) = 0; });
}

/* ----------------------------------------------------------------------
   TEMPORARY development check (LMP_CLUSTER_CHECK=1): per atom tag, count
   the partners within sqrt(cutsq) and sum their tags, once from the half
   list and once from the cluster list, and report the differences.  Both
   lists store each pair once by the same rules, so the sums must agree up
   to pairs within rounding of the cutoff.
------------------------------------------------------------------------- */

template <class DeviceType>
void NeighClusterKokkos<DeviceType>::check(LAMMPS *lmp, NeighListKokkos<DeviceType> *list,
                                           double cutsq)
{
  AtomKokkos *atomKK = lmp->atomKK;
  atomKK->sync(ExecutionSpaceFromDevice<DeviceType>::space, X_MASK | TAG_MASK);
  const int nlocal = atomKK->nlocal;
  const tagint maxtag = atomKK->map_tag_max > 0 ? atomKK->map_tag_max : 0;
  tagint ntag = 0;
  {
    auto tag = atomKK->k_tag.template view<DeviceType>();
    const int nall = nlocal + atomKK->nghost;
    Kokkos::parallel_reduce(
        "NeighClusterKokkos::check_maxtag", Kokkos::RangePolicy<DeviceType>(0, nall),
        KOKKOS_LAMBDA(const int i, tagint &m) { m = tag(i) > m ? tag(i) : m; },
        Kokkos::Max<tagint>(ntag));
  }
  ntag = (ntag > maxtag ? ntag : maxtag) + 1;
  Kokkos::View<long long *[2], DeviceType> acc_flat("neigh:check_flat", ntag);
  Kokkos::View<long long *[2], DeviceType> acc_cl("neigh:check_cl", ntag);
  auto x = atomKK->k_x.template view<DeviceType>();
  auto tag = atomKK->k_tag.template view<DeviceType>();
  const KK_FLOAT csq = static_cast<KK_FLOAT>(cutsq);

  {
    auto ilist = list->d_ilist;
    auto numneigh = list->d_numneigh;
    auto neighbors = list->d_neighbors;
    Kokkos::parallel_for(
        "NeighClusterKokkos::check_flat", Kokkos::RangePolicy<DeviceType>(0, list->inum),
        KOKKOS_LAMBDA(const int ii) {
          const int i = ilist(ii);
          for (int jj = 0; jj < numneigh(i); jj++) {
            const int j = neighbors(i, jj) & NEIGHMASK;
            const KK_FLOAT dx = x(i, 0) - x(j, 0), dy = x(i, 1) - x(j, 1), dz = x(i, 2) - x(j, 2);
            if (dx * dx + dy * dy + dz * dz >= csq) continue;
            Kokkos::atomic_add(&acc_flat(tag(i), 0), 1LL);
            Kokkos::atomic_add(&acc_flat(tag(i), 1), (long long) tag(j));
            Kokkos::atomic_add(&acc_flat(tag(j), 0), 1LL);
            Kokkos::atomic_add(&acc_flat(tag(j), 1), (long long) tag(i));
          }
        });
  }
  {
    auto atom = d_atom;
    auto nout = d_nout;
    auto out = d_out;
    const float p0 = prd[0], p1 = prd[1], p2 = prd[2];
    Kokkos::parallel_for(
        "NeighClusterKokkos::check_cluster", Kokkos::RangePolicy<DeviceType>(0, nicl),
        KOKKOS_LAMBDA(const int ci) {
          const float pp[3] = {p0, p1, p2};
          for (int t = 0; t < nout(ci); t++) {
            const NeighClusterTile tl = out(ci, t);
            float sx, sy, sz;
            neigh_cluster_shift(tl.shift, pp, sx, sy, sz);
            for (int b = 0; b < 32; b++) {
              if (!((tl.mask >> b) & 1u)) continue;
              const int i = atom(ci * CI + (b % CI));
              const int j = atom(tl.cj * CJ + (b / CI));
              const KK_FLOAT dx = x(i, 0) - (x(j, 0) + sx);
              const KK_FLOAT dy = x(i, 1) - (x(j, 1) + sy);
              const KK_FLOAT dz = x(i, 2) - (x(j, 2) + sz);
              if (dx * dx + dy * dy + dz * dz >= csq) continue;
              Kokkos::atomic_add(&acc_cl(tag(i), 0), 1LL);
              Kokkos::atomic_add(&acc_cl(tag(i), 1), (long long) tag(j));
              Kokkos::atomic_add(&acc_cl(tag(j), 0), 1LL);
              Kokkos::atomic_add(&acc_cl(tag(j), 1), (long long) tag(i));
            }
          }
        });
  }
  // sum over all ranks: the two lists may store a local-ghost pair on
  // different ranks (the half list decides by bin, the cluster list by
  // coordinates), but each list stores every pair exactly once
  tagint ntag_all = 0;
  MPI_Allreduce(&ntag, &ntag_all, 1, MPI_LMP_TAGINT, MPI_MAX, lmp->world);
  auto h_flat = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), acc_flat);
  auto h_cl = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), acc_cl);
  std::vector<long long> vf(2 * ntag_all, 0), vc(2 * ntag_all, 0), gf(2 * ntag_all), gc(2 * ntag_all);
  for (tagint t = 0; t < ntag; t++) {
    vf[2 * t] = h_flat(t, 0);
    vf[2 * t + 1] = h_flat(t, 1);
    vc[2 * t] = h_cl(t, 0);
    vc[2 * t + 1] = h_cl(t, 1);
  }
  MPI_Allreduce(vf.data(), gf.data(), 2 * ntag_all, MPI_LONG_LONG, MPI_SUM, lmp->world);
  MPI_Allreduce(vc.data(), gc.data(), 2 * ntag_all, MPI_LONG_LONG, MPI_SUM, lmp->world);
  long long all[4] = {0, 0, 0, 0};    // pairs half list, pairs cluster list, tags differing in count, in tag sum
  for (tagint t = 0; t < ntag_all; t++) {
    all[0] += gf[2 * t];
    all[1] += gc[2 * t];
    if (gf[2 * t] != gc[2 * t]) all[2]++;
    if (gf[2 * t + 1] != gc[2 * t + 1]) all[3]++;
  }
  all[0] /= 2;
  all[1] /= 2;
  long long ntiles = 0;
  {
    auto nout = d_nout;
    Kokkos::parallel_reduce(
        "NeighClusterKokkos::check_ntiles", Kokkos::RangePolicy<DeviceType>(0, nicl),
        KOKKOS_LAMBDA(const int ci, long long &n) { n += nout(ci); }, ntiles);
  }
  if (lmp->comm->me == 0)
    utils::logmesg(lmp,
                   "Cluster list check ({} mode, rank 0: {} i-clusters, {} tiles, {} slots, {} "
                   "local): pairs in cutoff half list {} cluster list {}; tags with a different "
                   "count {} tag sum {}\n",
                   shift_mode ? "shift" : "ghost", nicl, ntiles, nslot, nslot_local, all[0],
                   all[1], all[2], all[3]);
}

}    // namespace LAMMPS_NS

#endif
