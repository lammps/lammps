<!-- SPDX-License-Identifier: GPL-2.0-only -->

# LAMMPS Kokkos Target Sheet (`rattle_opt/`)

> **LOCAL-PRIVATE-ORACLE-ONLY.** This fork branch (`rattle-opt`) MUST NOT be pushed to any public remote and MUST NOT be distributed combined with Apache-2.0 `@rattle` / `@rattle//library/std`.

- **Repository:** `/home/offlineartisan/code/rattle-scratchpad/lammps`
- **Branch:** `rattle-opt`
- **Upstream base commit:** `7a663ca336a61d95c92b33967c5218cce73af2ff` (`Merge pull request #5336 from ndtrung81/pppm-gpu-triclinic`)
- **Stage:** Step 1 — License & Copyleft Boundary + Local-Private Upstream Oracle & Pinned CPU-0 Baseline

---

## License & Copyleft Boundary

- **Audit verdict:** **`GPL-2.0-only`** (strict copyleft; **local-private-oracle-only**).
- **Root license & manifests:**
  - `LICENSE` (349 lines, SHA-256 `be38e38d9482c2beae35408e413045b4363e0e067b0d9f31549047948637a7ed`): **GNU General Public License Version 2, June 1991** (no "or any later version" clause in root `README` or file headers).
  - `README` lines 6–9, 17, 26: `Copyright (2003) Sandia Corporation... distributed freely under the terms of the GNU Public License (GPL) version 2.` / `LICENSE — the GNU General Public License (GPLv2)`.
- **Per-file headers of every target/inspected upstream file (none carry an SPDX tag or `GPL-2.0-or-later` grant):**
  - `src/KOKKOS/pair_lj_cut_kokkos.h` (lines 6–11): `Copyright (2003) Sandia Corporation. ... distributed under the GNU General Public License.`
  - `src/KOKKOS/pair_lj_cut_kokkos.cpp` (lines 7–12): `Copyright (2003) Sandia Corporation. ... distributed under the GNU General Public License.`
  - `src/KOKKOS/verlet_kokkos.h` (lines 6–11): `Copyright (2003) Sandia Corporation. ... distributed under the GNU General Public License.`
  - `src/KOKKOS/verlet_kokkos.cpp` (lines 7–12): `Copyright (2003) Sandia Corporation. ... distributed under the GNU General Public License.`
  - `src/KOKKOS/fix_nve_kokkos.h` (lines 6–11): `Copyright (2003) Sandia Corporation. ... distributed under the GNU General Public License.`
  - `src/KOKKOS/fix_nve_kokkos.cpp` (lines 7–12): `Copyright (2003) Sandia Corporation. ... distributed under the GNU General Public License.`
  - `src/pair_lj_cut.cpp` (lines 6–11): `Copyright (2003) Sandia Corporation. ... distributed under the GNU General Public License.`
  - `src/fix_nve.cpp` (lines 7–12): `Copyright (2003) Sandia Corporation. ... distributed under the GNU General Public License.`
- **Optional copyleft build flags:** None enabled; the Step 1 oracle (`oracle/gen_oracle.cpp`) is a standalone C++20 reference program implementing the extracted equations with zero external/third-party libraries. No `third_party/` or GPL-3.0/LGPL/FFTW components are linked.
- **Effective `rattle_opt/` license:** **`local-private-only` (`GPL-2.0-only`)**.
  - `rattle_opt/LICENSE` verified verbatim identical to root `LICENSE` (SHA-256 `be38e38d9482c2beae35408e413045b4363e0e067b0d9f31549047948637a7ed`).
  - `rattle_opt/NOTICE` verified present with `SPDX-License-Identifier: GPL-2.0-only` and explicit non-push / non-distribution / non-contamination restrictions.
  - Every new file inside `rattle_opt/` carries `SPDX-License-Identifier: GPL-2.0-only` at line 1.
- **Non-negotiable boundary statement:**
  > No code, specs, constants, or test vectors from this fork may be copied into `$RATTLE_DSP/proofs/dsp_core/`.
- **Additional hard rules (`rattlecage-copyleft`):**
  1. Never edit `$RATTLE_DSP` (`/home/offlineartisan/rattle`) or permissive Zokkos from a session that has read copyleft source code.
  2. Never publish a `GPL-2.0-only` `rattle_opt/` combined with Apache-2.0 `@rattle` / `@rattle//library/std`. Private local oracle use only.
  3. Never label `rattle_opt/` as MIT or Apache-2.0.
  4. Never push `rattle-opt` to any remote.
  5. Never leak `rattle_opt/` into any upstream PR branch.
  6. Any future upstream PR must note in `## Proof` that the separate Rattle proof is not published.

---

## Extracted Upstream Formulas

### Kernel 1: LJ 12-6 Cutoff Pair Force & Energy

- **Upstream classic reference (`src/pair_lj_cut.cpp`, lines 115–131, 511–520):**
  ```cpp
  if (rsq < cutsq[itype][jtype]) {
    r2inv = 1.0 / rsq;
    r6inv = r2inv * r2inv * r2inv;
    forcelj = r6inv * (lj1[itype][jtype] * r6inv - lj2[itype][jtype]);
    fpair = factor_lj * forcelj * r2inv;
    ...
    evdwl = r6inv * (lj3[itype][jtype] * r6inv - lj4[itype][jtype]) - offset[itype][jtype];
  }
  // init_one (lines 511–518):
  lj1 = 48.0 * epsilon * pow(sigma, 12.0);
  lj2 = 24.0 * epsilon * pow(sigma, 6.0);
  lj3 = 4.0  * epsilon * pow(sigma, 12.0);
  lj4 = 4.0  * epsilon * pow(sigma, 6.0);
  ratio = sigma / cut;
  offset = 4.0 * epsilon * (pow(ratio, 12.0) - pow(ratio, 6.0));
  ```
- **Upstream Kokkos reference (`src/KOKKOS/pair_lj_cut_kokkos.cpp`, lines 142–184):**
  ```cpp
  // compute_fpair:
  const KK_FLOAT r2inv = static_cast<KK_FLOAT>(1.0) / rsq;
  const KK_FLOAT r6inv = r2inv * r2inv * r2inv;
  return r6inv * Kokkos::fma(lj1, r6inv, -lj2) * r2inv;

  // compute_evdwl:
  const KK_FLOAT r2inv = static_cast<KK_FLOAT>(1.0) / rsq;
  const KK_FLOAT r6inv = r2inv * r2inv * r2inv;
  return Kokkos::fma(r6inv, Kokkos::fma(lj3, r6inv, -lj4), -offset);
  ```
- **Rounding note:** Upstream Kokkos uses `Kokkos::fma(...)`, whereas `src/pair_lj_cut.cpp` uses unfused IEEE-754 operations. Per Step 1 oracle specification (`-fno-fast-math -ffp-contract=off`), `oracle/gen_oracle.cpp` implements the exact unfused `src/pair_lj_cut.cpp` expression (`factor_lj = 1.0`).

### Kernel 2: Velocity-Verlet `initial_integrate`

- **Upstream dispatch:** `src/KOKKOS/verlet_kokkos.cpp` line 351 calls `modify->initial_integrate(vflag)`.
- **Upstream Kokkos implementation (`src/KOKKOS/fix_nve_kokkos.cpp`, lines 81–112):**
  ```cpp
  // initial_integrate_rmass_item (lines 99–112):
  const KK_FLOAT dtf_kk = static_cast<KK_FLOAT>(dtf);
  const KK_FLOAT dtv_kk = static_cast<KK_FLOAT>(dtv);
  if (mask[i] & groupbit) {
    const KK_FLOAT dtfm = dtf_kk / rmass[i];
    v(i,0) = Kokkos::fma(dtfm, static_cast<KK_FLOAT>(f(i,0)), v(i,0));
    v(i,1) = Kokkos::fma(dtfm, static_cast<KK_FLOAT>(f(i,1)), v(i,1));
    v(i,2) = Kokkos::fma(dtfm, static_cast<KK_FLOAT>(f(i,2)), v(i,2));
    x(i,0) = Kokkos::fma(dtv_kk, v(i,0), x(i,0));
    x(i,1) = Kokkos::fma(dtv_kk, v(i,1), x(i,1));
    x(i,2) = Kokkos::fma(dtv_kk, v(i,2), x(i,2));
  }
  ```
- **Upstream classic implementation (`src/fix_nve.cpp`, lines 84–95):** unfused `dtfm = dtf / rmass[i]; v += dtfm * f; x += dtv * v;`
- **Convention note:** In upstream LAMMPS, `rmass[i]` stores per-atom mass `m` (so `dtfm = dtf / rmass[i]`). In this target kernel spec, `rmass[i]` is defined as **reciprocal mass `1/m`**, giving the multiplicative form:
  ```cpp
  const double dtfm = dtf * rmass[i];
  v += dtfm * f;
  x += dtv * v;
  ```
  evaluated in unfused IEEE-754 `f64` (`-fno-fast-math -ffp-contract=off`).

---

## Target Kernel Specifications

### 1. `lj_cut_f64` — LJ 12-6 Cutoff Pair Force & Energy

- **Precision & size:** IEEE-754 `f64` (binary64), `N = 65536` neighbor pairs (`524288` bytes per SoA array).
- **Layout:** SoA inputs `(dx, dy, dz)`, SoA outputs `(fx, fy, fz)`, plus scalar reduction output `evdwl` (`8` bytes, sequential accumulation `i = 0..N-1`).
- **Constants (`sigma = 1.0`, `epsilon = 1.0`, `cut = 2.5`):**
  - `cutsq = 6.25`
  - `lj1 = 48.0`, `lj2 = 24.0`, `lj3 = 4.0`, `lj4 = 4.0`
  - `offset = 4.0 * (pow(1.0 / 6.25, 6.0) - pow(1.0 / 6.25, 3.0))` = `-0.016316891136000003` (`0xbf90b5600734bfa4`)
- **PRNG & input distribution:** `SplitMix64` seed `0x4C414D4D50534C4AULL` (`"LAMMPSLJ"`). ~87.5% inside cutoff (`r in [0.85, 2.49]`), ~12.5% outside cutoff (`r in [2.51, 3.20]`), uniform spherical direction (`cos_theta in [-1, 1]`, `phi in [0, 2*pi)`).
- **Observed inside-cutoff pairs:** `57379 / 65536` (`87.55%`).
- **Observed total `evdwl`:** `14884.988817546544` (`0x40cd127e9192c80f`).
- **Out-of-cutoff behavior:** `fx[i] = fy[i] = fz[i] = 0.0`, no contribution to `evdwl`.

### 2. `vv_init_integ_f64` — Velocity-Verlet `initial_integrate`

- **Precision & size:** IEEE-754 `f64` (binary64), `N = 65536` atoms (`524288` bytes per SoA array).
- **Layout:** SoA in-place updated `(x, y, z, vx, vy, vz)` (stored as immutable `in_vv_*.bin` and expected `ref_vv_*.bin`), read-only SoA `(fx, fy, fz, rmass)`.
- **Constants (`units lj`, `ftm2v = 1.0`, `dt = 0.005`):**
  - `dtv = 0.005`
  - `dtf = 0.0025`
- **PRNG & input distribution:** `SplitMix64` seed `0x4C414D4D50535656ULL` (`"LAMMPSVV"`). `x,y,z in [-50.0, 50.0]`, `vx,vy,vz in [-2.0, 2.0]`, `fx,fy,fz in [-5.0, 5.0]`, `rmass in [0.5, 2.0]`.
- **Update (3D, unfused `f64`):**
  ```cpp
  dtfm = dtf * rmass[i];
  vx[i] += dtfm * fx[i];  vy[i] += dtfm * fy[i];  vz[i] += dtfm * fz[i];
  x[i]  += dtv  * vx[i];  y[i]  += dtv  * vy[i];  z[i]  += dtv  * vz[i];
  ```

---

## Build & Run Environment

- **CPU:** AMD Ryzen 9 7900X3D 12-Core Processor (pinned via `taskset -c 0`)
- **Compiler:** `g++ (GCC) 16.2.1 20260810`
- **Compile command:**
  ```sh
  g++ -O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror gen_oracle.cpp -o gen_oracle
  taskset -c 0 ./gen_oracle .
  ```
- **Verification:** `grep -v '^#' oracle/SHA256SUMS.txt | sha256sum -c` (run from `rattle_opt/oracle/`).
- **Determinism:** 25 timed rounds verified bit-identical (`memcmp == 0`) against reference dumps; all inputs and outputs verified finite (`std::isfinite`).

---

## Pinned CPU-0 Shipped Baseline Timings

5 warmup rounds, 25 measured rounds (`std::chrono::steady_clock`, `taskset -c 0`, working buffers reset before each VV round outside timing):

| Kernel | Min (µs) | Median (µs) | Mean (µs) | Max (µs) | Median ns/elem |
|---|---:|---:|---:|---:|---:|
| `lj_cut_f64` (`N=65536` pairs) | 57.378 | **57.508** | 57.804 | 62.829 | 0.878 ns/pair |
| `vv_init_integ_f64` (`N=65536` atoms) | 119.515 | **124.664** | 123.950 | 130.145 | 1.902 ns/atom |

---

## Oracle Inventory (`rattle_opt/oracle/`)

Note: `oracle/*.bin` are gitignored via `rattle_opt/.gitignore` and remain strictly local.

| File | Bytes | FNV-1a 64-bit | SHA-256 |
|---|---:|---|---|
| `gen_oracle.cpp` | — | — | `6e9159fe69c69d014b352511f7500b0df7e4f78600221b9cec2d8ca470a30f94` |
| `in_lj_params.bin` | 48 | `0x01c1716ccc90224a` | `c937084ad116e77661600f71c47c45b0b01bae84f6015ff50f6c11af530e457a` |
| `in_lj_dx.bin` | 524288 | `0x88d45843d7f73f29` | `f546e1b11ad47c0384448f31feaf721af9ec86999db617faccb6e6ac4b460804` |
| `in_lj_dy.bin` | 524288 | `0x7159c57ce8b1d28e` | `d034884c119868653baf522986150663fcb6cea9c6e1da814149458e3d0f60c3` |
| `in_lj_dz.bin` | 524288 | `0x1d2e28c6668c580e` | `b05e59028dbeda852133d195ceca343f9c811f29d1d1d5aad0ee9981d4b418b0` |
| `ref_lj_fx.bin` | 524288 | `0x14599e19ee96922a` | `d07c4568123f4a55a46b5482877ceecd66795477796bc12f593d48230d7434cf` |
| `ref_lj_fy.bin` | 524288 | `0x3aed6ef3df8f0f35` | `0d8c7095fd5586f4bc634a700b1144b8979af9e605be5db2997d75eba1ebb076` |
| `ref_lj_fz.bin` | 524288 | `0x8c7ca10719fb5e16` | `74db2a4ef16f683f9a7bb5b69e3fce9745d6136f5cc534c5467849206432ee5f` |
| `ref_lj_evdwl.bin` | 8 | `0x6f6e6961eb771e42` | `427f1694e44104e5ba5e50ad237cf45afa0c82ac81cee1193aad87c20aafdce6` |
| `in_vv_params.bin` | 16 | `0x2ccd3751b1102795` | `f21993108dff20a4997359ecf87cbfd31bdfd004bff8b2ff39818aac3b3c9dce` |
| `in_vv_x.bin` | 524288 | `0xfd141f67844415fd` | `6ae287f5c22595498d59785285a5358ebd90470ad6449379f80cc44ab2d4e838` |
| `in_vv_y.bin` | 524288 | `0x17177960bbc7ea3e` | `6022e40dd78e17c9f06d31a59abf3a0445aaf82f579ad52e681e46718f0d0822` |
| `in_vv_z.bin` | 524288 | `0x8297dcb2061002a3` | `6e610f46ba3850f1a33768d326b1b423e7661dc9e58b5de7da44690bca7e975b` |
| `in_vv_vx.bin` | 524288 | `0xe3d3bae90b307a3d` | `efd2d79617ecfab2f68fe319f3bf8336e5fbd8f2ec27324e9b44f44e782c2584` |
| `in_vv_vy.bin` | 524288 | `0x4d4b4a0455097876` | `c105d755143c723871235c4972b6ea60219a046ff3fe8e663e450f7b77aa6a39` |
| `in_vv_vz.bin` | 524288 | `0x9714718e9c4b6cf6` | `2a716597964542fb6c1f233e9b7e8635b92de1eddd4cc92666088f31e41ccd5b` |
| `in_vv_fx.bin` | 524288 | `0x961addb2fe7c8aef` | `cd95505c19f088b13f28a99ba12a2e3751ba759e95166af0a07989d8c50d01d6` |
| `in_vv_fy.bin` | 524288 | `0xd797142fb4b2be0f` | `1086f138dc012a5bd84d9fa9cdd7a5cd60df3af0f4b107fc77cf6e8b5027997b` |
| `in_vv_fz.bin` | 524288 | `0x41e6b4a7f5a71404` | `c26c8a134e7d9ca8f7ca8f2eb8344576467a9dde085d59b72a542f9b39a4e49a` |
| `in_vv_rmass.bin` | 524288 | `0x093a0911311e3bb2` | `0b84256ac026e05c0998751d0cc74a2dd28884f30c3729ec6741928fb41bc9a4` |
| `ref_vv_x.bin` | 524288 | `0x027b299753a0f4db` | `7cd58e5018cefb596842141e6e68e4c8a0d2c3872659bff1c576fec514f822d8` |
| `ref_vv_y.bin` | 524288 | `0x0571e86ce3db92cd` | `a32a1fe3799e0afdb61ce8da97b8716115ee70769180c0fac84297c3152e127b` |
| `ref_vv_z.bin` | 524288 | `0xd58ed270aa31791d` | `b895b37e3146d33ca18cc4a549e46f37fef527873dca3daa71c3428d0b5b6ae9` |
| `ref_vv_vx.bin` | 524288 | `0xa7561461097882dc` | `61b557c2540b4c1c882f18225dc7fa65229d30f0a1f4322a329d9d4f1566ee59` |
| `ref_vv_vy.bin` | 524288 | `0xb3d49e8d8ae4c97c` | `64315a4d01dc2ac49b5ffd1bcd94a5b1b680c4a6db2488979246fd3750a097ca` |
| `ref_vv_vz.bin` | 524288 | `0x44f18e9688802af8` | `ea73a5784cf4db3530dd7a0a9cdb9d527c48d457a45c124e9b9309c6b9a9d8ba` |
