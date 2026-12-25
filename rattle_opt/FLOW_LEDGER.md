<!-- SPDX-License-Identifier: GPL-2.0-only -->

# LAMMPS Rattlecage Flow Ledger (`lammps/rattle_opt/FLOW_LEDGER.md`)

> **LOCAL-PRIVATE-ORACLE-ONLY (`GPL-2.0-only`).**
> This fork branch (`rattle-opt`) MUST NOT be pushed to any public remote and MUST NOT be distributed combined with Apache-2.0 `@rattle` / `@rattle//library/std`.
> No code, specs, constants, or test vectors from this fork may be copied into `$RATTLE_DSP/proofs/dsp_core/` or permissive Zokkos.

## 1. Summary & Proof Scope
- **Target Repo:** `lammps/lammps` (base `7a663ca336a61d95c92b33967c5218cce73af2ff`, local branch `rattle-opt`)
- **Effective License:** `GPL-2.0-only` (`local-private-oracle-only`)
- **Proved Crate:** `//lammps_kernels:lammps_kernels` (`#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, **0 axioms**, **0 `unsafe`**, **0 duplicates**)
- **Shared Library:** `//:liblammps_rattle.so` (`o3 = True`, `whole_program = True`)
- **Formal Proof Coverage:** x86-64 Linux Rattle kernels in `lammps_kernels/` only.

## 2. Formal Proof Inventory (`//lammps_kernels:all` — 0 Axioms)
- `load_f64x4` / `store_f64x4`: total 4-lane `f64x4` slice load/store helpers with exact length preservation, inside-window lane equality, and outside-window (`before` and `after`) preservation.
- `lj_cut_f64_batch_base` / `lj_cut_f64_batch_opt`: `#![total]` termination, memory safety, and exact output-slice length preservation (`length fx.new ≡ length dx.now × length fy.new ≡ length dx.now × length fz.new ≡ length dx.now`). `opt` executes branchless `f64x4` AVX2 masked pair force/energy evaluation (`simd_lt` + `select`) with sequential 4-lane scalar `evdwl` accumulation (`ea[0]..ea[3]`) + scalar tail, matching `base` and the frozen C++ oracle bit-for-bit (`0 ULP`).
- `vv_axis_scalar` / `vv_axis_f64x4`: exact IEEE-754 binary64 single-axis Velocity-Verlet contracts (proved via `Rattle.dsp_core.specs.Lemmas.SimdLanes64`: `simd_mul64`, `simd_mul64_cr`, `simd_add64_rc`).
- `vv_init_integ_f64_batch_base` / `vv_init_integ_f64_batch_opt`: `#![total]` termination, memory safety, exact length preservation, and **proved lane-for-lane bit-exact IEEE-754 equivalence** (`clane_f64`) for all 6 in-place outputs (`x`, `y`, `z`, `vx`, `vy`, `vz`) against `vv_vel_spec` and `vv_pos_spec` across both the `f64x4` main loop (`vv_opt_main`) and scalar tail (`vv_opt_tail`).
- `test_lammps_smoke`: `rattle_test` (`//lammps_kernels:lammps_kernels_test`) PASSED.

## 3. Exported C ABI Symbols & Binary Audit (`build/liblammps_rattle.so`)
- **4 exported `T` symbols (`nm -D`):**
  - `lammps_rattle_lj_cut_f64_base`
  - `lammps_rattle_lj_cut_f64_opt`
  - `lammps_rattle_vv_init_integ_f64_base`
  - `lammps_rattle_vv_init_integ_f64_opt`
- **`ud2` trap count:** **0** across all 4 exported C ABI wrappers, all 6 bridge/kernel bodies, and the entire `liblammps_rattle.so`.
- **`%ymm` AVX2 SIMD instruction count:**
  - `lammps_kernels::lj_cut_f64_batch_opt`: **89** `%ymm` instructions
  - `lammps_kernels::vv_init_integ_f64_batch_opt`: **79** `%ymm` instructions
  - `lammps_bridge::lammps_rattle_vv_init_integ_f64_base`: **27** `%ymm` instructions (LLVM auto-vectorized)
  - Total in kernel functions: **195** `%ymm` instructions (`233` total in `.so` including runtime copy/fill/compare helpers)
- **Duplicate lemma scan (`dup_scan.py --min 2 --extra "$PWD"`):** **0** `DUPLICATE`
- **Axioms / postulates / `sorry` / `unproved` / `proved = False`:** **0**
- **`unsafe` in `lammps_kernels/src/`:** **0**

## 4. Planted-Bug Verification
- **Mutation:** Temporarily corrupted 1 line in `vv_init_integ_f64_batch_opt` (`lammps_kernels/src/lib.rt`): changed `let vdtfm = vdtf * vrm;` to `let vdtfm = vdtv * vrm;`.
- **Verdict:** **CAUGHT RED** by `bazel test --nocache_test_results //lammps_kernels:all` (exit 1; `RattleTheorem` rejected `vv_init_integ_f64_batch_opt-vv_opt_main-preserved` at `lammps_kernels/proofs/Lib.antt:183`, expected `known.splat-vdtf`, found `known.splat-vdtv`). Reverted cleanly → **GREEN** (exit 0).

## 5. Direct C++ FFI Parity & Pinned CPU-0 Benchmarks
Hardware: AMD Ryzen 9 7900X3D (Zen 4), pinned `taskset -c 0`, GCC 16.2.1 (`-O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off`), 5 warmup + 25 timed rounds against frozen oracle (`oracle/`, `N = 65,536`).

| Kernel | `N` | `base == opt` | vs Frozen Oracle | Shipped C++ Baseline (med) | Rattle `base` (med) | Rattle `opt` (med) | `base / opt` |
|---|---:|---:|---|---:|---:|---:|---:|
| `lj_cut_f64` (forces + `evdwl`) | `65,536` pairs | **0 ULP** (`bit_mm=0`) | **0 ULP** (`bit_mm=0`, `max_abs=0`) | `57.508 us` (`0.878 ns/p`) | `178.166 us` (`2.719 ns/p`) | `72.937 us` (`1.113 ns/p`) | **2.443×** |
| `vv_init_integ_f64` (`x,y,z,vx,vy,vz`) | `65,536` atoms | **0 ULP** (`bit_mm=0`) | **0 ULP** (`bit_mm=0`, `max_abs=0`) | `124.664 us` (`1.902 ns/a`) | `96.932 us` (`1.479 ns/a`) | `101.271 us` (`1.545 ns/a`) | `0.957×` (1.23× vs C++) |

Observed opt FNV-1a 64-bit output hashes (identical to `TARGET_SHEET.md` frozen oracle):
- `lj_cut` `fx/fy/fz/evdwl`: `0x14599e19ee96922a`, `0x3aed6ef3df8f0f35`, `0x8c7ca10719fb5e16`, `0x6f6e6961eb771e42`
- `vv_init_integ` `x/y/z`: `0x027b299753a0f4db`, `0x0571e86ce3db92cd`, `0xd58ed270aa31791d`
- `vv_init_integ` `vx/vy/vz`: `0xa7561461097882dc`, `0xb3d49e8d8ae4c97c`, `0x44f18e9688802af8`
