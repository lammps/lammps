<!-- SPDX-License-Identifier: GPL-2.0-only -->

# LAMMPS Rattlecage Flow Ledger (`lammps/rattle_opt/FLOW_LEDGER.md`)

> **LOCAL-PRIVATE-ORACLE-ONLY (`GPL-2.0-only`).**
> This fork branch (`rattle-opt`) MUST NOT be pushed to any public remote and MUST NOT be distributed combined with Apache-2.0 `@rattle` / `@rattle//library/std`.
> No code, specs, constants, or test vectors from this fork may be copied into `$RATTLE_DSP/proofs/dsp_core/` or permissive Zokkos.

## 1. Summary & Proof Scope
- **Target Repo:** `lammps/lammps` (base `7a663ca336a61d95c92b33967c5218cce73af2ff`, local branch `rattle-opt`)
- **Effective License:** `GPL-2.0-only` (`local-private-oracle-only`)
- **Proved Crate:** `//lammps_kernels:lammps_kernels` (`#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, **0 axioms**, **0 `unsafe`**, **0 duplicates**)
- **Upstream One-Way Dependency:** MIT `@rattle_dsp_proofs//dsp_core` (`2bf953f98` at `/home/offlineartisan/rattle/proofs`)
- **Shared Library:** `//:liblammps_rattle.so` (`o3 = True`, `whole_program = True`)
- **Formal Proof Coverage:** x86-64 Linux Rattle kernels in `lammps_kernels/` only.

## 2. Formal Proof Inventory (`//lammps_kernels:all` — 0 Axioms)
- **One-way `dsp_core` reuse (deduplicated):**
  - `src/lib.rt`: imports `dsp_core::{load_f64x4, store_f64x4}` (local definitions removed).
  - `specs/Lib.antt`: re-exports `Rattle.dsp_core.specs.Lanes.zero64` (local `f64_zero` removed).
  - `proofs/Lib.antt`: imports `Rattle.dsp_core.specs.Lemmas.Canon.{lt_canon_l, canon_cond}` (local `lt-canon-l` and `canon-cond` removed).
- **LJ 12-6 IEEE-754 binary64 specs (`lammps_kernels/specs/Lib.antt`):** `f64_one`, `zero64` (from `dsp_core`), `lj_rsq_spec`, `lj_fpair_spec`, `lj_fx_spec`, `lj_fy_spec`, `lj_fz_spec`, `lj_ev_spec`, `lj_evdwl_sum_spec`, and loop invariant `lj_inv`.
- `lj_pair_scalar` / `lj_pair_f64x4`: `#[inline(always)]` single-pair and branchless 4-lane `f64x4` helpers with exact IEEE-754 binary64 contracts for `fx`, `fy`, `fz`, and `ev` (`lj_pair_scalar` proved automatically; `lj_pair_f64x4` proved via `lj_pair_f64x4-returns-clause-{fx,fy,fz,ev}` using `Rattle.dsp_core.specs.Lemmas.SimdLanes64`: `simd_mul64`, `simd_mul64_cc`, `simd_mul64_cr`, `simd_mul64_rc`, `simd_add64_cc`, `simd_sub64_cr`, `simd_div64_rc`, `simd_lt64`, `simd_select64`, plus `lt-canon-l`, `canon-cond`, `clane_select64`, `ev_step_canon`, `lj_mask_and_r6inv_lane`, `lj_fpair_lane`, and `lj_select_axis_lane`).
- `lj_cut_f64_batch_base` / `lj_cut_f64_batch_opt`: `#![total]` termination, memory safety, exact output-slice length preservation, **proved lane-for-lane bit-exact IEEE-754 equivalence** (`clane_f64 fx.new k ≡ lj_fx_spec ...`, same for `fy.new`, `fz.new`), and **exact sequential `evdwl` return equivalence** (`canonicalize result ≡ lj_evdwl_sum_spec ...`) across both the `f64x4` main loop (`lj_opt_main`, `lj_step_f64x4`) and scalar tail (`lj_opt_tail`, `lj_step_scalar`), matching `base` and the frozen C++ oracle bit-for-bit (`0 ULP`). Note: `base` and `opt`'s scalar tail now accumulate `evdwl = add64(evdwl, ev)` with `ev = 0.0` outside cutoff so `lj_evdwl_sum_spec` holds unconditionally for all IEEE-754 inputs including `-0.0` and NaNs.
- **LJ 12-6 exact `ℚ` Newton's 3rd Law & radial force symmetry (`lammps_kernels/specs/Lib.antt`, `proofs/Lib.antt`, 0 axioms via `ring`):**
  - Specs: `lj_rsq_q`, `lj_fpair_q`, `lj_force_vec_q`.
  - Theorems: `lj_rsq_even_q`, `lj_fpair_even_q`, `lj_newton3_fx_q`, `lj_newton3_fy_q`, `lj_newton3_fz_q`, and `lj_newton3_vec_q` (`lj_force_vec_q lj1 lj2 (neg dx) (neg dy) (neg dz) ≡ (neg fx, neg fy, neg fz)`), plus helper `lj_neg_mul_q`.
- `vv_axis_scalar` / `vv_axis_f64x4`: exact IEEE-754 binary64 single-axis Velocity-Verlet contracts (proved via `Rattle.dsp_core.specs.Lemmas.SimdLanes64`: `simd_mul64`, `simd_mul64_cr`, `simd_add64_rc`).
- `vv_init_integ_f64_batch_base` / `vv_init_integ_f64_batch_opt`: `#![total]` termination, memory safety, exact length preservation, and **proved lane-for-lane bit-exact IEEE-754 equivalence** (`clane_f64`) for all 6 in-place outputs (`x`, `y`, `z`, `vx`, `vy`, `vz`) against `vv_vel_spec` and `vv_pos_spec` across both the `f64x4` main loop (`vv_opt_main`) and scalar tail (`vv_opt_tail`).
- **Regime C `ℝ` Forward Error Bounds (`lammps_kernels/proofs/Lib.antt`, `Near`/`Estimate` + `linear`, 0 axioms):**
  - `vv_vel_step_near`: on `vv_vel_spec v dtf inv_m f` (`add binary64 v (mul binary64 (mul binary64 dtf inv_m) f)`), 3 roundings give `Near (s_v + (s_dtf * s_m) * s_f) (ulp binary64 * (s_v + 3 * ((s_dtf * s_m) * s_f)))`.
  - `vv_pos_step_near`: on `add binary64 x (mul binary64 dtv v_new)`, 2 roundings give `Near (s_x + s_dtv * s_v) (ulp binary64 * (s_x + 2 * (s_dtv * s_v)))`.
- `test_lammps_smoke`: `rattle_test` (`//lammps_kernels:lammps_kernels_test`) PASSED.

## 3. Exported C ABI Symbols & Binary Audit (`build/liblammps_rattle.so`)
- **4 exported `T` symbols (`nm -D`):**
  - `lammps_rattle_lj_cut_f64_base`
  - `lammps_rattle_lj_cut_f64_opt`
  - `lammps_rattle_vv_init_integ_f64_base`
  - `lammps_rattle_vv_init_integ_f64_opt`
- **`ud2` trap count:** **0** across all 4 exported C ABI wrappers and all 6 bridge/kernel bodies (`2` total in `.so`, exclusively in the `_overflow` and `_panic` runtime stubs).
- **`%ymm` AVX2 SIMD instruction count:**
  - `lammps_kernels::lj_cut_f64_batch_opt`: **91** `%ymm` instructions
  - `lammps_kernels::vv_init_integ_f64_batch_opt`: **79** `%ymm` instructions
  - `lammps_bridge::lammps_rattle_vv_init_integ_f64_base`: **27** `%ymm` instructions (LLVM auto-vectorized)
  - Total in kernel functions: **197** `%ymm` instructions (`235` total in `.so` including runtime copy/fill/compare helpers)
- **Duplicate lemma scan (`dup_scan.py --min 2 --extra "$PWD"`):** **0** `DUPLICATE`
- **Axioms / postulates / `sorry` / `unproved` / `proved = False`:** **0**
- **`unsafe` in `lammps_kernels/src/`:** **0**

## 4. Planted-Bug Verification
- **Mutation 1 (`vv_init_integ_f64_batch_opt`):** Temporarily corrupted `let vdtfm = vdtf * vrm;` to `let vdtfm = vdtv * vrm;`. **CAUGHT RED** by `bazel test --nocache_test_results //lammps_kernels:all` (exit 1; `RattleTheorem` rejected `vv_init_integ_f64_batch_opt-vv_opt_main-preserved`). Reverted cleanly → **GREEN** (exit 0).
- **Mutation 2 (`lj_cut_f64_batch_opt` / `lj_pair_f64x4`):** Temporarily corrupted `let vforcelj = vr6inv * (vlj1 * vr6inv - vlj2);` to `let vforcelj = vr6inv * (vlj1 * vr6inv + vlj2);`. **CAUGHT RED** by `bazel test --nocache_test_results //lammps_kernels:all` (exit 1; 4 errors in `RattleTheorem`: `lj_pair_f64x4-returns-clause-{fx,fy,fz,ev}` at `lammps_kernels/proofs/Lib.antt:177,204,231,256`, expected `map canonicalize known.sub.result ≡ zip_with (sub binary64) known.mul-5.result known.args.vlj2`, found `floats known.sub.result ≡ zip_with (sub binary64) known.mul-9.result known.args.vlj4`, and shifted `sub-2` mismatch). Reverted cleanly → `scripts/check.sh` **GREEN** (exit 0).
- **Mutation 3 (`vv_vel_step_near` Regime C bound):** Temporarily tightened error coefficient from `whole 3` to `whole 2` on `vv_vel_step_near` (`lammps_kernels/proofs/Lib.antt`). **CAUGHT RED** by `bazel test --nocache_test_results //lammps_kernels:all` (exit 1; `RattleTheorem`: `NotByTheseFacts` on `linear` at `lammps_kernels/proofs/Lib.antt:847`). Reverted cleanly → `scripts/check.sh` **GREEN** (exit 0).

## 5. Direct C++ FFI Parity & Pinned CPU-0 Benchmarks
Hardware: AMD Ryzen 9 7900X3D (Zen 4), pinned `taskset -c 0`, GCC 16.2.1 (`-O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off`), 5 warmup + 5 timed rounds (`scripts/check.sh --rounds 5`) against frozen oracle (`oracle/`, `N = 65,536`).

| Kernel | `N` | `base == opt` | vs Frozen Oracle | Rattle `base` (med) | Rattle `opt` (med) | `base / opt` |
|---|---:|---:|---|---:|---:|---:|
| `lj_cut_f64` (forces + `evdwl`) | `65,536` pairs | **0 ULP** (`bit_mm=0`) | **0 ULP** (`bit_mm=0`, `max_abs=0`) | `144.242 us` (`2.201 ns/p`) | `69.020 us` (`1.053 ns/p`) | **2.090×** |
| `vv_init_integ_f64` (`x,y,z,vx,vy,vz`) | `65,536` atoms | **0 ULP** (`bit_mm=0`) | **0 ULP** (`bit_mm=0`, `max_abs=0`) | `99.377 us` (`1.516 ns/a`) | `105.008 us` (`1.602 ns/a`) | `0.946×` |

(First post-upgrade `scripts/check.sh` run measured `lj_cut_f64_base = 139.843 us`, `lj_cut_f64_opt = 70.232 us` (`1.991×`), `vv_init_integ_f64_base = 95.490 us`, `vv_init_integ_f64_opt = 104.336 us` (`0.915×`).)

Observed opt FNV-1a 64-bit output hashes (identical to `TARGET_SHEET.md` frozen oracle):
- `lj_cut` `fx/fy/fz/evdwl`: `0x14599e19ee96922a`, `0x3aed6ef3df8f0f35`, `0x8c7ca10719fb5e16`, `0x6f6e6961eb771e42`
- `vv_init_integ` `x/y/z`: `0x027b299753a0f4db`, `0x0571e86ce3db92cd`, `0xd58ed270aa31791d`
- `vv_init_integ` `vx/vy/vz`: `0xa7561461097882dc`, `0xb3d49e8d8ae4c97c`, `0x44f18e9688802af8`
