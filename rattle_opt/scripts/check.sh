# SPDX-License-Identifier: GPL-2.0-only
# LOCAL-PRIVATE-ORACLE-ONLY verification gate script for lammps/rattle_opt/.
# Effective license: GPL-2.0-only. Do NOT push rattle-opt or distribute
# combined with Apache-2.0 @rattle.

set -eu
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
CACHE="${RATTLE_BAZEL_DISK_CACHE:-$HOME/.cache/rattle-bazel-disk-cache}"
RATTLE_DSP="${RATTLE_DSP:-/home/offlineartisan/rattle}"
cd "$ROOT"
mkdir -p build

bazel test --disk_cache="$CACHE" --nocache_test_results //lammps_kernels:all
bazel build --disk_cache="$CACHE" //:lammps_bridge //:liblammps_rattle.so
cp -f bazel-bin/liblammps_rattle.so build/liblammps_rattle.so

if grep -rnE '^\s*axiom\b|\bpostulate\b|\bsorry\b|\bunproved\b|proved\s*=\s*False' lammps_kernels src proofs BUILD.bazel; then
  echo "ERROR: forbidden axiom/unproved token found!" >&2
  exit 1
fi
if grep -rnE '^\s*[^/]*\bunsafe\b' lammps_kernels/src/; then
  echo "ERROR: unsafe token found in lammps_kernels/src/!" >&2
  exit 1
fi
if python3 "$RATTLE_DSP/docs/dsp/tools/dup_scan.py" --min 2 --extra "$ROOT" | grep -q "DUPLICATE"; then
  echo "ERROR: duplicate lemma found by dup_scan.py!" >&2
  exit 1
fi

for sym in \
  lammps_rattle_lj_cut_f64_base \
  lammps_rattle_lj_cut_f64_opt \
  lammps_rattle_vv_init_integ_f64_base \
  lammps_rattle_vv_init_integ_f64_opt; do
  if ! nm -D build/liblammps_rattle.so | grep -q " T ${sym}$"; then
    echo "ERROR: missing exported symbol ${sym}!" >&2
    exit 1
  fi
done

UD2_COUNT="$(objdump -d \
  --disassemble=lammps_rattle_lj_cut_f64_base \
  --disassemble=lammps_rattle_lj_cut_f64_opt \
  --disassemble=lammps_rattle_vv_init_integ_f64_base \
  --disassemble=lammps_rattle_vv_init_integ_f64_opt \
  --disassemble='lammps_bridge::lammps_rattle_lj_cut_f64_base' \
  --disassemble='lammps_bridge::lammps_rattle_lj_cut_f64_opt' \
  --disassemble='lammps_kernels::lj_cut_f64_batch_opt' \
  --disassemble='lammps_bridge::lammps_rattle_vv_init_integ_f64_base' \
  --disassemble='lammps_bridge::lammps_rattle_vv_init_integ_f64_opt' \
  --disassemble='lammps_kernels::vv_init_integ_f64_batch_opt' \
  build/liblammps_rattle.so | grep -c '\bud2\b' || true)"
if [ "$UD2_COUNT" -ne 0 ]; then
  echo "ERROR: unexpected ud2 trap ($UD2_COUNT) in exported kernel!" >&2
  exit 1
fi

LJ_YMM="$(objdump -d --disassemble='lammps_kernels::lj_cut_f64_batch_opt' build/liblammps_rattle.so | grep -c '%ymm' || true)"
VV_YMM="$(objdump -d --disassemble='lammps_kernels::vv_init_integ_f64_batch_opt' build/liblammps_rattle.so | grep -c '%ymm' || true)"
if [ "$LJ_YMM" -eq 0 ] || [ "$VV_YMM" -eq 0 ]; then
  echo "ERROR: expected %ymm SIMD codegen in opt kernels (lj=$LJ_YMM, vv=$VV_YMM)!" >&2
  exit 1
fi

g++ -O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror \
  -Iinclude c_harness/test_rattle_ffi.cpp -Lbuild -Wl,-rpath,"$ROOT/build" -llammps_rattle -lm \
  -o build/test_rattle_ffi
taskset -c 0 ./build/test_rattle_ffi --oracle-dir oracle --rounds 5
echo "LAMMPS RATTLECAGE ALL GATES PASSED (lj_ymm=$LJ_YMM vv_ymm=$VV_YMM ud2=$UD2_COUNT)"
