// SPDX-License-Identifier: GPL-2.0-only
/*
 * LOCAL-PRIVATE-ORACLE-ONLY direct C++ FFI parity & pinned CPU-0 benchmark
 * harness for liblammps_rattle.so:
 *   1) lammps_rattle_lj_cut_f64_{base,opt}
 *   2) lammps_rattle_vv_init_integ_f64_{base,opt}
 *
 * Effective license: GPL-2.0-only (local-private-oracle-only).
 * Do NOT push rattle-opt or distribute combined with Apache-2.0 @rattle.
 * Do NOT copy code, specs, constants, or test vectors into $RATTLE_DSP or Zokkos.
 */

#include "lammps_rattle.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <numeric>
#include <string>
#include <vector>

#if defined(__linux__)
#include <sched.h>
#endif

namespace {

template <typename T>
std::vector<T> load_bin(const std::string& path) {
  std::ifstream f(path, std::ios::binary | std::ios::ate);
  if (!f) {
    std::fprintf(stderr, "ERROR: failed to open %s\n", path.c_str());
    std::exit(1);
  }
  const std::streamoff raw_sz = f.tellg();
  if (raw_sz < 0 || (static_cast<std::size_t>(raw_sz) % sizeof(T)) != 0) {
    std::fprintf(stderr, "ERROR: invalid size in %s\n", path.c_str());
    std::exit(1);
  }
  const std::size_t sz = static_cast<std::size_t>(raw_sz);
  f.seekg(0);
  std::vector<T> v(sz / sizeof(T));
  if (sz > 0) {
    f.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(sz));
    if (!f) {
      std::fprintf(stderr, "ERROR: failed to read %s\n", path.c_str());
      std::exit(1);
    }
  }
  return v;
}

std::uint64_t fnv1a_bytes(const void* data, std::size_t nbytes) {
  const auto* p = static_cast<const std::uint8_t*>(data);
  std::uint64_t h = 0xcbf29ce484222325ULL;
  for (std::size_t i = 0; i < nbytes; ++i) {
    h ^= static_cast<std::uint64_t>(p[i]);
    h *= 0x100000001b3ULL;
  }
  return h;
}

template <typename T>
std::uint64_t fnv1a_vec(const std::vector<T>& v) {
  return fnv1a_bytes(v.data(), v.size() * sizeof(T));
}

std::uint64_t ulp_diff_f64(double a, double b) {
  if (std::isnan(a) && std::isnan(b)) return 0;
  if (std::isnan(a) || std::isnan(b)) return UINT64_MAX;
  std::uint64_t ua = 0;
  std::uint64_t ub = 0;
  std::memcpy(&ua, &a, sizeof(ua));
  std::memcpy(&ub, &b, sizeof(ub));
  if (ua == ub) return 0;
  // Compare sign-magnitude ordered as signed two's-complement int64 via uint64 bias.
  const std::uint64_t oa = (ua & (1ULL << 63)) ? (~ua) : (ua | (1ULL << 63));
  const std::uint64_t ob = (ub & (1ULL << 63)) ? (~ub) : (ub | (1ULL << 63));
  return (oa >= ob) ? (oa - ob) : (ob - oa);
}

struct DiffStats {
  std::uint64_t max_ulp = 0;
  double max_abs = 0.0;
  double max_rel = 0.0;
  std::size_t bit_mismatches = 0;
  std::size_t non_finite = 0;
};

DiffStats compare_f64_vec(const std::vector<double>& a,
                        const std::vector<double>& b) {
  DiffStats s;
  const std::size_t n = std::min(a.size(), b.size());
  if (a.size() != b.size()) {
    s.bit_mismatches = (a.size() > b.size()) ? (a.size() - b.size()) : (b.size() - a.size());
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isfinite(a[i]) || !std::isfinite(b[i])) {
      ++s.non_finite;
      ++s.bit_mismatches;
      s.max_ulp = UINT64_MAX;
      continue;
    }
    std::uint64_t ua = 0;
    std::uint64_t ub = 0;
    std::memcpy(&ua, &a[i], sizeof(ua));
    std::memcpy(&ub, &b[i], sizeof(ub));
    if (ua != ub) {
      ++s.bit_mismatches;
      s.max_ulp = std::max(s.max_ulp, ulp_diff_f64(a[i], b[i]));
      const double abs_d = std::fabs(a[i] - b[i]);
      const double denom = std::max(std::fabs(b[i]), 1.0);
      s.max_abs = std::max(s.max_abs, abs_d);
      s.max_rel = std::max(s.max_rel, abs_d / denom);
    }
  }
  return s;
}

DiffStats merge_stats(DiffStats a, const DiffStats& b) {
  a.max_ulp = std::max(a.max_ulp, b.max_ulp);
  a.max_abs = std::max(a.max_abs, b.max_abs);
  a.max_rel = std::max(a.max_rel, b.max_rel);
  a.bit_mismatches += b.bit_mismatches;
  a.non_finite += b.non_finite;
  return a;
}

void pin_cpu0() {
#if defined(__linux__)
  cpu_set_t set;
  CPU_ZERO(&set);
  CPU_SET(0, &set);
  if (sched_setaffinity(0, sizeof(set), &set) != 0) {
    std::fprintf(stderr, "WARN: sched_setaffinity(CPU 0) failed; run under taskset -c 0\n");
  }
#endif
}

inline void do_not_optimize_ptr(const void* p) {
  asm volatile("" : : "r"(p) : "memory");
}

inline void clobber_memory() {
  asm volatile("" : : : "memory");
}

struct TimingStats {
  double min_us = 0.0;
  double med_us = 0.0;
  double mean_us = 0.0;
  double max_us = 0.0;
};

template <typename PrepareFn, typename KernelFn>
TimingStats benchmark_us(PrepareFn&& prepare, KernelFn&& fn, int warmup, int rounds) {
  for (int r = 0; r < warmup; ++r) {
    prepare();
    clobber_memory();
    fn();
  }
  std::vector<double> samples_ns;
  samples_ns.reserve(static_cast<std::size_t>(rounds));
  for (int r = 0; r < rounds; ++r) {
    prepare();
    clobber_memory();
    const auto t0 = std::chrono::steady_clock::now();
    fn();
    const auto t1 = std::chrono::steady_clock::now();
    samples_ns.push_back(
        std::chrono::duration<double, std::nano>(t1 - t0).count());
  }
  std::sort(samples_ns.begin(), samples_ns.end());
  const double sum = std::accumulate(samples_ns.begin(), samples_ns.end(), 0.0);
  const std::size_t n = samples_ns.size();
  const double med = (n % 2 == 1)
      ? samples_ns[n / 2]
      : 0.5 * (samples_ns[n / 2 - 1] + samples_ns[n / 2]);
  return TimingStats{
      samples_ns.front() / 1000.0,
      med / 1000.0,
      (sum / static_cast<double>(n)) / 1000.0,
      samples_ns.back() / 1000.0,
  };
}

void print_timing(const char* label, const TimingStats& ts, std::size_t n) {
  std::printf("BENCH  %-28s : min=%8.3f  med=%8.3f  mean=%8.3f  max=%8.3f us  (%6.3f ns/elem)\n",
              label, ts.min_us, ts.med_us, ts.mean_us, ts.max_us,
              (ts.med_us * 1000.0) / static_cast<double>(n));
}

void print_diff(const char* label, const DiffStats& s) {
  std::printf("DIFF   %-28s : bit_mm=%zu  non_finite=%zu  max_ulp=%llu  max_abs=%.3e  max_rel=%.3e\n",
              label, s.bit_mismatches, s.non_finite,
              static_cast<unsigned long long>(s.max_ulp), s.max_abs, s.max_rel);
}

}  // namespace

int main(int argc, char** argv) {
  std::string oracle_dir = "oracle";
  int warmup = 5;
  int rounds = 25;
  std::uint64_t max_allowed_ulp = 0;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--oracle-dir") == 0 && i + 1 < argc) {
      oracle_dir = argv[++i];
    } else if (std::strcmp(argv[i], "--warmup") == 0 && i + 1 < argc) {
      warmup = std::max(0, std::atoi(argv[++i]));
    } else if (std::strcmp(argv[i], "--rounds") == 0 && i + 1 < argc) {
      rounds = std::max(1, std::atoi(argv[++i]));
    } else if (std::strcmp(argv[i], "--max-ulp") == 0 && i + 1 < argc) {
      max_allowed_ulp = static_cast<std::uint64_t>(std::strtoull(argv[++i], nullptr, 10));
    } else {
      std::fprintf(stderr, "Usage: %s [--oracle-dir DIR] [--warmup W] [--rounds R] [--max-ulp U]\n", argv[0]);
      return 2;
    }
  }

  pin_cpu0();

  // --- Load LJ 12-6 oracle vectors ---
  const auto lj_params = load_bin<double>(oracle_dir + "/in_lj_params.bin");
  if (lj_params.size() != 6) {
    std::fprintf(stderr, "ERROR: expected 6 LJ params, got %zu\n", lj_params.size());
    return 1;
  }
  const double cutsq = lj_params[0];
  const double lj1 = lj_params[1];
  const double lj2 = lj_params[2];
  const double lj3 = lj_params[3];
  const double lj4 = lj_params[4];
  const double offset = lj_params[5];

  const auto lj_dx = load_bin<double>(oracle_dir + "/in_lj_dx.bin");
  const auto lj_dy = load_bin<double>(oracle_dir + "/in_lj_dy.bin");
  const auto lj_dz = load_bin<double>(oracle_dir + "/in_lj_dz.bin");
  const auto ref_lj_fx = load_bin<double>(oracle_dir + "/ref_lj_fx.bin");
  const auto ref_lj_fy = load_bin<double>(oracle_dir + "/ref_lj_fy.bin");
  const auto ref_lj_fz = load_bin<double>(oracle_dir + "/ref_lj_fz.bin");
  const auto ref_lj_evdwl_vec = load_bin<double>(oracle_dir + "/ref_lj_evdwl.bin");
  if (ref_lj_evdwl_vec.size() != 1) {
    std::fprintf(stderr, "ERROR: expected 1 ref_lj_evdwl value, got %zu\n", ref_lj_evdwl_vec.size());
    return 1;
  }
  const double ref_lj_evdwl = ref_lj_evdwl_vec[0];
  const std::size_t n_lj = lj_dx.size();
  if (n_lj == 0 || lj_dy.size() != n_lj || lj_dz.size() != n_lj ||
      ref_lj_fx.size() != n_lj || ref_lj_fy.size() != n_lj || ref_lj_fz.size() != n_lj) {
    std::fprintf(stderr, "ERROR: LJ vector length mismatch\n");
    return 1;
  }

  // --- Load Velocity-Verlet oracle vectors ---
  // Note: in_vv_params.bin layout matches gen_oracle.cpp: {dtv, dtf}.
  const auto vv_params = load_bin<double>(oracle_dir + "/in_vv_params.bin");
  if (vv_params.size() != 2) {
    std::fprintf(stderr, "ERROR: expected 2 VV params, got %zu\n", vv_params.size());
    return 1;
  }
  const double dtv = vv_params[0];
  const double dtf = vv_params[1];

  const auto in_vv_x = load_bin<double>(oracle_dir + "/in_vv_x.bin");
  const auto in_vv_y = load_bin<double>(oracle_dir + "/in_vv_y.bin");
  const auto in_vv_z = load_bin<double>(oracle_dir + "/in_vv_z.bin");
  const auto in_vv_vx = load_bin<double>(oracle_dir + "/in_vv_vx.bin");
  const auto in_vv_vy = load_bin<double>(oracle_dir + "/in_vv_vy.bin");
  const auto in_vv_vz = load_bin<double>(oracle_dir + "/in_vv_vz.bin");
  const auto in_vv_fx = load_bin<double>(oracle_dir + "/in_vv_fx.bin");
  const auto in_vv_fy = load_bin<double>(oracle_dir + "/in_vv_fy.bin");
  const auto in_vv_fz = load_bin<double>(oracle_dir + "/in_vv_fz.bin");
  const auto in_vv_rmass = load_bin<double>(oracle_dir + "/in_vv_rmass.bin");
  const auto ref_vv_x = load_bin<double>(oracle_dir + "/ref_vv_x.bin");
  const auto ref_vv_y = load_bin<double>(oracle_dir + "/ref_vv_y.bin");
  const auto ref_vv_z = load_bin<double>(oracle_dir + "/ref_vv_z.bin");
  const auto ref_vv_vx = load_bin<double>(oracle_dir + "/ref_vv_vx.bin");
  const auto ref_vv_vy = load_bin<double>(oracle_dir + "/ref_vv_vy.bin");
  const auto ref_vv_vz = load_bin<double>(oracle_dir + "/ref_vv_vz.bin");
  const std::size_t n_vv = in_vv_x.size();
  if (n_vv == 0 || in_vv_y.size() != n_vv || in_vv_z.size() != n_vv ||
      in_vv_vx.size() != n_vv || in_vv_vy.size() != n_vv || in_vv_vz.size() != n_vv ||
      in_vv_fx.size() != n_vv || in_vv_fy.size() != n_vv || in_vv_fz.size() != n_vv ||
      in_vv_rmass.size() != n_vv ||
      ref_vv_x.size() != n_vv || ref_vv_y.size() != n_vv || ref_vv_z.size() != n_vv ||
      ref_vv_vx.size() != n_vv || ref_vv_vy.size() != n_vv || ref_vv_vz.size() != n_vv) {
    std::fprintf(stderr, "ERROR: VV vector length mismatch\n");
    return 1;
  }

  int fails = 0;
  auto check = [&](const char* name, bool ok) {
    std::printf("PARITY %-28s : %s\n", name, ok ? "PASS" : "FAIL");
    if (!ok) ++fails;
  };

  // --- 1. LJ 12-6 parity ---
  std::vector<double> b_fx(n_lj), b_fy(n_lj), b_fz(n_lj);
  std::vector<double> o_fx(n_lj), o_fy(n_lj), o_fz(n_lj);

  const double b_evdwl = lammps_rattle_lj_cut_f64_base(
      lj_dx.data(), n_lj, lj_dy.data(), n_lj, lj_dz.data(), n_lj,
      b_fx.data(), n_lj, b_fy.data(), n_lj, b_fz.data(), n_lj,
      cutsq, lj1, lj2, lj3, lj4, offset);
  const double o_evdwl = lammps_rattle_lj_cut_f64_opt(
      lj_dx.data(), n_lj, lj_dy.data(), n_lj, lj_dz.data(), n_lj,
      o_fx.data(), n_lj, o_fy.data(), n_lj, o_fz.data(), n_lj,
      cutsq, lj1, lj2, lj3, lj4, offset);

  const DiffStats lj_bo_f = merge_stats(
      merge_stats(compare_f64_vec(b_fx, o_fx), compare_f64_vec(b_fy, o_fy)),
      compare_f64_vec(b_fz, o_fz));
  const DiffStats lj_bo_e = compare_f64_vec({b_evdwl}, {o_evdwl});
  const DiffStats lj_br_f = merge_stats(
      merge_stats(compare_f64_vec(b_fx, ref_lj_fx), compare_f64_vec(b_fy, ref_lj_fy)),
      compare_f64_vec(b_fz, ref_lj_fz));
  const DiffStats lj_br_e = compare_f64_vec({b_evdwl}, {ref_lj_evdwl});
  const DiffStats lj_or_f = merge_stats(
      merge_stats(compare_f64_vec(o_fx, ref_lj_fx), compare_f64_vec(o_fy, ref_lj_fy)),
      compare_f64_vec(o_fz, ref_lj_fz));
  const DiffStats lj_or_e = compare_f64_vec({o_evdwl}, {ref_lj_evdwl});

  print_diff("lj_cut base==opt (f)", lj_bo_f);
  print_diff("lj_cut base==opt (evdwl)", lj_bo_e);
  print_diff("lj_cut base vs ref (f)", lj_br_f);
  print_diff("lj_cut base vs ref (evdwl)", lj_br_e);
  print_diff("lj_cut opt vs ref (f)", lj_or_f);
  print_diff("lj_cut opt vs ref (evdwl)", lj_or_e);

  check("lj_cut base==opt (0 ULP)", lj_bo_f.bit_mismatches == 0 && lj_bo_e.bit_mismatches == 0);
  check("lj_cut base vs ref", lj_br_f.non_finite == 0 && lj_br_e.non_finite == 0 &&
                                lj_br_f.max_ulp <= max_allowed_ulp &&
                                lj_br_e.max_ulp <= max_allowed_ulp);
  check("lj_cut opt vs ref", lj_or_f.non_finite == 0 && lj_or_e.non_finite == 0 &&
                               lj_or_f.max_ulp <= max_allowed_ulp &&
                               lj_or_e.max_ulp <= max_allowed_ulp);
  std::printf("HASH   lj_cut opt fx/fy/fz/evdwl    : 0x%016llx 0x%016llx 0x%016llx 0x%016llx\n",
              static_cast<unsigned long long>(fnv1a_vec(o_fx)),
              static_cast<unsigned long long>(fnv1a_vec(o_fy)),
              static_cast<unsigned long long>(fnv1a_vec(o_fz)),
              static_cast<unsigned long long>(fnv1a_bytes(&o_evdwl, sizeof(o_evdwl))));

  // --- 2. Velocity-Verlet initial_integrate parity ---
  std::vector<double> bx = in_vv_x, by = in_vv_y, bz = in_vv_z;
  std::vector<double> bvx = in_vv_vx, bvy = in_vv_vy, bvz = in_vv_vz;
  std::vector<double> ox = in_vv_x, oy = in_vv_y, oz = in_vv_z;
  std::vector<double> ovx = in_vv_vx, ovy = in_vv_vy, ovz = in_vv_vz;

  lammps_rattle_vv_init_integ_f64_base(
      bx.data(), n_vv, by.data(), n_vv, bz.data(), n_vv,
      bvx.data(), n_vv, bvy.data(), n_vv, bvz.data(), n_vv,
      in_vv_fx.data(), n_vv, in_vv_fy.data(), n_vv, in_vv_fz.data(), n_vv,
      in_vv_rmass.data(), n_vv, dtf, dtv);
  lammps_rattle_vv_init_integ_f64_opt(
      ox.data(), n_vv, oy.data(), n_vv, oz.data(), n_vv,
      ovx.data(), n_vv, ovy.data(), n_vv, ovz.data(), n_vv,
      in_vv_fx.data(), n_vv, in_vv_fy.data(), n_vv, in_vv_fz.data(), n_vv,
      in_vv_rmass.data(), n_vv, dtf, dtv);

  auto merge6 = [](const DiffStats& a, const DiffStats& b, const DiffStats& c,
                   const DiffStats& d, const DiffStats& e, const DiffStats& f) {
    return merge_stats(merge_stats(merge_stats(a, b), c),
                       merge_stats(merge_stats(d, e), f));
  };

  const DiffStats vv_bo = merge6(
      compare_f64_vec(bx, ox), compare_f64_vec(by, oy), compare_f64_vec(bz, oz),
      compare_f64_vec(bvx, ovx), compare_f64_vec(bvy, ovy), compare_f64_vec(bvz, ovz));
  const DiffStats vv_br = merge6(
      compare_f64_vec(bx, ref_vv_x), compare_f64_vec(by, ref_vv_y), compare_f64_vec(bz, ref_vv_z),
      compare_f64_vec(bvx, ref_vv_vx), compare_f64_vec(bvy, ref_vv_vy), compare_f64_vec(bvz, ref_vv_vz));
  const DiffStats vv_or = merge6(
      compare_f64_vec(ox, ref_vv_x), compare_f64_vec(oy, ref_vv_y), compare_f64_vec(oz, ref_vv_z),
      compare_f64_vec(ovx, ref_vv_vx), compare_f64_vec(ovy, ref_vv_vy), compare_f64_vec(ovz, ref_vv_vz));

  print_diff("vv_init_integ base==opt", vv_bo);
  print_diff("vv_init_integ base vs ref", vv_br);
  print_diff("vv_init_integ opt vs ref", vv_or);

  check("vv_init_integ base==opt (0 ULP)", vv_bo.bit_mismatches == 0);
  check("vv_init_integ base vs ref", vv_br.non_finite == 0 && vv_br.max_ulp <= max_allowed_ulp);
  check("vv_init_integ opt vs ref", vv_or.non_finite == 0 && vv_or.max_ulp <= max_allowed_ulp);
  std::printf("HASH   vv_init_integ opt x/y/z      : 0x%016llx 0x%016llx 0x%016llx\n",
              static_cast<unsigned long long>(fnv1a_vec(ox)),
              static_cast<unsigned long long>(fnv1a_vec(oy)),
              static_cast<unsigned long long>(fnv1a_vec(oz)));
  std::printf("HASH   vv_init_integ opt vx/vy/vz   : 0x%016llx 0x%016llx 0x%016llx\n",
              static_cast<unsigned long long>(fnv1a_vec(ovx)),
              static_cast<unsigned long long>(fnv1a_vec(ovy)),
              static_cast<unsigned long long>(fnv1a_vec(ovz)));

  // --- 3. Pinned CPU-0 benchmarks ---
  std::printf("\n=== Pinned CPU-0 Benchmarks (warmup=%d, rounds=%d) ===\n", warmup, rounds);
  volatile double sink_evdwl = 0.0;

  const auto lj_base_ts = benchmark_us(
      []() {},
      [&]() {
        sink_evdwl = lammps_rattle_lj_cut_f64_base(
            lj_dx.data(), n_lj, lj_dy.data(), n_lj, lj_dz.data(), n_lj,
            b_fx.data(), n_lj, b_fy.data(), n_lj, b_fz.data(), n_lj,
            cutsq, lj1, lj2, lj3, lj4, offset);
        do_not_optimize_ptr(b_fx.data());
        do_not_optimize_ptr(b_fy.data());
        do_not_optimize_ptr(b_fz.data());
      },
      warmup, rounds);
  const auto lj_opt_ts = benchmark_us(
      []() {},
      [&]() {
        sink_evdwl = lammps_rattle_lj_cut_f64_opt(
            lj_dx.data(), n_lj, lj_dy.data(), n_lj, lj_dz.data(), n_lj,
            o_fx.data(), n_lj, o_fy.data(), n_lj, o_fz.data(), n_lj,
            cutsq, lj1, lj2, lj3, lj4, offset);
        do_not_optimize_ptr(o_fx.data());
        do_not_optimize_ptr(o_fy.data());
        do_not_optimize_ptr(o_fz.data());
      },
      warmup, rounds);
  (void)sink_evdwl;

  auto reset_vv = [&](std::vector<double>& x, std::vector<double>& y, std::vector<double>& z,
                      std::vector<double>& vx, std::vector<double>& vy, std::vector<double>& vz) {
    std::copy(in_vv_x.begin(), in_vv_x.end(), x.begin());
    std::copy(in_vv_y.begin(), in_vv_y.end(), y.begin());
    std::copy(in_vv_z.begin(), in_vv_z.end(), z.begin());
    std::copy(in_vv_vx.begin(), in_vv_vx.end(), vx.begin());
    std::copy(in_vv_vy.begin(), in_vv_vy.end(), vy.begin());
    std::copy(in_vv_vz.begin(), in_vv_vz.end(), vz.begin());
  };

  const auto vv_base_ts = benchmark_us(
      [&]() { reset_vv(bx, by, bz, bvx, bvy, bvz); },
      [&]() {
        lammps_rattle_vv_init_integ_f64_base(
            bx.data(), n_vv, by.data(), n_vv, bz.data(), n_vv,
            bvx.data(), n_vv, bvy.data(), n_vv, bvz.data(), n_vv,
            in_vv_fx.data(), n_vv, in_vv_fy.data(), n_vv, in_vv_fz.data(), n_vv,
            in_vv_rmass.data(), n_vv, dtf, dtv);
        do_not_optimize_ptr(bx.data());
        do_not_optimize_ptr(bvx.data());
      },
      warmup, rounds);
  const auto vv_opt_ts = benchmark_us(
      [&]() { reset_vv(ox, oy, oz, ovx, ovy, ovz); },
      [&]() {
        lammps_rattle_vv_init_integ_f64_opt(
            ox.data(), n_vv, oy.data(), n_vv, oz.data(), n_vv,
            ovx.data(), n_vv, ovy.data(), n_vv, ovz.data(), n_vv,
            in_vv_fx.data(), n_vv, in_vv_fy.data(), n_vv, in_vv_fz.data(), n_vv,
            in_vv_rmass.data(), n_vv, dtf, dtv);
        do_not_optimize_ptr(ox.data());
        do_not_optimize_ptr(ovx.data());
      },
      warmup, rounds);

  print_timing("lj_cut_f64_base", lj_base_ts, n_lj);
  print_timing("lj_cut_f64_opt", lj_opt_ts, n_lj);
  std::printf("SPEED  lj_cut_f64 base/opt          : %.3fx\n",
              lj_opt_ts.med_us > 0.0 ? (lj_base_ts.med_us / lj_opt_ts.med_us) : 0.0);

  print_timing("vv_init_integ_f64_base", vv_base_ts, n_vv);
  print_timing("vv_init_integ_f64_opt", vv_opt_ts, n_vv);
  std::printf("SPEED  vv_init_integ_f64 base/opt   : %.3fx\n",
              vv_opt_ts.med_us > 0.0 ? (vv_base_ts.med_us / vv_opt_ts.med_us) : 0.0);

  std::printf("\nSUMMARY: %s (%d failures)\n", fails == 0 ? "PASS" : "FAIL", fails);
  return fails == 0 ? 0 : 1;
}
