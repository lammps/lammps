// SPDX-License-Identifier: GPL-2.0-only
/*
 * Local-private-oracle-only reference generator & pinned CPU-0 baseline
 * for LAMMPS Kokkos benchmark target kernels:
 *   1) LJ 12-6 cutoff pair force & energy (f64, N = 65536 neighbor pairs)
 *   2) Velocity-Verlet initial_integrate (f64, N = 65536 atoms, 3D)
 *
 * Effective license: GPL-2.0-only (local-private-oracle-only).
 * Do NOT push rattle-opt or distribute combined with Apache-2.0 @rattle.
 * Do NOT copy code, constants, or test vectors into $RATTLE_DSP/proofs/dsp_core/.
 *
 * Build:
 *   g++ -O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off \
 *       -Wall -Wextra -Werror gen_oracle.cpp -o gen_oracle
 * Run:
 *   taskset -c 0 ./gen_oracle <output_dir>
 */

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr std::size_t kN = 65536;
constexpr int kWarmupRounds = 5;
constexpr int kBenchRounds = 25;

// LJ 12-6 cutoff constants (sigma = 1.0, epsilon = 1.0, cut = 2.5)
constexpr double kCutSq = 6.25;
constexpr double kLj1 = 48.0;
constexpr double kLj2 = 24.0;
constexpr double kLj3 = 4.0;
constexpr double kLj4 = 4.0;

// Velocity-Verlet constants (units lj, ftm2v = 1.0)
constexpr double kDt = 0.005;
constexpr double kDtv = kDt;
constexpr double kDtf = 0.5 * kDt;

// Deterministic SplitMix64 PRNG
struct SplitMix64 {
  std::uint64_t state;
  explicit constexpr SplitMix64(std::uint64_t seed) : state(seed) {}

  std::uint64_t next_u64() {
    std::uint64_t z = (state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }

  // Uniform double in [0, 1)
  double next_unit() {
    return static_cast<double>(next_u64() >> 11) * 0x1.0p-53;
  }

  double next_range(double lo, double hi) {
    return lo + (hi - lo) * next_unit();
  }
};

std::uint64_t fnv1a_64(const void* data, std::size_t bytes) {
  const auto* p = static_cast<const std::uint8_t*>(data);
  std::uint64_t h = 0xcbf29ce484222325ULL;
  for (std::size_t i = 0; i < bytes; ++i) {
    h ^= static_cast<std::uint64_t>(p[i]);
    h *= 0x100000001b3ULL;
  }
  return h;
}

template <typename T>
std::uint64_t fnv1a_vec(const std::vector<T>& v) {
  return fnv1a_64(v.data(), v.size() * sizeof(T));
}

template <typename T>
void write_bin(const std::filesystem::path& path, const T* data, std::size_t count) {
  std::ofstream ofs(path, std::ios::binary | std::ios::trunc);
  if (!ofs) {
    throw std::runtime_error("Failed to open for writing: " + path.string());
  }
  ofs.write(reinterpret_cast<const char*>(data),
            static_cast<std::streamsize>(count * sizeof(T)));
  if (!ofs) {
    throw std::runtime_error("Failed to write: " + path.string());
  }
}

inline void do_not_optimize_ptr(const void* p) {
  asm volatile("" : : "r"(p) : "memory");
}

inline void clobber_memory() {
  asm volatile("" : : : "memory");
}

struct Stats {
  double min_us;
  double med_us;
  double mean_us;
  double max_us;
};

Stats summarize_ns(std::vector<double> samples_ns) {
  std::sort(samples_ns.begin(), samples_ns.end());
  const double sum = std::accumulate(samples_ns.begin(), samples_ns.end(), 0.0);
  const std::size_t n = samples_ns.size();
  const double med = (n % 2 == 1)
      ? samples_ns[n / 2]
      : 0.5 * (samples_ns[n / 2 - 1] + samples_ns[n / 2]);
  return Stats{
      samples_ns.front() / 1000.0,
      med / 1000.0,
      (sum / static_cast<double>(n)) / 1000.0,
      samples_ns.back() / 1000.0,
  };
}

// Kernel 1: Unmodified LAMMPS LJ 12-6 cutoff force & energy formula (unfused IEEE-754 f64)
// Matches src/pair_lj_cut.cpp lines 115-131 (with factor_lj = 1.0, newton_pair = 0 per-pair output)
double kernel_lj_cut(const double* __restrict dx,
                     const double* __restrict dy,
                     const double* __restrict dz,
                     double* __restrict fx,
                     double* __restrict fy,
                     double* __restrict fz,
                     std::size_t n,
                     double cutsq,
                     double lj1,
                     double lj2,
                     double lj3,
                     double lj4,
                     double offset,
                     std::size_t* inside_count = nullptr) {
  double evdwl_total = 0.0;
  std::size_t hits = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const double delx = dx[i];
    const double dely = dy[i];
    const double delz = dz[i];
    const double rsq = delx * delx + dely * dely + delz * delz;
    if (rsq < cutsq) {
      const double r2inv = 1.0 / rsq;
      const double r6inv = r2inv * r2inv * r2inv;
      const double forcelj = r6inv * (lj1 * r6inv - lj2);
      const double fpair = forcelj * r2inv;
      fx[i] = delx * fpair;
      fy[i] = dely * fpair;
      fz[i] = delz * fpair;
      const double evdwl = r6inv * (lj3 * r6inv - lj4) - offset;
      evdwl_total += evdwl;
      ++hits;
    } else {
      fx[i] = 0.0;
      fy[i] = 0.0;
      fz[i] = 0.0;
    }
  }
  if (inside_count != nullptr) {
    *inside_count = hits;
  }
  return evdwl_total;
}

// Kernel 2: Velocity-Verlet initial_integrate (3D, f64, reciprocal mass rmass = 1/m)
// Per target spec: v += dtf * rmass * f; x += dtv * v
void kernel_vv_initial_integrate(double* __restrict x,
                                 double* __restrict y,
                                 double* __restrict z,
                                 double* __restrict vx,
                                 double* __restrict vy,
                                 double* __restrict vz,
                                 const double* __restrict fx,
                                 const double* __restrict fy,
                                 const double* __restrict fz,
                                 const double* __restrict rmass,
                                 std::size_t n,
                                 double dtf,
                                 double dtv) {
  for (std::size_t i = 0; i < n; ++i) {
    const double dtfm = dtf * rmass[i];
    const double nvx = vx[i] + dtfm * fx[i];
    const double nvy = vy[i] + dtfm * fy[i];
    const double nvz = vz[i] + dtfm * fz[i];
    vx[i] = nvx;
    vy[i] = nvy;
    vz[i] = nvz;
    x[i] = x[i] + dtv * nvx;
    y[i] = y[i] + dtv * nvy;
    z[i] = z[i] + dtv * nvz;
  }
}

template <typename T>
void check_finite(const std::vector<T>& v, const char* name) {
  for (std::size_t i = 0; i < v.size(); ++i) {
    if (!std::isfinite(v[i])) {
      throw std::runtime_error(std::string("Non-finite value in ") + name +
                               " at index " + std::to_string(i));
    }
  }
}

std::string hex64(std::uint64_t x) {
  std::ostringstream oss;
  oss << "0x" << std::hex << std::setfill('0') << std::setw(16) << x;
  return oss.str();
}

std::string hex_bits(double d) {
  std::uint64_t bits = 0;
  std::memcpy(&bits, &d, sizeof(bits));
  return hex64(bits);
}

}  // namespace

int main(int argc, char** argv) {
  try {
    const std::filesystem::path out_dir = (argc >= 2) ? argv[1] : ".";
    std::filesystem::create_directories(out_dir);

    const double inv_cutsq = 1.0 / kCutSq;
    const double kOffset = 4.0 * (std::pow(inv_cutsq, 6.0) - std::pow(inv_cutsq, 3.0));

    // --- 1. Generate deterministic LJ 12-6 pair inputs ---
    SplitMix64 rng_lj(0x4C414D4D50534C4AULL);  // "LAMMPSLJ"
    std::vector<double> dx(kN), dy(kN), dz(kN);
    constexpr double kTwoPi = 6.283185307179586476925286766559;
    for (std::size_t i = 0; i < kN; ++i) {
      // ~87.5% inside cutoff (r in [0.85, 2.49]), ~12.5% outside (r in [2.51, 3.20])
      const double sel = rng_lj.next_unit();
      double r = 0.0;
      if (sel < 0.875) {
        r = rng_lj.next_range(0.85, 2.49);
      } else {
        r = rng_lj.next_range(2.51, 3.20);
      }
      const double cos_theta = rng_lj.next_range(-1.0, 1.0);
      const double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));
      const double phi = rng_lj.next_range(0.0, kTwoPi);
      dx[i] = r * sin_theta * std::cos(phi);
      dy[i] = r * sin_theta * std::sin(phi);
      dz[i] = r * cos_theta;
    }

    std::vector<double> ref_lj_fx(kN, 0.0), ref_lj_fy(kN, 0.0), ref_lj_fz(kN, 0.0);
    std::size_t inside_hits = 0;
    const double ref_evdwl = kernel_lj_cut(
        dx.data(), dy.data(), dz.data(),
        ref_lj_fx.data(), ref_lj_fy.data(), ref_lj_fz.data(),
        kN, kCutSq, kLj1, kLj2, kLj3, kLj4, kOffset, &inside_hits);

    check_finite(dx, "in_lj_dx");
    check_finite(dy, "in_lj_dy");
    check_finite(dz, "in_lj_dz");
    check_finite(ref_lj_fx, "ref_lj_fx");
    check_finite(ref_lj_fy, "ref_lj_fy");
    check_finite(ref_lj_fz, "ref_lj_fz");
    if (!std::isfinite(ref_evdwl)) {
      throw std::runtime_error("Non-finite ref_lj_evdwl");
    }

    const std::array<double, 6> lj_params = {kCutSq, kLj1, kLj2, kLj3, kLj4, kOffset};

    // --- 2. Generate deterministic Velocity-Verlet atom inputs ---
    SplitMix64 rng_vv(0x4C414D4D50535656ULL);  // "LAMMPSVV"
    std::vector<double> in_vv_x(kN), in_vv_y(kN), in_vv_z(kN);
    std::vector<double> in_vv_vx(kN), in_vv_vy(kN), in_vv_vz(kN);
    std::vector<double> in_vv_fx(kN), in_vv_fy(kN), in_vv_fz(kN);
    std::vector<double> in_vv_rmass(kN);
    for (std::size_t i = 0; i < kN; ++i) {
      in_vv_x[i] = rng_vv.next_range(-50.0, 50.0);
      in_vv_y[i] = rng_vv.next_range(-50.0, 50.0);
      in_vv_z[i] = rng_vv.next_range(-50.0, 50.0);
      in_vv_vx[i] = rng_vv.next_range(-2.0, 2.0);
      in_vv_vy[i] = rng_vv.next_range(-2.0, 2.0);
      in_vv_vz[i] = rng_vv.next_range(-2.0, 2.0);
      in_vv_fx[i] = rng_vv.next_range(-5.0, 5.0);
      in_vv_fy[i] = rng_vv.next_range(-5.0, 5.0);
      in_vv_fz[i] = rng_vv.next_range(-5.0, 5.0);
      in_vv_rmass[i] = rng_vv.next_range(0.5, 2.0);
    }

    std::vector<double> ref_vv_x = in_vv_x;
    std::vector<double> ref_vv_y = in_vv_y;
    std::vector<double> ref_vv_z = in_vv_z;
    std::vector<double> ref_vv_vx = in_vv_vx;
    std::vector<double> ref_vv_vy = in_vv_vy;
    std::vector<double> ref_vv_vz = in_vv_vz;

    kernel_vv_initial_integrate(
        ref_vv_x.data(), ref_vv_y.data(), ref_vv_z.data(),
        ref_vv_vx.data(), ref_vv_vy.data(), ref_vv_vz.data(),
        in_vv_fx.data(), in_vv_fy.data(), in_vv_fz.data(),
        in_vv_rmass.data(), kN, kDtf, kDtv);

    check_finite(ref_vv_x, "ref_vv_x");
    check_finite(ref_vv_y, "ref_vv_y");
    check_finite(ref_vv_z, "ref_vv_z");
    check_finite(ref_vv_vx, "ref_vv_vx");
    check_finite(ref_vv_vy, "ref_vv_vy");
    check_finite(ref_vv_vz, "ref_vv_vz");

    const std::array<double, 2> vv_params = {kDtv, kDtf};

    // --- 3. Write deterministic binary files ---
    write_bin(out_dir / "in_lj_params.bin", lj_params.data(), lj_params.size());
    write_bin(out_dir / "in_lj_dx.bin", dx.data(), kN);
    write_bin(out_dir / "in_lj_dy.bin", dy.data(), kN);
    write_bin(out_dir / "in_lj_dz.bin", dz.data(), kN);
    write_bin(out_dir / "ref_lj_fx.bin", ref_lj_fx.data(), kN);
    write_bin(out_dir / "ref_lj_fy.bin", ref_lj_fy.data(), kN);
    write_bin(out_dir / "ref_lj_fz.bin", ref_lj_fz.data(), kN);
    write_bin(out_dir / "ref_lj_evdwl.bin", &ref_evdwl, 1);

    write_bin(out_dir / "in_vv_params.bin", vv_params.data(), vv_params.size());
    write_bin(out_dir / "in_vv_x.bin", in_vv_x.data(), kN);
    write_bin(out_dir / "in_vv_y.bin", in_vv_y.data(), kN);
    write_bin(out_dir / "in_vv_z.bin", in_vv_z.data(), kN);
    write_bin(out_dir / "in_vv_vx.bin", in_vv_vx.data(), kN);
    write_bin(out_dir / "in_vv_vy.bin", in_vv_vy.data(), kN);
    write_bin(out_dir / "in_vv_vz.bin", in_vv_vz.data(), kN);
    write_bin(out_dir / "in_vv_fx.bin", in_vv_fx.data(), kN);
    write_bin(out_dir / "in_vv_fy.bin", in_vv_fy.data(), kN);
    write_bin(out_dir / "in_vv_fz.bin", in_vv_fz.data(), kN);
    write_bin(out_dir / "in_vv_rmass.bin", in_vv_rmass.data(), kN);
    write_bin(out_dir / "ref_vv_x.bin", ref_vv_x.data(), kN);
    write_bin(out_dir / "ref_vv_y.bin", ref_vv_y.data(), kN);
    write_bin(out_dir / "ref_vv_z.bin", ref_vv_z.data(), kN);
    write_bin(out_dir / "ref_vv_vx.bin", ref_vv_vx.data(), kN);
    write_bin(out_dir / "ref_vv_vy.bin", ref_vv_vy.data(), kN);
    write_bin(out_dir / "ref_vv_vz.bin", ref_vv_vz.data(), kN);

    // --- 4. Pinned CPU-0 benchmark (warmup + 25 rounds) ---
    using Clock = std::chrono::steady_clock;

    std::vector<double> work_fx(kN), work_fy(kN), work_fz(kN);
    volatile double sink_evdwl = 0.0;
    for (int r = 0; r < kWarmupRounds; ++r) {
      clobber_memory();
      sink_evdwl = kernel_lj_cut(
          dx.data(), dy.data(), dz.data(),
          work_fx.data(), work_fy.data(), work_fz.data(),
          kN, kCutSq, kLj1, kLj2, kLj3, kLj4, kOffset);
      do_not_optimize_ptr(work_fx.data());
      do_not_optimize_ptr(work_fy.data());
      do_not_optimize_ptr(work_fz.data());
    }

    std::vector<double> lj_samples_ns;
    lj_samples_ns.reserve(kBenchRounds);
    double last_evdwl = 0.0;
    for (int r = 0; r < kBenchRounds; ++r) {
      clobber_memory();
      const auto t0 = Clock::now();
      last_evdwl = kernel_lj_cut(
          dx.data(), dy.data(), dz.data(),
          work_fx.data(), work_fy.data(), work_fz.data(),
          kN, kCutSq, kLj1, kLj2, kLj3, kLj4, kOffset);
      const auto t1 = Clock::now();
      do_not_optimize_ptr(work_fx.data());
      do_not_optimize_ptr(work_fy.data());
      do_not_optimize_ptr(work_fz.data());
      sink_evdwl = last_evdwl;
      lj_samples_ns.push_back(
          static_cast<double>(std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()));
    }
    (void)sink_evdwl;

    // Determinism check for LJ
    if (std::memcmp(&last_evdwl, &ref_evdwl, sizeof(double)) != 0 ||
        std::memcmp(work_fx.data(), ref_lj_fx.data(), kN * sizeof(double)) != 0 ||
        std::memcmp(work_fy.data(), ref_lj_fy.data(), kN * sizeof(double)) != 0 ||
        std::memcmp(work_fz.data(), ref_lj_fz.data(), kN * sizeof(double)) != 0) {
      throw std::runtime_error("LJ determinism mismatch!");
    }

    std::vector<double> wx(kN), wy(kN), wz(kN), wvx(kN), wvy(kN), wvz(kN);
    auto reset_vv = [&]() {
      std::copy(in_vv_x.begin(), in_vv_x.end(), wx.begin());
      std::copy(in_vv_y.begin(), in_vv_y.end(), wy.begin());
      std::copy(in_vv_z.begin(), in_vv_z.end(), wz.begin());
      std::copy(in_vv_vx.begin(), in_vv_vx.end(), wvx.begin());
      std::copy(in_vv_vy.begin(), in_vv_vy.end(), wvy.begin());
      std::copy(in_vv_vz.begin(), in_vv_vz.end(), wvz.begin());
    };

    for (int r = 0; r < kWarmupRounds; ++r) {
      reset_vv();
      clobber_memory();
      kernel_vv_initial_integrate(
          wx.data(), wy.data(), wz.data(),
          wvx.data(), wvy.data(), wvz.data(),
          in_vv_fx.data(), in_vv_fy.data(), in_vv_fz.data(),
          in_vv_rmass.data(), kN, kDtf, kDtv);
      do_not_optimize_ptr(wx.data());
      do_not_optimize_ptr(wvx.data());
    }

    std::vector<double> vv_samples_ns;
    vv_samples_ns.reserve(kBenchRounds);
    for (int r = 0; r < kBenchRounds; ++r) {
      reset_vv();
      clobber_memory();
      const auto t0 = Clock::now();
      kernel_vv_initial_integrate(
          wx.data(), wy.data(), wz.data(),
          wvx.data(), wvy.data(), wvz.data(),
          in_vv_fx.data(), in_vv_fy.data(), in_vv_fz.data(),
          in_vv_rmass.data(), kN, kDtf, kDtv);
      const auto t1 = Clock::now();
      do_not_optimize_ptr(wx.data());
      do_not_optimize_ptr(wy.data());
      do_not_optimize_ptr(wz.data());
      do_not_optimize_ptr(wvx.data());
      do_not_optimize_ptr(wvy.data());
      do_not_optimize_ptr(wvz.data());
      vv_samples_ns.push_back(
          static_cast<double>(std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()));
    }

    // Determinism check for VV
    if (std::memcmp(wx.data(), ref_vv_x.data(), kN * sizeof(double)) != 0 ||
        std::memcmp(wy.data(), ref_vv_y.data(), kN * sizeof(double)) != 0 ||
        std::memcmp(wz.data(), ref_vv_z.data(), kN * sizeof(double)) != 0 ||
        std::memcmp(wvx.data(), ref_vv_vx.data(), kN * sizeof(double)) != 0 ||
        std::memcmp(wvy.data(), ref_vv_vy.data(), kN * sizeof(double)) != 0 ||
        std::memcmp(wvz.data(), ref_vv_vz.data(), kN * sizeof(double)) != 0) {
      throw std::runtime_error("VV determinism mismatch!");
    }

    const Stats lj_stats = summarize_ns(lj_samples_ns);
    const Stats vv_stats = summarize_ns(vv_samples_ns);

    // --- 5. Print report ---
    std::cout << std::setprecision(17);
    std::cout << "=== LAMMPS Oracle Summary (N = " << kN << ", rounds = " << kBenchRounds
              << ", warmup = " << kWarmupRounds << ") ===\n";
    std::cout << "lj_cut_params: cutsq=" << kCutSq << " lj1=" << kLj1 << " lj2=" << kLj2
              << " lj3=" << kLj3 << " lj4=" << kLj4 << " offset=" << kOffset
              << " (bits=" << hex_bits(kOffset) << ")\n";
    std::cout << "lj_inside_cutoff: " << inside_hits << " / " << kN
              << " (" << std::setprecision(4) << (100.0 * static_cast<double>(inside_hits) / static_cast<double>(kN))
              << "%)\n";
    std::cout << std::setprecision(17);
    std::cout << "ref_lj_evdwl: " << ref_evdwl << " (bits=" << hex_bits(ref_evdwl) << ")\n";
    std::cout << "vv_params: dtv=" << kDtv << " dtf=" << kDtf << "\n\n";

    std::cout << "=== FNV-1a 64-bit Hashes ===\n";
    std::cout << "in_lj_params.bin  : " << hex64(fnv1a_64(lj_params.data(), sizeof(lj_params))) << "\n";
    std::cout << "in_lj_dx.bin      : " << hex64(fnv1a_vec(dx)) << "\n";
    std::cout << "in_lj_dy.bin      : " << hex64(fnv1a_vec(dy)) << "\n";
    std::cout << "in_lj_dz.bin      : " << hex64(fnv1a_vec(dz)) << "\n";
    std::cout << "ref_lj_fx.bin     : " << hex64(fnv1a_vec(ref_lj_fx)) << "\n";
    std::cout << "ref_lj_fy.bin     : " << hex64(fnv1a_vec(ref_lj_fy)) << "\n";
    std::cout << "ref_lj_fz.bin     : " << hex64(fnv1a_vec(ref_lj_fz)) << "\n";
    std::cout << "ref_lj_evdwl.bin  : " << hex64(fnv1a_64(&ref_evdwl, sizeof(ref_evdwl))) << "\n";
    std::cout << "in_vv_params.bin  : " << hex64(fnv1a_64(vv_params.data(), sizeof(vv_params))) << "\n";
    std::cout << "in_vv_x.bin       : " << hex64(fnv1a_vec(in_vv_x)) << "\n";
    std::cout << "in_vv_y.bin       : " << hex64(fnv1a_vec(in_vv_y)) << "\n";
    std::cout << "in_vv_z.bin       : " << hex64(fnv1a_vec(in_vv_z)) << "\n";
    std::cout << "in_vv_vx.bin      : " << hex64(fnv1a_vec(in_vv_vx)) << "\n";
    std::cout << "in_vv_vy.bin      : " << hex64(fnv1a_vec(in_vv_vy)) << "\n";
    std::cout << "in_vv_vz.bin      : " << hex64(fnv1a_vec(in_vv_vz)) << "\n";
    std::cout << "in_vv_fx.bin      : " << hex64(fnv1a_vec(in_vv_fx)) << "\n";
    std::cout << "in_vv_fy.bin      : " << hex64(fnv1a_vec(in_vv_fy)) << "\n";
    std::cout << "in_vv_fz.bin      : " << hex64(fnv1a_vec(in_vv_fz)) << "\n";
    std::cout << "in_vv_rmass.bin   : " << hex64(fnv1a_vec(in_vv_rmass)) << "\n";
    std::cout << "ref_vv_x.bin      : " << hex64(fnv1a_vec(ref_vv_x)) << "\n";
    std::cout << "ref_vv_y.bin      : " << hex64(fnv1a_vec(ref_vv_y)) << "\n";
    std::cout << "ref_vv_z.bin      : " << hex64(fnv1a_vec(ref_vv_z)) << "\n";
    std::cout << "ref_vv_vx.bin     : " << hex64(fnv1a_vec(ref_vv_vx)) << "\n";
    std::cout << "ref_vv_vy.bin     : " << hex64(fnv1a_vec(ref_vv_vy)) << "\n";
    std::cout << "ref_vv_vz.bin     : " << hex64(fnv1a_vec(ref_vv_vz)) << "\n\n";

    std::cout << std::fixed << std::setprecision(3);
    std::cout << "=== Pinned CPU-0 Shipped Baseline Timings (us) ===\n";
    std::cout << "lj_cut_f64        : min=" << lj_stats.min_us
              << "  median=" << lj_stats.med_us
              << "  mean=" << lj_stats.mean_us
              << "  max=" << lj_stats.max_us
              << "  (" << (lj_stats.med_us * 1000.0 / static_cast<double>(kN)) << " ns/pair)\n";
    std::cout << "vv_init_integ_f64 : min=" << vv_stats.min_us
              << "  median=" << vv_stats.med_us
              << "  mean=" << vv_stats.mean_us
              << "  max=" << vv_stats.max_us
              << "  (" << (vv_stats.med_us * 1000.0 / static_cast<double>(kN)) << " ns/atom)\n";
    std::cout << "determinism_check : PASS\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << "\n";
    return 1;
  }
}
