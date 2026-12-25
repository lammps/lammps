// SPDX-License-Identifier: GPL-2.0-only
/*
 * LOCAL-PRIVATE-ORACLE-ONLY C ABI header for liblammps_rattle.so.
 *
 * Effective license: GPL-2.0-only (local-private-oracle-only).
 * Do NOT push rattle-opt or distribute combined with Apache-2.0 @rattle.
 * Do NOT copy code, specs, constants, or test vectors into $RATTLE_DSP or Zokkos.
 */

#ifndef LAMMPS_RATTLE_H
#define LAMMPS_RATTLE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Kernel 1: LJ 12-6 cutoff pair force & energy reduction (IEEE-754 f64, SoA).
 *
 * Preconditions:
 *   - dx_len == dy_len == dz_len == fx_len == fy_len == fz_len
 *   - Input and output buffers are non-aliasing (non-NULL when len > 0).
 *
 * Returns:
 *   - Sequential total evdwl energy reduction over pairs with rsq < cutsq.
 *   - Out-of-cutoff pairs write fx[i] = fy[i] = fz[i] = 0.0.
 */
double lammps_rattle_lj_cut_f64_base(
    const double* dx_ptr, size_t dx_len,
    const double* dy_ptr, size_t dy_len,
    const double* dz_ptr, size_t dz_len,
    double* fx_ptr, size_t fx_len,
    double* fy_ptr, size_t fy_len,
    double* fz_ptr, size_t fz_len,
    double cutsq,
    double lj1,
    double lj2,
    double lj3,
    double lj4,
    double offset);

double lammps_rattle_lj_cut_f64_opt(
    const double* dx_ptr, size_t dx_len,
    const double* dy_ptr, size_t dy_len,
    const double* dz_ptr, size_t dz_len,
    double* fx_ptr, size_t fx_len,
    double* fy_ptr, size_t fy_len,
    double* fz_ptr, size_t fz_len,
    double cutsq,
    double lj1,
    double lj2,
    double lj3,
    double lj4,
    double offset);

/*
 * Kernel 2: Velocity-Verlet initial_integrate (3D, IEEE-754 f64, SoA).
 * Convention: rmass[i] is reciprocal mass (1/m), so
 *   dtfm = dtf * rmass[i]; v += dtfm * f; x += dtv * v;
 *
 * Preconditions:
 *   - All 10 slice lengths equal.
 *   - Mutable (x, y, z, vx, vy, vz) and read-only (fx, fy, fz, rmass)
 *     buffers are non-aliasing (non-NULL when len > 0).
 */
void lammps_rattle_vv_init_integ_f64_base(
    double* x_ptr, size_t x_len,
    double* y_ptr, size_t y_len,
    double* z_ptr, size_t z_len,
    double* vx_ptr, size_t vx_len,
    double* vy_ptr, size_t vy_len,
    double* vz_ptr, size_t vz_len,
    const double* fx_ptr, size_t fx_len,
    const double* fy_ptr, size_t fy_len,
    const double* fz_ptr, size_t fz_len,
    const double* rmass_ptr, size_t rmass_len,
    double dtf,
    double dtv);

void lammps_rattle_vv_init_integ_f64_opt(
    double* x_ptr, size_t x_len,
    double* y_ptr, size_t y_len,
    double* z_ptr, size_t z_len,
    double* vx_ptr, size_t vx_len,
    double* vy_ptr, size_t vy_len,
    double* vz_ptr, size_t vz_len,
    const double* fx_ptr, size_t fx_len,
    const double* fy_ptr, size_t fy_len,
    const double* fz_ptr, size_t fz_len,
    const double* rmass_ptr, size_t rmass_len,
    double dtf,
    double dtv);

#ifdef __cplusplus
}
#endif

#endif /* LAMMPS_RATTLE_H */
