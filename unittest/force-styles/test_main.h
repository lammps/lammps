/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/ Sandia National Laboratories
   LAMMPS Development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#ifndef TEST_MAIN_H
#define TEST_MAIN_H

#include "pointers.h"

#include "gtest/gtest.h"
#include "test_config.h"

#include <cmath>
#include <functional>
#include <string>
#include <vector>

extern TestConfig test_config;
extern bool print_stats;
extern bool verbose;
extern std::string INPUT_FOLDER;

// convenience method to write out common entries
void write_yaml_header(class YamlWriter *writer, TestConfig *cfg, const char *version);

// force tiny stress tensor components to zero before writing them to a yaml file
void zero_small_stress(double *stress);

// true if the error message says that run_style respa or respa/kk cannot be
// used with the current input
bool respa_unsupported(const std::string &errmsg);

// the r-RESPA leg of a test: call restart() to replace lmp with a new instance,
// apply the run_style command respa, and call run().  returns true if the run
// completed.  with allow_unsupported, an input that r-RESPA does not support
// (see respa_unsupported()) or that has a fix that run_style respa does not
// invoke ends the leg with a message and returns false.  any other error
// records a test failure and returns false.
bool run_respa_leg(LAMMPS_NS::LAMMPS *&lmp, const std::function<void()> &restart,
                   const std::string &respa, const std::function<void()> &run,
                   bool allow_unsupported);

// compare forces, global stress, and energy of a bonded style after the run of
// an r-RESPA leg against the run_* reference data
void EXPECT_RESPA_RUN(LAMMPS_NS::LAMMPS *lmp, double *virial, double energy, double epsilon);

#define EXPECT_FP_LE_WITH_EPS(val1, val2, eps)                \
    do {                                                      \
        const double diff = fabs(val1 - val2);                \
        const double div  = std::min(fabs(val1), fabs(val2)); \
        const double err  = (div == 0.0) ? diff : diff / div; \
        stats.add(err);                                       \
        EXPECT_PRED_FORMAT2(::testing::DoubleLE, err, eps);   \
    } while (0);

void EXPECT_STRESS(const std::string &name, double *stress, const stress_t &expected_stress,
                   double epsilon);
void EXPECT_FORCES(const std::string &name, LAMMPS_NS::Atom *atom,
                   const std::vector<coord_t> &f_ref, double epsilon);
void EXPECT_POSITIONS(const std::string &name, LAMMPS_NS::Atom *atom,
                      const std::vector<coord_t> &x_ref, double epsilon);
void EXPECT_VELOCITIES(const std::string &name, LAMMPS_NS::Atom *atom,
                       const std::vector<coord_t> &v_ref, double epsilon);
void EXPECT_TORQUES(const std::string &name, LAMMPS_NS::Atom *atom,
                    const std::vector<coord_t> &t_ref, double epsilon);
void EXPECT_MAG_FORCES(const std::string &name, LAMMPS_NS::Atom *atom,
                       const std::vector<coord_t> &fm_ref, double epsilon);
void EXPECT_SPINS(const std::string &name, LAMMPS_NS::Atom *atom,
                  const std::vector<coord4_t> &sp_ref, double epsilon);

#endif
