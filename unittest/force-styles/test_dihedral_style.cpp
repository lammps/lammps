/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS Development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

// unit tests for dihedral styles intended for molecular systems

#include "error_stats.h"
#include "test_config.h"
#include "test_main.h"
#include "yaml_writer.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include "atom.h"
#include "compute.h"
#include "dihedral.h"
#include "exceptions.h"
#include "fix.h"
#include "force.h"
#include "info.h"
#include "utils.h"
#include "input.h"
#include "modify.h"

#include <iostream>
#include <set>
#include <utility>

using ::testing::HasSubstr;
using ::testing::StartsWith;

using namespace LAMMPS_NS;

// the "kokkos_omp_full" and "kokkos_serial_full" test cases select "newton off"
// through the newton_pair and newton_bond index variables on the command line.
// several YAML files redefine those variables in their pre_commands (a
// convention taken over from the GPU package tests), which discards the command
// line setting, so the override has to be re-applied after the pre_commands
// have been processed and before the input template is read.

static bool kokkos_full_neigh = false;

static void enforce_kokkos_full_neigh(LAMMPS *lmp)
{
    if (!kokkos_full_neigh) return;
    lmp->input->one("variable newton_pair delete");
    lmp->input->one("variable newton_pair index off");
    lmp->input->one("variable newton_bond delete");
    lmp->input->one("variable newton_bond index off");
}

// styles that require "newton on" or a half neighbor list cannot run in the
// full neighbor list configuration of the KOKKOS package.  those are
// documented restrictions of the style, so the corresponding test case is
// skipped instead of failed when the setup stops with such an error.

static bool full_neigh_unsupported(const std::string &errmsg)
{
    // a style that refuses the neighbor list or the newton setting asked for
    // skips rather than fails.  that applies to the full neighbor list cases
    // and to any accelerator settings supplied through LAMMPS_KOKKOS_ARGS: a
    // run of the suite under a different "package kokkos" profile is meant to
    // report what a style does support, not to fail on what it does not
    const char *extra = std::getenv("LAMMPS_KOKKOS_ARGS");
    if (!kokkos_full_neigh && (!extra || (extra[0] == '\0'))) return false;
    return (LAMMPS_NS::utils::strmatch(errmsg, "newton") ||
            LAMMPS_NS::utils::strmatch(errmsg, "half neighbor list"));
}

void cleanup_lammps(LAMMPS *&lmp, const TestConfig &cfg)
{
    platform::unlink(cfg.basename + ".restart");
    platform::unlink(cfg.basename + ".data");
    platform::unlink(cfg.basename + "-coeffs.in");
    delete lmp;
    lmp = nullptr;
}

LAMMPS *init_lammps(LAMMPS::argv &args, const TestConfig &cfg, const bool newton)
{
    auto *lmp = new LAMMPS(args, MPI_COMM_WORLD);

    // check if prerequisite styles are available
    Info *info = new Info(lmp);
    int nfail  = 0;
    // with the OPENMP package, the plain prerequisite styles are sufficient.
    // LAMMPS falls back to the plain variant of styles without an /omp variant,
    // and testing those in combination with threaded styles and fix omp is
    // useful, too (e.g. hybrid pair styles, fixes, or extra per-atom forces).
    const bool omp_suffix = lmp->suffix_enable && (std::string(lmp->suffix) == "omp");
    for (const auto &prerequisite : cfg.prerequisites) {
        std::string style = prerequisite.second;

        if (!omp_suffix && (prerequisite.first == "dihedral")) {
            // this is a test for dihedral styles, so if the suffixed
            // version is not available, there is no reason to test.
            if (lmp->suffix_enable) {
                style += "/";
                style += lmp->suffix;
            }
        }

        if (!info->has_style(prerequisite.first, style)) ++nfail;
    }
    delete info;
    if (nfail > 0) {
        cleanup_lammps(lmp, cfg);
        return nullptr;
    }

    // utility lambdas to improve readability
    auto command = [&](const std::string &line) {
        try {
            lmp->input->one(line);
        } catch (LAMMPSAbortException &ae) {
            fprintf(stderr, "LAMMPS Error: %s\n", ae.what());
            exit(2);
        } catch (LAMMPSException &e) {
            // let the caller turn a documented restriction of the style into a
            // skipped test instead of terminating the whole test program
            if (full_neigh_unsupported(e.what())) throw;
            fprintf(stderr, "LAMMPS Error: %s\n", e.what());
            exit(3);
        } catch (fmt::format_error &fe) {
            fprintf(stderr, "fmt::format_error: %s\n", fe.what());
            exit(4);
        } catch (std::exception &e) {
            fprintf(stderr, "General exception: %s\n", e.what());
            exit(5);
        }
    };
    auto parse_input_script = [&](const std::string &filename) {
        lmp->input->file(filename.c_str());
    };

    if (newton) {
        command("variable newton_bond index on");
    } else {
        command("variable newton_bond index off");
        // the INTEL package requires the same newton setting for pair and bond interactions
        if (lmp->suffix_enable && (std::string(lmp->suffix) == "intel"))
            command("variable newton_pair index off");
    }

    command("variable input_dir index " + INPUT_FOLDER);

    for (const auto &pre_command : cfg.pre_commands) {
        command(pre_command);
    }
    enforce_kokkos_full_neigh(lmp);

    std::string input_file = platform::path_join(INPUT_FOLDER, cfg.input_file);
    parse_input_script(input_file);

    command("dihedral_style " + cfg.dihedral_style);

    for (const auto &dihedral_coeff : cfg.dihedral_coeff) {
        command("dihedral_coeff " + dihedral_coeff);
    }

    for (const auto &post_command : cfg.post_commands) {
        command(post_command);
    }

    command("run 0 post no");
    command("variable write_data_pair index ii");
    command("write_restart " + cfg.basename + ".restart");
    command("write_data " + cfg.basename + ".data pair ${write_data_pair}");
    command("write_coeff " + cfg.basename + "-coeffs.in");

    return lmp;
}

void run_lammps(LAMMPS *lmp)
{
    // utility lambda to improve readability
    auto command = [&](const std::string &line) {
        lmp->input->one(line);
    };

    command("fix 1 all nve");
    command("compute pe all pe/atom dihedral");
    command("compute sum all reduce sum c_pe");
    command("thermo_style custom step temp pe press c_sum");
    command("thermo 2");
    command("run 4 post no");
}

void restart_lammps(LAMMPS *lmp, const TestConfig &cfg)
{
    // utility lambda to improve readability
    auto command = [&](const std::string &line) {
        lmp->input->one(line);
    };

    command("clear");
    command("read_restart " + cfg.basename + ".restart");

    if (!lmp->force->dihedral) {
        command("dihedral_style " + cfg.dihedral_style);
    }

    if ((cfg.dihedral_style.substr(0, 6) == "hybrid") || !lmp->force->dihedral->writedata) {
        for (const auto &dihedral_coeff : cfg.dihedral_coeff) {
            command("dihedral_coeff " + dihedral_coeff);
        }
    }

    for (const auto &post_command : cfg.post_commands) {
        command(post_command);
    }

    command("run 0 post no");
}

void data_lammps(LAMMPS *lmp, const TestConfig &cfg)
{
    // utility lambdas to improve readability
    auto command = [&](const std::string &line) {
        lmp->input->one(line);
    };
    auto parse_input_script = [&](const std::string &filename) {
        lmp->input->file(filename.c_str());
    };

    command("clear");
    command("variable dihedral_style delete");
    command("variable data_file  delete");
    command("variable newton_bond delete");
    command("variable newton_bond index on");

    for (const auto &pre_command : cfg.pre_commands) {
        command(pre_command);
    }
    enforce_kokkos_full_neigh(lmp);

    command("variable dihedral_style index '" + cfg.dihedral_style + "'");
    command("variable data_file index " + cfg.basename + ".data");

    // special treatment for dihedral styles charmm and charmmfsw
    if (cfg.dihedral_style == "charmm") {
        command("variable pair_style delete");
        command("variable pair_style index 'lj/charmm/coul/charmm 7.0 8.0'");
    } else if (cfg.dihedral_style == "charmmfsw") {
        command("variable pair_style delete");
        command("variable pair_style index 'lj/charmmfsw/coul/charmmfsh 7.0 8.0'");
    }

    std::string input_file = platform::path_join(INPUT_FOLDER, cfg.input_file);
    parse_input_script(input_file);

    for (const auto &dihedral_coeff : cfg.dihedral_coeff) {
        command("dihedral_coeff " + dihedral_coeff);
    }
    for (const auto &post_command : cfg.post_commands) {
        command(post_command);
    }
    command("run 0 post no");
}

// re-generate yaml file with current settings.

void generate_yaml_file(const char *outfile, const TestConfig &config)
{
    // initialize system geometry
    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo", "screen", "-nocite"};

    LAMMPS *lmp = nullptr;
    try {
        lmp = init_lammps(args, config, true);
    } catch (std::exception &e) {
        FAIL() << e.what();
    }

    if (!lmp) {
        std::cerr << "One or more prerequisite styles are not available "
                     "in this LAMMPS configuration:\n";
        for (const auto &prerequisite : config.prerequisites) {
            std::cerr << prerequisite.first << "_style " << prerequisite.second << "\n";
        }
        return;
    }

    const int natoms = lmp->atom->natoms;
    std::string block;

    YamlWriter writer(outfile);

    // write yaml header
    write_yaml_header(&writer, &test_config, lmp->version);

    // dihedral_style
    writer.emit("dihedral_style", config.dihedral_style);

    // dihedral_coeff
    block.clear();
    for (const auto &dihedral_coeff : config.dihedral_coeff) {
        block += dihedral_coeff + "\n";
    }
    writer.emit_block("dihedral_coeff", block);

    // extract
    block.clear();
    for (auto data : config.extract)
        block += fmt::format("{} {}\n", data.first, data.second);
    writer.emit_block("extract", block);

    // natoms
    writer.emit("natoms", natoms);

    // init_energy
    writer.emit("init_energy", lmp->force->dihedral->energy);

    // init_stress
    auto *stress = lmp->force->dihedral->virial;
    block = fmt::format("{:23.16e} {:23.16e} {:23.16e} {:23.16e} {:23.16e} {:23.16e}", stress[0],
                        stress[1], stress[2], stress[3], stress[4], stress[5]);
    writer.emit_block("init_stress", block);

    // init_forces
    block.clear();
    auto *f = lmp->atom->f;
    for (int i = 1; i <= natoms; ++i) {
        const int j = lmp->atom->map(i);
        block += fmt::format("{:3} {:23.16e} {:23.16e} {:23.16e}\n", i, f[j][0], f[j][1], f[j][2]);
    }
    writer.emit_block("init_forces", block);

    // do a few steps of MD
    run_lammps(lmp);

    // run_energy
    writer.emit("run_energy", lmp->force->dihedral->energy);

    // run_stress
    stress = lmp->force->dihedral->virial;
    block  = fmt::format("{:23.16e} {:23.16e} {:23.16e} {:23.16e} {:23.16e} {:23.16e}", stress[0],
                         stress[1], stress[2], stress[3], stress[4], stress[5]);
    writer.emit_block("run_stress", block);

    block.clear();
    f = lmp->atom->f;
    for (int i = 1; i <= natoms; ++i) {
        const int j = lmp->atom->map(i);
        block += fmt::format("{:3} {:23.16e} {:23.16e} {:23.16e}\n", i, f[j][0], f[j][1], f[j][2]);
    }
    writer.emit_block("run_forces", block);

    cleanup_lammps(lmp, config);
}

TEST(DihedralStyle, plain)
{
    if (test_config.skip_tests.count(test_info_->name())) GTEST_SKIP();

    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo", "screen", "-nocite"};

    ::testing::internal::CaptureStdout();
    LAMMPS *lmp = nullptr;
    try {
        lmp = init_lammps(args, test_config, true);
    } catch (std::exception &e) {
        std::string output = ::testing::internal::GetCapturedStdout();
        if (verbose) std::cout << output;
        if (full_neigh_unsupported(e.what())) GTEST_SKIP() << e.what();
        FAIL() << e.what();
    }
    std::string output = ::testing::internal::GetCapturedStdout();
    if (verbose) std::cout << output;

    if (!lmp) {
        std::cerr << "One or more prerequisite styles are not available "
                     "in this LAMMPS configuration:\n";
        for (auto &prerequisite : test_config.prerequisites) {
            std::cerr << prerequisite.first << "_style " << prerequisite.second << "\n";
        }
        GTEST_SKIP();
    }

    EXPECT_THAT(output, StartsWith("LAMMPS ("));
    EXPECT_THAT(output, HasSubstr("Loop time"));

    // abort if running in parallel and not all atoms are local
    const int nlocal = lmp->atom->nlocal;
    ASSERT_EQ(lmp->atom->natoms, nlocal);

    double epsilon = test_config.epsilon;

    ErrorStats stats;
    auto *dihedral = lmp->force->dihedral;

    EXPECT_FORCES("init_forces (newton on)", lmp->atom, test_config.init_forces, epsilon);
    EXPECT_STRESS("init_stress (newton on)", dihedral->virial, test_config.init_stress, epsilon);

    stats.reset();
    EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.init_energy, epsilon);
    if (print_stats) std::cerr << "init_energy stats, newton on: " << stats << std::endl;

    if (!verbose) ::testing::internal::CaptureStdout();
    run_lammps(lmp);
    if (!verbose) ::testing::internal::GetCapturedStdout();

    EXPECT_FORCES("run_forces (newton on)", lmp->atom, test_config.run_forces, 10 * epsilon);
    EXPECT_STRESS("run_stress (newton on)", dihedral->virial, test_config.run_stress, epsilon);

    stats.reset();
    auto *icompute = lmp->modify->get_compute_by_id("sum");
    double energy  = 0.0;
    if (icompute) energy = icompute->compute_scalar();
    EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.run_energy, epsilon);
    EXPECT_FP_LE_WITH_EPS(dihedral->energy, energy, epsilon);
    if (print_stats) std::cerr << "run_energy  stats, newton on: " << stats << std::endl;

    if (!verbose) ::testing::internal::CaptureStdout();
    cleanup_lammps(lmp, test_config);
    try {
        lmp = init_lammps(args, test_config, false);
    } catch (std::exception &e) {
        if (!verbose) ::testing::internal::GetCapturedStdout();
        FAIL() << e.what();
    }
    if (!verbose) ::testing::internal::GetCapturedStdout();

    // skip over these tests if newton bond is forced to be on
    if (lmp->force->newton_bond == 0) {
        dihedral = lmp->force->dihedral;

        EXPECT_FORCES("init_forces (newton off)", lmp->atom, test_config.init_forces, epsilon);
        EXPECT_STRESS("init_stress (newton off)", dihedral->virial, test_config.init_stress,
                      epsilon);

        stats.reset();
        EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.init_energy, epsilon);
        if (print_stats) std::cerr << "init_energy stats, newton off:" << stats << std::endl;

        if (!verbose) ::testing::internal::CaptureStdout();
        run_lammps(lmp);
        if (!verbose) ::testing::internal::GetCapturedStdout();

        EXPECT_FORCES("run_forces (newton off)", lmp->atom, test_config.run_forces, 10 * epsilon);
        EXPECT_STRESS("run_stress (newton off)", dihedral->virial, test_config.run_stress, epsilon);

        stats.reset();
        icompute = lmp->modify->get_compute_by_id("sum");
        if (icompute) energy = icompute->compute_scalar();
        EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.run_energy, epsilon);
        EXPECT_FP_LE_WITH_EPS(dihedral->energy, energy, epsilon);
        if (print_stats) std::cerr << "run_energy  stats, newton off:" << stats << std::endl;
    }

    if (!verbose) ::testing::internal::CaptureStdout();
    restart_lammps(lmp, test_config);
    if (!verbose) ::testing::internal::GetCapturedStdout();

    dihedral = lmp->force->dihedral;

    EXPECT_FORCES("restart_forces", lmp->atom, test_config.init_forces, epsilon);
    EXPECT_STRESS("restart_stress", dihedral->virial, test_config.init_stress, epsilon);

    stats.reset();
    EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.init_energy, epsilon);
    if (print_stats) std::cerr << "restart_energy stats:" << stats << std::endl;

    if (!verbose) ::testing::internal::CaptureStdout();
    data_lammps(lmp, test_config);
    if (!verbose) ::testing::internal::GetCapturedStdout();

    dihedral = lmp->force->dihedral;

    EXPECT_FORCES("data_forces", lmp->atom, test_config.init_forces, epsilon);
    EXPECT_STRESS("data_stress", dihedral->virial, test_config.init_stress, epsilon);

    stats.reset();
    EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.init_energy, epsilon);
    if (print_stats) std::cerr << "data_energy stats:" << stats << std::endl;

    if (!verbose) ::testing::internal::CaptureStdout();
    cleanup_lammps(lmp, test_config);
    if (!verbose) ::testing::internal::GetCapturedStdout();
};

TEST(DihedralStyle, omp)
{
    if (!Info::has_package("OPENMP")) GTEST_SKIP();
    if (test_config.skip_tests.count(test_info_->name())) GTEST_SKIP();

    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo", "screen", "-nocite",
                         "-pk",           "omp",  "4",    "-sf",   "omp"};

    ::testing::internal::CaptureStdout();
    LAMMPS *lmp = nullptr;
    try {
        lmp = init_lammps(args, test_config, true);
    } catch (std::exception &e) {
        std::string output = ::testing::internal::GetCapturedStdout();
        if (verbose) std::cout << output;
        if (full_neigh_unsupported(e.what())) GTEST_SKIP() << e.what();
        FAIL() << e.what();
    }
    std::string output = ::testing::internal::GetCapturedStdout();
    if (verbose) std::cout << output;

    if (!lmp) {
        std::cerr << "One or more prerequisite styles with /omp suffix\n"
                     "are not available in this LAMMPS configuration:\n";
        for (auto &prerequisite : test_config.prerequisites) {
            std::cerr << prerequisite.first << "_style " << prerequisite.second << "\n";
        }
        GTEST_SKIP();
    }

    EXPECT_THAT(output, StartsWith("LAMMPS ("));
    EXPECT_THAT(output, HasSubstr("Loop time"));

    // abort if running in parallel and not all atoms are local
    const int nlocal = lmp->atom->nlocal;
    ASSERT_EQ(lmp->atom->natoms, nlocal);

    // relax error a bit for OPENMP package
    double epsilon = 5.0 * test_config.epsilon;

    ErrorStats stats;
    auto *dihedral = lmp->force->dihedral;

    EXPECT_FORCES("init_forces (newton on)", lmp->atom, test_config.init_forces, epsilon);
    EXPECT_STRESS("init_stress (newton on)", dihedral->virial, test_config.init_stress,
                  10 * epsilon);

    stats.reset();
    EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.init_energy, epsilon);
    if (print_stats) std::cerr << "init_energy stats, newton on: " << stats << std::endl;

    if (!verbose) ::testing::internal::CaptureStdout();
    run_lammps(lmp);
    if (!verbose) ::testing::internal::GetCapturedStdout();

    EXPECT_FORCES("run_forces (newton on)", lmp->atom, test_config.run_forces, 10 * epsilon);
    EXPECT_STRESS("run_stress (newton on)", dihedral->virial, test_config.run_stress, 10 * epsilon);

    stats.reset();
    auto *icompute = lmp->modify->get_compute_by_id("sum");
    double energy  = 0.0;
    if (icompute) energy = icompute->compute_scalar();
    EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.run_energy, epsilon);
    // TODO: this is currently broken for OPENMP with dihedral style hybrid
    // needs to be fixed in the main code somewhere. Not sure where, though.
    if (test_config.dihedral_style.substr(0, 6) != "hybrid")
        EXPECT_FP_LE_WITH_EPS(dihedral->energy, energy, epsilon);
    if (print_stats) std::cerr << "run_energy  stats, newton on: " << stats << std::endl;

    if (!verbose) ::testing::internal::CaptureStdout();
    cleanup_lammps(lmp, test_config);
    try {
        lmp = init_lammps(args, test_config, false);
    } catch (std::exception &e) {
        if (!verbose) ::testing::internal::GetCapturedStdout();
        FAIL() << e.what();
    }
    if (!verbose) ::testing::internal::GetCapturedStdout();

    // skip over these tests if newton bond is forced to be on
    if (lmp->force->newton_bond == 0) {
        dihedral = lmp->force->dihedral;

        EXPECT_FORCES("init_forces (newton off)", lmp->atom, test_config.init_forces, epsilon);
        EXPECT_STRESS("init_stress (newton off)", dihedral->virial, test_config.init_stress,
                      10 * epsilon);

        stats.reset();
        EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.init_energy, epsilon);
        if (print_stats) std::cerr << "init_energy stats, newton off:" << stats << std::endl;

        if (!verbose) ::testing::internal::CaptureStdout();
        run_lammps(lmp);
        if (!verbose) ::testing::internal::GetCapturedStdout();

        EXPECT_FORCES("run_forces (newton off)", lmp->atom, test_config.run_forces, 10 * epsilon);
        EXPECT_STRESS("run_stress (newton off)", dihedral->virial, test_config.run_stress,
                      10 * epsilon);

        stats.reset();
        icompute = lmp->modify->get_compute_by_id("sum");
        if (icompute) energy = icompute->compute_scalar();
        EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.run_energy, epsilon);
        // TODO: this is currently broken for OPENMP with dihedral style hybrid
        // needs to be fixed in the main code somewhere. Not sure where, though.
        if (test_config.dihedral_style.substr(0, 6) != "hybrid")
            EXPECT_FP_LE_WITH_EPS(dihedral->energy, energy, epsilon);
        if (print_stats) std::cerr << "run_energy  stats, newton off:" << stats << std::endl;
    }

    if (!verbose) ::testing::internal::CaptureStdout();
    cleanup_lammps(lmp, test_config);
    if (!verbose) ::testing::internal::GetCapturedStdout();
};

TEST(DihedralStyle, intel)
{
    if (!Info::has_package("INTEL")) GTEST_SKIP();
    if (test_config.skip_tests.count(test_info_->name())) GTEST_SKIP();

    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo", "screen", "-nocite",
                         "-pk", "intel", "0", "mode", "double", "omp", "4",
                         "lrt", "no", "-sf", "intel"};

    ::testing::internal::CaptureStdout();
    LAMMPS *lmp = nullptr;
    try {
        lmp = init_lammps(args, test_config, true);
    } catch (std::exception &e) {
        std::string output = ::testing::internal::GetCapturedStdout();
        if (verbose) std::cout << output;
        if (full_neigh_unsupported(e.what())) GTEST_SKIP() << e.what();
        // a pair style without an /intel variant in the YAML file
        if (std::string(e.what()).find("require intel pair style") != std::string::npos)
            GTEST_SKIP() << e.what();
        FAIL() << e.what();
    }
    std::string output = ::testing::internal::GetCapturedStdout();
    if (verbose) std::cout << output;

    if (!lmp) {
        std::cerr << "One or more prerequisite styles with /intel suffix\n"
                     "are not available in this LAMMPS configuration:\n";
        for (auto &prerequisite : test_config.prerequisites) {
            std::cerr << prerequisite.first << "_style " << prerequisite.second << "\n";
        }
        GTEST_SKIP();
    }

    EXPECT_THAT(output, StartsWith("LAMMPS ("));
    EXPECT_THAT(output, HasSubstr("Loop time"));

    // abort if running in parallel and not all atoms are local
    const int nlocal = lmp->atom->nlocal;
    ASSERT_EQ(lmp->atom->natoms, nlocal);

    // relax error a bit for INTEL package
    double epsilon = 7.5 * test_config.epsilon;

    ErrorStats stats;
    auto *dihedral = lmp->force->dihedral;

    EXPECT_FORCES("init_forces (newton on)", lmp->atom, test_config.init_forces, epsilon);
    EXPECT_STRESS("init_stress (newton on)", dihedral->virial, test_config.init_stress,
                  10 * epsilon);

    stats.reset();
    EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.init_energy, epsilon);
    if (print_stats) std::cerr << "init_energy stats, newton on: " << stats << std::endl;

    if (!verbose) ::testing::internal::CaptureStdout();
    run_lammps(lmp);
    if (!verbose) ::testing::internal::GetCapturedStdout();

    EXPECT_FORCES("run_forces (newton on)", lmp->atom, test_config.run_forces, 10 * epsilon);
    EXPECT_STRESS("run_stress (newton on)", dihedral->virial, test_config.run_stress, 10 * epsilon);

    stats.reset();
    EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.run_energy, epsilon);
    // per-atom energies of the INTEL package bonded styles are accumulated
    // with those of the pair style, so compute pe/atom dihedral cannot be checked
    if (print_stats) std::cerr << "run_energy  stats, newton on: " << stats << std::endl;

    if (!verbose) ::testing::internal::CaptureStdout();
    cleanup_lammps(lmp, test_config);
    try {
        lmp = init_lammps(args, test_config, false);
    } catch (std::exception &e) {
        if (!verbose) ::testing::internal::GetCapturedStdout();
        FAIL() << e.what();
    }
    if (!verbose) ::testing::internal::GetCapturedStdout();

    // skip over these tests if newton bond is forced to be on
    if (lmp->force->newton_bond == 0) {
        dihedral = lmp->force->dihedral;

        EXPECT_FORCES("init_forces (newton off)", lmp->atom, test_config.init_forces, epsilon);
        EXPECT_STRESS("init_stress (newton off)", dihedral->virial, test_config.init_stress,
                      10 * epsilon);

        stats.reset();
        EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.init_energy, epsilon);
        if (print_stats) std::cerr << "init_energy stats, newton off:" << stats << std::endl;

        if (!verbose) ::testing::internal::CaptureStdout();
        run_lammps(lmp);
        if (!verbose) ::testing::internal::GetCapturedStdout();

        EXPECT_FORCES("run_forces (newton off)", lmp->atom, test_config.run_forces, 10 * epsilon);
        EXPECT_STRESS("run_stress (newton off)", dihedral->virial, test_config.run_stress,
                      10 * epsilon);

        stats.reset();
        EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.run_energy, epsilon);
        if (print_stats) std::cerr << "run_energy  stats, newton off:" << stats << std::endl;
    }

    if (!verbose) ::testing::internal::CaptureStdout();
    cleanup_lammps(lmp, test_config);
    if (!verbose) ::testing::internal::GetCapturedStdout();
};

// precision of the KOKKOS package as selected with -D KOKKOS_PREC at compile time
static std::string kokkos_precision()
{
    if (Info::has_accelerator_feature("KOKKOS", "precision", "mixed")) return "mixed";
    if (Info::has_accelerator_feature("KOKKOS", "precision", "single")) return "single";
    return "double";
}

// the references of the stochastic styles can only be reproduced when the
// KOKKOS styles draw their random numbers from the host generator (see the
// KOKKOS_DEBUG_RNG build option) and from a single stream, i.e. with a single
// thread.  those references carry a "kokkos_omp_devicerng" skip entry, so the
// OpenMP backend cases run them with one thread instead of four
static std::string kokkos_omp_nthreads()
{
    if (test_config.skip_tests.count("kokkos_omp_devicerng")) return "1";
    return "4";
}

// append the words of the LAMMPS_KOKKOS_ARGS environment variable to the
// command line of the KOKKOS test cases.  this lets the whole suite be re-run
// with the "package kokkos" settings a GPU would choose --
// LAMMPS_KOKKOS_ARGS="-pk kokkos comm device sort device atom/map device gpu/aware on"
// -- which is what the host/device transfer checking of a build configured with
// -D KOKKOS_DEBUG_SYNC=on needs in order to see anything

static void append_kokkos_env_args(LAMMPS_NS::LAMMPS::argv &args)
{
    const char *extra = std::getenv("LAMMPS_KOKKOS_ARGS");
    if (!extra || (extra[0] == '\0')) return;
    auto words = LAMMPS_NS::utils::split_words(extra);
    args.insert(args.end(), words.begin(), words.end());
}

// the r-RESPA leg of the KOKKOS tests: run the input again with run_style
// respa/kk, with the dihedral style on the inner level (the charmm styles on
// the outer one) and the pair style on the outer one.  with a loop factor of
// 1 this is the same integration as the verlet run, so the same reference
// applies.  lmp is replaced by the new instance.  a setup that run_style
// respa refuses ends the leg without a failure.

static void run_respa_test(LAMMPS *&lmp, LAMMPS::argv &args, double epsilon)
{
    if (!verbose) ::testing::internal::CaptureStdout();
    cleanup_lammps(lmp, test_config);
    try {
        lmp = init_lammps(args, test_config, true);
        // the charmm dihedral styles compute the 1-4 terms with the pair
        // style and must be on its r-RESPA level
        if (utils::strmatch(test_config.dihedral_style, "^charmm"))
            lmp->input->one("run_style respa 2 1 dihedral 2");
        else
            lmp->input->one("run_style respa 2 1");
        const auto fixid = fix_without_respa(lmp);
        if (!fixid.empty()) {
            if (!verbose) ::testing::internal::GetCapturedStdout();
            std::cerr << "r-RESPA leg not run: fix " << fixid
                      << " is not invoked by run_style respa" << std::endl;
            return;
        }
        run_lammps(lmp);
    } catch (std::exception &e) {
        if (!verbose) ::testing::internal::GetCapturedStdout();
        if (utils::strmatch(e.what(), "use respa with") ||
            utils::strmatch(e.what(), "respa/kk does not support")) {
            std::cerr << "r-RESPA leg not run: " << e.what() << std::endl;
            return;
        }
        FAIL() << e.what();
    }
    if (!verbose) ::testing::internal::GetCapturedStdout();

    auto *dihedral = lmp->force->dihedral;
    EXPECT_FORCES("run_forces (r-RESPA)", lmp->atom, test_config.run_forces, 10 * epsilon);
    EXPECT_STRESS("run_stress (r-RESPA)", dihedral->virial, test_config.run_stress, 10 * epsilon);

    ErrorStats stats;
    auto *icompute = lmp->modify->get_compute_by_id("sum");
    if (icompute) icompute->compute_scalar();
    EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.run_energy, epsilon);
    if (print_stats) std::cerr << "run_energy  stats, r-RESPA:" << stats << std::endl;
}

static void run_kokkos_test(LAMMPS::argv &args)
{
    append_kokkos_env_args(args);

    ::testing::internal::CaptureStdout();
    LAMMPS *lmp = nullptr;
    try {
        lmp = init_lammps(args, test_config, true);
    } catch (std::exception &e) {
        std::string output = ::testing::internal::GetCapturedStdout();
        if (verbose) std::cout << output;
        if (full_neigh_unsupported(e.what())) GTEST_SKIP() << e.what();
        FAIL() << e.what();
    }
    std::string output = ::testing::internal::GetCapturedStdout();
    if (verbose) std::cout << output;

    if (!lmp) {
        std::cerr << "One or more prerequisite styles with /kk suffix\n"
                     "are not available in this LAMMPS configuration:\n";
        for (auto &prerequisite : test_config.prerequisites) {
            std::cerr << prerequisite.first << "_style " << prerequisite.second << "\n";
        }
        GTEST_SKIP();
    }

    EXPECT_THAT(output, StartsWith("LAMMPS ("));
    EXPECT_THAT(output, HasSubstr("Loop time"));

    // abort if running in parallel and not all atoms are local
    const int nlocal = lmp->atom->nlocal;
    ASSERT_EQ(lmp->atom->natoms, nlocal);

    // relax error a bit for KOKKOS package
    double epsilon = 5.0 * test_config.epsilon;
    // relax error a lot for reduced precision KOKKOS builds
    const std::string kk_precision = kokkos_precision();
    if (kk_precision == "mixed")
        epsilon *= 2.0e9;
    else if (kk_precision == "single")
        epsilon *= 1.0e10;

    ErrorStats stats;
    auto dihedral = lmp->force->dihedral;

    EXPECT_FORCES("init_forces (newton on)", lmp->atom, test_config.init_forces, epsilon);
    EXPECT_STRESS("init_stress (newton on)", dihedral->virial, test_config.init_stress,
                  10 * epsilon);

    stats.reset();
    EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.init_energy, epsilon);
    if (print_stats) std::cerr << "init_energy stats, newton on: " << stats << std::endl;

    if (!verbose) ::testing::internal::CaptureStdout();
    run_lammps(lmp);
    if (!verbose) ::testing::internal::GetCapturedStdout();

    EXPECT_FORCES("run_forces (newton on)", lmp->atom, test_config.run_forces, 10 * epsilon);
    EXPECT_STRESS("run_stress (newton on)", dihedral->virial, test_config.run_stress, 10 * epsilon);

    stats.reset();
    auto *icompute = lmp->modify->get_compute_by_id("sum");
    if (icompute) icompute->compute_scalar();
    EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.run_energy, epsilon);

    // FIXME: this is currently broken ??? for KOKKOS with dihedral style hybrid
    // needs to be fixed in the main code somewhere. Not sure where, though.
    // if (test_config.dihedral_style.substr(0, 6) != "hybrid")
    //    EXPECT_FP_LE_WITH_EPS(dihedral->energy, energy, epsilon);
    // if (print_stats) std::cerr << "run_energy  stats, newton on: " << stats << std::endl;

    if (!verbose) ::testing::internal::CaptureStdout();
    cleanup_lammps(lmp, test_config);
    try {
        lmp = init_lammps(args, test_config, false);
    } catch (std::exception &e) {
        if (!verbose) ::testing::internal::GetCapturedStdout();
        FAIL() << e.what();
    }
    if (!verbose) ::testing::internal::GetCapturedStdout();

    // skip over these tests if newton bond is forced to be on
    if (lmp->force->newton_bond == 0) {
        dihedral = lmp->force->dihedral;

        EXPECT_FORCES("init_forces (newton off)", lmp->atom, test_config.init_forces, epsilon);
        EXPECT_STRESS("init_stress (newton off)", dihedral->virial, test_config.init_stress,
                      10 * epsilon);

        stats.reset();
        EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.init_energy, epsilon);
        if (print_stats) std::cerr << "init_energy stats, newton off:" << stats << std::endl;

        if (!verbose) ::testing::internal::CaptureStdout();
        run_lammps(lmp);
        if (!verbose) ::testing::internal::GetCapturedStdout();

        EXPECT_FORCES("run_forces (newton off)", lmp->atom, test_config.run_forces, 10 * epsilon);
        EXPECT_STRESS("run_stress (newton off)", dihedral->virial, test_config.run_stress,
                      10 * epsilon);

        stats.reset();
        auto *icompute = lmp->modify->get_compute_by_id("sum");
        if (icompute) icompute->compute_scalar();
        EXPECT_FP_LE_WITH_EPS(dihedral->energy, test_config.run_energy, epsilon);

        // FIXME: this is currently broken ??? for KOKKOS with dihedral style hybrid
        // needs to be fixed in the main code somewhere. Not sure where, though.
        // if (test_config.dihedral_style.substr(0, 6) != "hybrid")
        //    EXPECT_FP_LE_WITH_EPS(dihedral->energy, energy, epsilon);

        if (print_stats) std::cerr << "run_energy  stats, newton off:" << stats << std::endl;
    }

    run_respa_test(lmp, args, epsilon);

    if (!verbose) ::testing::internal::CaptureStdout();
    cleanup_lammps(lmp, test_config);
    if (!verbose) ::testing::internal::GetCapturedStdout();
}

/* ----------------------------------------------------------------------
   the per-atom virial of a dihedral style has to add up to its global
   virial.  this is a self-consistency check that needs no stored
   reference data and it is the only place in this driver where a
   per-atom virial is requested at all: without it the "vflag_atom"
   branches of the dihedral styles and of their accelerated variants are
   never executed, so a style that computes the global virial correctly
   but does not fill (or wrongly fills) its per-atom virial array is
   not detected
------------------------------------------------------------------------- */

// "compute stress/atom" reports the per-atom virial of the selected
// contributions scaled by -nktv2p, so the sum has to be scaled back to
// the units of Dihedral::virial before it can be compared with it

static void vatom_sum(LAMMPS *lmp, double *sum)
{
    auto *vas = lmp->modify->get_compute_by_id("vasum");
    ASSERT_NE(vas, nullptr);
    vas->compute_vector();
    const double scale = -1.0 / lmp->force->nktv2p;
    for (int k = 0; k < 6; ++k)
        sum[k] = scale * vas->vector[k];
}

static void vatom_only_test(LAMMPS::argv args, const TestConfig &cfg, double epsilon)
{
    ::testing::internal::CaptureStdout();
    LAMMPS *lmp = nullptr;
    try {
        lmp = init_lammps(args, cfg, true);
    } catch (std::exception &e) {
        std::string output = ::testing::internal::GetCapturedStdout();
        if (verbose) std::cout << output;
        if (full_neigh_unsupported(e.what())) GTEST_SKIP() << e.what();
        FAIL() << e.what();
    }
    std::string output = ::testing::internal::GetCapturedStdout();
    if (verbose) std::cout << output;
    if (!lmp) GTEST_SKIP();

    // exception safety matters here: leaving the capturer active on a
    // throw aborts the whole test program at the next captured section
    ::testing::internal::CaptureStdout();
    double sum[6], reference[6];
    for (int k = 0; k < 6; ++k)
        sum[k] = reference[k] = 0.0;
    try {
        lmp->input->one("compute vaonly all stress/atom NULL dihedral");
        lmp->input->one("compute vasum all reduce sum c_vaonly[1] c_vaonly[2] c_vaonly[3] "
                        "c_vaonly[4] c_vaonly[5] c_vaonly[6]");
        lmp->input->one("run 0 post no");
        vatom_sum(lmp, sum);
        for (int k = 0; k < 6; ++k)
            reference[k] = lmp->force->dihedral->virial[k];
    } catch (std::exception &e) {
        std::string errout = ::testing::internal::GetCapturedStdout();
        if (verbose) std::cout << errout;
        cleanup_lammps(lmp, cfg);
        FAIL() << e.what();
    }
    cleanup_lammps(lmp, cfg);
    ::testing::internal::GetCapturedStdout();

    double scale = 1.0;
    for (int k = 0; k < 6; ++k)
        if (fabs(reference[k]) > scale) scale = fabs(reference[k]);

    const char *label[6] = {"xx", "yy", "zz", "xy", "xz", "yz"};
    for (int k = 0; k < 6; ++k)
        EXPECT_NEAR(sum[k], reference[k], scale * epsilon)
            << "sum of the per-atom virial differs from the global virial "
            << "for the " << label[k] << " component";
}

TEST(DihedralStyle, vatom_only)
{
    if (test_config.skip_tests.count(test_info_->name())) GTEST_SKIP();

    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo", "screen", "-nocite"};
    vatom_only_test(args, test_config, 10.0 * test_config.epsilon);
}

TEST(DihedralStyle, vatom_only_omp)
{
    if (!Info::has_package("OPENMP")) GTEST_SKIP();
    if (test_config.skip_tests.count(test_info_->name())) GTEST_SKIP();
    if (test_config.skip_tests.count("omp")) GTEST_SKIP();
    // a style that cannot tally a per-atom virial at all cannot do so with
    // an accelerated variant either, so the plain "vatom_only" skip entries
    // apply to this test case as well
    if (test_config.skip_tests.count("vatom_only")) GTEST_SKIP();

    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo", "screen", "-nocite",
                         "-pk", "omp", "4", "-sf", "omp"};
    vatom_only_test(args, test_config, 50.0 * test_config.epsilon);
}

TEST(DihedralStyle, vatom_only_kokkos)
{
    if (!Info::has_package("KOKKOS")) GTEST_SKIP();
    if (test_config.skip_tests.count(test_info_->name())) GTEST_SKIP();
    // a style that cannot tally a per-atom virial at all cannot do so with
    // an accelerated variant either, so the plain "vatom_only" skip entries
    // apply to this test case as well
    if (test_config.skip_tests.count("vatom_only")) GTEST_SKIP();
    // skip entries may also be qualified by the KOKKOS package precision,
    // e.g. "vatom_only_kokkos_single" skips only single precision builds
    if (test_config.skip_tests.count(std::string(test_info_->name()) + "_" + kokkos_precision()))
        GTEST_SKIP();
    // skip entries qualified with "_devicerng" apply only to builds where the
    // KOKKOS styles use the device random number generator
    if (Info::has_accelerator_feature("KOKKOS", "rng", "device") &&
        test_config.skip_tests.count(std::string(test_info_->name()) + "_devicerng"))
        GTEST_SKIP();

    // a style that cannot be tested with KOKKOS at all cannot have its
    // per-atom virial tested with KOKKOS either, so the skip entries of the
    // regular KOKKOS test case for the backend in use apply here as well
    const bool kk_gpu = Info::has_accelerator_feature("KOKKOS", "api", "cuda") ||
                        Info::has_accelerator_feature("KOKKOS", "api", "hip") ||
                        Info::has_accelerator_feature("KOKKOS", "api", "sycl");
    const bool kk_threads = Info::has_accelerator_feature("KOKKOS", "api", "openmp") ||
                            Info::has_accelerator_feature("KOKKOS", "api", "pthreads");
    std::string base = "kokkos_serial";
    if (kk_gpu)
        base = "kokkos_gpu";
    else if (kk_threads)
        base = "kokkos_omp";
    if (test_config.skip_tests.count(base)) GTEST_SKIP();
    if (test_config.skip_tests.count(base + "_" + kokkos_precision())) GTEST_SKIP();
    if (Info::has_accelerator_feature("KOKKOS", "rng", "device") &&
        test_config.skip_tests.count(base + "_devicerng"))
        GTEST_SKIP();
    // transparently skip when no compatible GPU device is present
    if (kk_gpu && !Info::has_kokkos_gpu_device())
        GTEST_SKIP() << "No compatible GPU device available";

    // use a half neighbor list with newton on, as in the regular KOKKOS
    // test cases, so the setup matches what the input templates expect
    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo", "screen", "-nocite",
                         "-k", "on", "t", "1", "-sf", "kk"};
    if (kk_gpu)
        args = {"DihedralStyle", "-log", "none", "-echo", "screen", "-nocite",
                "-k", "on", "g", "1", "-sf", "kk",
                "-pk", "kokkos", "neigh", "half", "newton", "on"};
    else if (kk_threads)
        args[9] = "4";

    // relax error a lot for reduced precision KOKKOS builds
    double epsilon                 = 50.0 * test_config.epsilon;
    const std::string kk_precision = kokkos_precision();
    if (kk_precision == "mixed")
        epsilon *= 2.0e9;
    else if (kk_precision == "single")
        epsilon *= 1.0e10;
    vatom_only_test(args, test_config, epsilon);
}

TEST(DihedralStyle, kokkos_omp)
{
    if (!Info::has_package("KOKKOS")) GTEST_SKIP();
    if (test_config.skip_tests.count(test_info_->name())) GTEST_SKIP();
    // skip entries may also be qualified by the KOKKOS package precision,
    // e.g. "kokkos_omp_single" skips only single precision KOKKOS builds
    if (test_config.skip_tests.count(std::string(test_info_->name()) + "_" + kokkos_precision()))
        GTEST_SKIP();
    // skip entries qualified with "_devicerng" apply only to builds where the
    // KOKKOS styles use the device random number generator
    if (Info::has_accelerator_feature("KOKKOS", "rng", "device") &&
        test_config.skip_tests.count(std::string(test_info_->name()) + "_devicerng"))
        GTEST_SKIP();
    // this test requires the OpenMP backend of KOKKOS
    if (!Info::has_accelerator_feature("KOKKOS", "api", "openmp"))
        GTEST_SKIP() << "KOKKOS OpenMP backend not enabled";
    // if KOKKOS has GPU support enabled, it *must* be used. We cannot test OpenMP only.
    if (Info::has_accelerator_feature("KOKKOS", "api", "cuda") ||
        Info::has_accelerator_feature("KOKKOS", "api", "hip") ||
        Info::has_accelerator_feature("KOKKOS", "api", "sycl"))
        GTEST_SKIP() << "Cannot test KOKKOS/OpenMP with GPU support enabled";

    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo", "screen",
                         "-nocite",       "-k",   "on",   "t",     kokkos_omp_nthreads(),
                         "-sf",           "kk"};

    run_kokkos_test(args);
};

TEST(DihedralStyle, kokkos_omp_full)
{
    if (!Info::has_package("KOKKOS")) GTEST_SKIP();
    if (test_config.skip_tests.count(test_info_->name())) GTEST_SKIP();
    // skip entries may also be qualified by the KOKKOS package precision,
    // e.g. "kokkos_omp_full_single" skips only single precision KOKKOS builds
    if (test_config.skip_tests.count(std::string(test_info_->name()) + "_" + kokkos_precision()))
        GTEST_SKIP();
    // skip entries qualified with "_devicerng" apply only to builds where the
    // KOKKOS styles use the device random number generator
    if (Info::has_accelerator_feature("KOKKOS", "rng", "device") &&
        test_config.skip_tests.count(std::string(test_info_->name()) + "_devicerng"))
        GTEST_SKIP();
    // a style that cannot be tested with KOKKOS at all cannot be tested
    // with a full neighbor list either, so the plain "kokkos_omp"
    // skip entries apply here as well
    if (test_config.skip_tests.count("kokkos_omp")) GTEST_SKIP();
    if (test_config.skip_tests.count("kokkos_omp_" + kokkos_precision()))
        GTEST_SKIP();
    if (Info::has_accelerator_feature("KOKKOS", "rng", "device") &&
        test_config.skip_tests.count("kokkos_omp_devicerng"))
        GTEST_SKIP();
    // this test requires the OpenMP backend of KOKKOS
    if (!Info::has_accelerator_feature("KOKKOS", "api", "openmp"))
        GTEST_SKIP() << "KOKKOS OpenMP backend not enabled";
    // if KOKKOS has GPU support enabled, it *must* be used. We cannot test OpenMP only.
    if (Info::has_accelerator_feature("KOKKOS", "api", "cuda") ||
        Info::has_accelerator_feature("KOKKOS", "api", "hip") ||
        Info::has_accelerator_feature("KOKKOS", "api", "sycl"))
        GTEST_SKIP() << "Cannot test KOKKOS/OpenMP with GPU support enabled";

    // exercise the NEIGHFLAG == FULL kernels of the KOKKOS package.  those are
    // what the GPU backends select by default, but they are never reached in a
    // CPU only test build, which always uses a half neighbor list with newton
    // on.  the KOKKOS package requires "newton off" with "neigh full", so the
    // newton settings of the input template must be overridden as well: an
    // index style variable defined with -var on the command line takes
    // precedence over the "variable ... index" definition inside the template
    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo", "screen", "-nocite",
                         "-k", "on", "t", kokkos_omp_nthreads(), "-sf", "kk",
                         "-pk", "kokkos", "neigh", "full", "newton", "off",
                         "-var", "newton_pair", "off", "-var", "newton_bond", "off"};

    kokkos_full_neigh = true;
    run_kokkos_test(args);
    kokkos_full_neigh = false;
};

TEST(DihedralStyle, kokkos_serial)
{
    if (!Info::has_package("KOKKOS")) GTEST_SKIP();
    if (test_config.skip_tests.count(test_info_->name())) GTEST_SKIP();
    // skip entries may also be qualified by the KOKKOS package precision,
    // e.g. "kokkos_serial_single" skips only single precision KOKKOS builds
    if (test_config.skip_tests.count(std::string(test_info_->name()) + "_" + kokkos_precision()))
        GTEST_SKIP();
    // skip entries qualified with "_devicerng" apply only to builds where the
    // KOKKOS styles use the device random number generator
    if (Info::has_accelerator_feature("KOKKOS", "rng", "device") &&
        test_config.skip_tests.count(std::string(test_info_->name()) + "_devicerng"))
        GTEST_SKIP();
    // this test requires the KOKKOS package compiled with only the Serial backend: when the
    // OpenMP (or a GPU) backend is enabled, the host execution space is not Serial
    if (!Info::has_accelerator_feature("KOKKOS", "api", "serial"))
        GTEST_SKIP() << "KOKKOS Serial backend not enabled";
    if (Info::has_accelerator_feature("KOKKOS", "api", "openmp") ||
        Info::has_accelerator_feature("KOKKOS", "api", "pthreads"))
        GTEST_SKIP() << "Cannot test KOKKOS/Serial with threading support enabled";
    if (Info::has_accelerator_feature("KOKKOS", "api", "cuda") ||
        Info::has_accelerator_feature("KOKKOS", "api", "hip") ||
        Info::has_accelerator_feature("KOKKOS", "api", "sycl"))
        GTEST_SKIP() << "Cannot test KOKKOS/Serial with GPU support enabled";

    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo", "screen",
                         "-nocite",       "-k",   "on",   "t",     "1",
                         "-sf",           "kk"};

    run_kokkos_test(args);
};

TEST(DihedralStyle, kokkos_serial_full)
{
    if (!Info::has_package("KOKKOS")) GTEST_SKIP();
    if (test_config.skip_tests.count(test_info_->name())) GTEST_SKIP();
    // skip entries may also be qualified by the KOKKOS package precision,
    // e.g. "kokkos_serial_full_single" skips only single precision KOKKOS builds
    if (test_config.skip_tests.count(std::string(test_info_->name()) + "_" + kokkos_precision()))
        GTEST_SKIP();
    // skip entries qualified with "_devicerng" apply only to builds where the
    // KOKKOS styles use the device random number generator
    if (Info::has_accelerator_feature("KOKKOS", "rng", "device") &&
        test_config.skip_tests.count(std::string(test_info_->name()) + "_devicerng"))
        GTEST_SKIP();
    // a style that cannot be tested with KOKKOS at all cannot be tested
    // with a full neighbor list either, so the plain "kokkos_serial"
    // skip entries apply here as well
    if (test_config.skip_tests.count("kokkos_serial")) GTEST_SKIP();
    if (test_config.skip_tests.count("kokkos_serial_" + kokkos_precision()))
        GTEST_SKIP();
    if (Info::has_accelerator_feature("KOKKOS", "rng", "device") &&
        test_config.skip_tests.count("kokkos_serial_devicerng"))
        GTEST_SKIP();
    // this test requires the KOKKOS package compiled with only the Serial backend: when the
    // OpenMP (or a GPU) backend is enabled, the host execution space is not Serial
    if (!Info::has_accelerator_feature("KOKKOS", "api", "serial"))
        GTEST_SKIP() << "KOKKOS Serial backend not enabled";
    if (Info::has_accelerator_feature("KOKKOS", "api", "openmp") ||
        Info::has_accelerator_feature("KOKKOS", "api", "pthreads"))
        GTEST_SKIP() << "Cannot test KOKKOS/Serial with threading support enabled";
    if (Info::has_accelerator_feature("KOKKOS", "api", "cuda") ||
        Info::has_accelerator_feature("KOKKOS", "api", "hip") ||
        Info::has_accelerator_feature("KOKKOS", "api", "sycl"))
        GTEST_SKIP() << "Cannot test KOKKOS/Serial with GPU support enabled";

    // exercise the NEIGHFLAG == FULL kernels of the KOKKOS package.  those are
    // what the GPU backends select by default, but they are never reached in a
    // CPU only test build, which always uses a half neighbor list with newton
    // on.  the KOKKOS package requires "newton off" with "neigh full", so the
    // newton settings of the input template must be overridden as well: an
    // index style variable defined with -var on the command line takes
    // precedence over the "variable ... index" definition inside the template
    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo", "screen", "-nocite",
                         "-k", "on", "t", "1", "-sf", "kk",
                         "-pk", "kokkos", "neigh", "full", "newton", "off",
                         "-var", "newton_pair", "off", "-var", "newton_bond", "off"};

    kokkos_full_neigh = true;
    run_kokkos_test(args);
    kokkos_full_neigh = false;
};

TEST(DihedralStyle, kokkos_gpu)
{
    if (!Info::has_package("KOKKOS")) GTEST_SKIP();
    if (test_config.skip_tests.count(test_info_->name())) GTEST_SKIP();
    // skip entries may also be qualified by the KOKKOS package precision,
    // e.g. "kokkos_gpu_single" skips only single precision KOKKOS builds
    if (test_config.skip_tests.count(std::string(test_info_->name()) + "_" + kokkos_precision()))
        GTEST_SKIP();
    // skip entries qualified with "_devicerng" apply only to builds where the
    // KOKKOS styles use the device random number generator
    if (Info::has_accelerator_feature("KOKKOS", "rng", "device") &&
        test_config.skip_tests.count(std::string(test_info_->name()) + "_devicerng"))
        GTEST_SKIP();
    // this test requires a GPU backend of the KOKKOS package
    if (!Info::has_accelerator_feature("KOKKOS", "api", "cuda") &&
        !Info::has_accelerator_feature("KOKKOS", "api", "hip") &&
        !Info::has_accelerator_feature("KOKKOS", "api", "sycl"))
        GTEST_SKIP() << "KOKKOS GPU backend not enabled";
    // transparently skip when no compatible GPU device is present
    if (!Info::has_kokkos_gpu_device())
        GTEST_SKIP() << "No compatible GPU device available";

    // use a half neighbor list so the GPU kernels run with the input's default
    // "newton on"; with the default "neigh full" the KOKKOS package requires
    // newton off, which the force-style input templates do not use
    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo",  "screen", "-nocite", "-k", "on",
                         "g",             "1",    "-sf",  "kk",     "-pk",    "kokkos",  "neigh",
                         "half", "newton", "on"};

    run_kokkos_test(args);
};

TEST(DihedralStyle, numdiff)
{
    if (!Info::has_package("EXTRA-FIX")) GTEST_SKIP();
    if (test_config.skip_tests.count(test_info_->name())) GTEST_SKIP();

    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo", "screen", "-nocite"};

    ::testing::internal::CaptureStdout();
    LAMMPS *lmp = nullptr;
    try {
        lmp = init_lammps(args, test_config, true);
    } catch (std::exception &e) {
        std::string output = ::testing::internal::GetCapturedStdout();
        if (verbose) std::cout << output;
        if (full_neigh_unsupported(e.what())) GTEST_SKIP() << e.what();
        FAIL() << e.what();
    }
    std::string output = ::testing::internal::GetCapturedStdout();
    if (verbose) std::cout << output;

    if (!lmp) {
        std::cerr << "One or more prerequisite styles are not available "
                     "in this LAMMPS configuration:\n";
        for (auto &prerequisite : test_config.prerequisites) {
            std::cerr << prerequisite.first << "_style " << prerequisite.second << "\n";
        }
        GTEST_SKIP();
    }

    EXPECT_THAT(output, StartsWith("LAMMPS ("));
    EXPECT_THAT(output, HasSubstr("Loop time"));

    // abort if running in parallel and not all atoms are local
    const int nlocal = lmp->atom->nlocal;
    ASSERT_EQ(lmp->atom->natoms, nlocal);

    if (!verbose) ::testing::internal::CaptureStdout();
    lmp->input->one("fix diff all numdiff 2 6.05504e-6");
    lmp->input->one("run 2 post no");
    if (!verbose) ::testing::internal::GetCapturedStdout();
    Fix *ifix = lmp->modify->get_fix_by_id("diff");
    if (ifix) {
        double epsilon = test_config.epsilon * 5.0e8;
        ErrorStats stats;
        double **f1 = lmp->atom->f;
        double **f2 = ifix->array_atom;
        SCOPED_TRACE("EXPECT FORCES: numdiff");
        for (int i = 0; i < nlocal; ++i) {
            EXPECT_FP_LE_WITH_EPS(f1[i][0], f2[i][0], epsilon);
            EXPECT_FP_LE_WITH_EPS(f1[i][1], f2[i][1], epsilon);
            EXPECT_FP_LE_WITH_EPS(f1[i][2], f2[i][2], epsilon);
        }
        if (print_stats)
            std::cerr << "numdiff  stats: " << stats << " epsilon: " << epsilon << std::endl;
    }
    if (!verbose) ::testing::internal::CaptureStdout();
    cleanup_lammps(lmp, test_config);
    if (!verbose) ::testing::internal::GetCapturedStdout();
}

TEST(DihedralStyle, extract)
{
    if (test_config.skip_tests.count(test_info_->name())) GTEST_SKIP();

    LAMMPS::argv args = {"DihedralStyle", "-log", "none", "-echo", "screen", "-nocite"};

    if (!verbose) ::testing::internal::CaptureStdout();
    LAMMPS *lmp = nullptr;
    try {
        lmp = init_lammps(args, test_config, true);
    } catch (std::exception &e) {
        if (!verbose) ::testing::internal::GetCapturedStdout();
        FAIL() << e.what();
    }
    if (!verbose) ::testing::internal::GetCapturedStdout();

    if (!lmp) {
        std::cerr << "One or more prerequisite styles are not available "
                     "in this LAMMPS configuration:\n";
        for (auto prerequisite : test_config.prerequisites) {
            std::cerr << prerequisite.first << "_style " << prerequisite.second << "\n";
        }
        GTEST_SKIP();
    }

    auto *dihedral = lmp->force->dihedral;
    void *ptr      = nullptr;
    int dim        = 0;
    for (auto extract : test_config.extract) {
        ptr = dihedral->extract(extract.first.c_str(), dim);
        EXPECT_NE(ptr, nullptr);
        EXPECT_EQ(dim, extract.second);
    }
    ptr = dihedral->extract("does_not_exist", dim);
    EXPECT_EQ(ptr, nullptr);

    if (!verbose) ::testing::internal::CaptureStdout();
    cleanup_lammps(lmp, test_config);
    if (!verbose) ::testing::internal::GetCapturedStdout();
}
