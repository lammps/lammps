/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

// tests for the write/history and read/history keywords of the BPM bond styles:
// the internal fix exists right after the bond_style command with the expected
// number of columns, the history is available on the setup step of a run, a run
// restarted from write_data + read/history reproduces a continuous run, and
// incorrect input is reported with an error message

#include "lammps.h"

#include "atom.h"
#include "fix.h"
#include "info.h"
#include "input.h"
#include "library.h"
#include "modify.h"
#include "platform.h"
#include "utils.h"
#include "variable.h"

#include "../testing/core.h"
#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <functional>
#include <string>
#include <vector>

using namespace LAMMPS_NS;

// whether to print verbose output (i.e. not capturing LAMMPS screen output).
bool verbose = false;

namespace {
const std::string DATA_FILE = "bpm_history_test.data";
const std::string HIST_FILE = "bpm_history_test.150.ref";
const std::string BAD_FILE  = "bpm_history_test.bad.ref";
} // namespace

class BPMHistoryTest : public LAMMPSTest {
protected:
    void SetUp() override
    {
        testbinary = "BPMHistoryTest";
        LAMMPSTest::SetUp();
        if (!Info::has_package("BPM")) GTEST_SKIP();
    }

    void TearDown() override
    {
        LAMMPSTest::TearDown();
        platform::unlink(DATA_FILE);
        platform::unlink(HIST_FILE);
        platform::unlink(BAD_FILE);
    }

    void commands(const std::vector<std::string> &lines)
    {
        for (const auto &line : lines)
            command(line);
    }

    // small fcc block of atoms with bonds between nearest neighbors
    void create_bonded_system(const std::string &atom_style, const std::string &newton_bond)
    {
        commands({"units lj", "atom_style " + atom_style, "boundary p p p",
                  "newton on " + newton_bond, "comm_modify vel yes cutoff 2.6",
                  "special_bonds lj 0.0 1.0 1.0 coul 0.0 1.0 1.0", "lattice fcc 1.41",
                  "region box block 0 4 0 4 0 4",
                  "create_box 1 box bond/types 1 extra/bond/per/atom 20 "
                  "extra/special/per/atom 50",
                  "create_atoms 1 box", "pair_style zero 1.0", "pair_coeff * *",
                  "neighbor 0.3 bin"});
        // bpm/sphere has per-atom masses set from the radius and density
        if (atom_style != "bpm/sphere") command("mass 1 1.0");
    }

    Fix *history_fix() { return lmp->modify->get_fix_by_id("hist"); }

    // settings shared by the continuous and the restarted run: the plastic
    // strain of bpm/spring/plastic evolves, and the neighbor lists are only
    // rebuilt at the start of each run, so that the current history is kept
    // only in the bond style and not in the per-atom arrays
    void run_settings()
    {
        commands({"bond_coeff 1 100.0 0 1.0 0.01", "neigh_modify every 1000 delay 0 check no",
                  "fix 1 all nve", "timestep 0.005", "variable ke equal ke",
                  "variable pxx equal pxx", "variable pyy equal pyy", "variable pzz equal pzz"});
    }

    std::vector<double> thermo_values()
    {
        return {get_variable_value("ke"), get_variable_value("pxx"), get_variable_value("pyy"),
                get_variable_value("pzz")};
    }

    // run to step 150, write data and bond history, continue to step 300
    std::vector<double> continuous_run(const std::string &newton_bond)
    {
        BEGIN_HIDE_OUTPUT();
        create_bonded_system("bond", newton_bond);
        commands({"velocity all create 0.5 87287 loop all", "create_bonds many all all 1 0.0 1.2",
                  "bond_style bpm/spring/plastic break no smooth no write/history hist 50"});
        run_settings();
        commands({"run 150", "write_data " + DATA_FILE,
                  "dump h all local 50 bpm_history_test.*.ref f_hist[*]",
                  "dump_modify h format float %.17g", "run 0", "undump h", "run 150"});
        auto values = thermo_values();
        command("clear");
        END_HIDE_OUTPUT();
        return values;
    }

    // restart from the data file at step 150, with or without the bond history
    std::vector<double> restarted_run(const std::string &newton_bond, bool use_history)
    {
        std::string history = use_history ? " read/history " + HIST_FILE : "";
        BEGIN_HIDE_OUTPUT();
        commands({"units lj", "atom_style bond", "boundary p p p", "newton on " + newton_bond,
                  "comm_modify vel yes cutoff 2.6",
                  "special_bonds lj 0.0 1.0 1.0 coul 0.0 1.0 1.0", "pair_style zero 1.0",
                  "bond_style bpm/spring/plastic break no smooth no" + history,
                  "read_data " + DATA_FILE + " extra/bond/per/atom 20 extra/special/per/atom 50",
                  "pair_coeff * *", "reset_timestep 150", "neighbor 0.3 bin"});
        run_settings();
        command("run 150");
        auto values = thermo_values();
        command("clear");
        END_HIDE_OUTPUT();
        return values;
    }

    static double max_rel_diff(const std::vector<double> &a, const std::vector<double> &b)
    {
        double maxdiff = 0.0;
        for (std::size_t i = 0; i < a.size(); ++i)
            maxdiff = std::max(maxdiff, std::fabs(a[i] - b[i]) /
                                            std::max({std::fabs(a[i]), std::fabs(b[i]), 1.0e-300}));
        return maxdiff;
    }

    // copy the history file and apply an edit to each line
    static void write_modified_history(const std::string &from, const std::string &to,
                                       const std::function<std::string(int, const std::string &)> &edit)
    {
        std::ifstream in(from);
        std::ofstream out(to);
        std::string line;
        int n = 0;
        while (std::getline(in, line)) {
            auto newline = edit(++n, line);
            if (!newline.empty()) out << newline << "\n";
        }
    }
};

// the internal fix exists right after the bond_style command, so that a dump
// command can refer to it, and has 2 + the number of history values as columns

TEST_F(BPMHistoryTest, FixColumns)
{
    BEGIN_HIDE_OUTPUT();
    create_bonded_system("bond", "off");
    END_HIDE_OUTPUT();

    struct {
        const char *style;
        int ncolumns;
    } cases[] = {{"bpm/spring", 3}, {"bpm/spring/plastic", 4}, {"bpm/zero", 3}};

    for (const auto &c : cases) {
        BEGIN_HIDE_OUTPUT();
        command(std::string("bond_style ") + c.style + " write/history hist 100");
        END_HIDE_OUTPUT();
        auto *fix = history_fix();
        ASSERT_NE(fix, nullptr) << c.style;
        EXPECT_EQ(fix->local_flag, 1) << c.style;
        EXPECT_EQ(fix->size_local_cols, c.ncolumns) << c.style;
        // the dump command expands the wildcard with the number of columns
        BEGIN_HIDE_OUTPUT();
        command("dump h all local 100 bpm_history_test.*.ref f_hist[*]");
        command("undump h");
        command("bond_style zero");
        END_HIDE_OUTPUT();
        EXPECT_EQ(history_fix(), nullptr) << c.style;
    }

    // bpm/peri always writes three history values, independent of the models
    BEGIN_HIDE_OUTPUT();
    command("bond_style bpm/peri write/history hist 100");
    END_HIDE_OUTPUT();
    ASSERT_NE(history_fix(), nullptr);
    EXPECT_EQ(history_fix()->size_local_cols, 5);
}

// for bpm/rotational, the number of history values depends on the damping style

TEST_F(BPMHistoryTest, FixColumnsRotational)
{
    BEGIN_HIDE_OUTPUT();
    create_bonded_system("bpm/sphere", "off");
    command("bond_style bpm/rotational damping dem write/history hist 100");
    END_HIDE_OUTPUT();
    ASSERT_NE(history_fix(), nullptr);
    EXPECT_EQ(history_fix()->size_local_cols, 6);

    BEGIN_HIDE_OUTPUT();
    command("bond_style bpm/rotational damping derivative write/history hist 100");
    END_HIDE_OUTPUT();
    ASSERT_NE(history_fix(), nullptr);
    EXPECT_EQ(history_fix()->size_local_cols, 9);
}

// the history of all bonds is available on the setup step of a run

TEST_F(BPMHistoryTest, SetupStep)
{
    for (const auto *newton_bond : {"off", "on"}) {
        BEGIN_HIDE_OUTPUT();
        create_bonded_system("bond", newton_bond);
        commands({"create_bonds many all all 1 0.0 1.2", "bond_style bpm/spring break no smooth no write/history hist 1",
                  "bond_coeff 1 1.0 0 0.1", "run 0 post no"});
        END_HIDE_OUTPUT();
        ASSERT_NE(history_fix(), nullptr);
        ASSERT_GT(lmp->atom->nbonds, 0);
        EXPECT_EQ(history_fix()->size_local_rows, lmp->atom->nbonds) << "newton bond " << newton_bond;
        BEGIN_HIDE_OUTPUT();
        command("clear");
        END_HIDE_OUTPUT();
    }
}

// a run restarted from write_data + read/history reproduces a continuous run

TEST_F(BPMHistoryTest, RoundTrip)
{
    for (const auto *newton_bond : {"off", "on"}) {
        auto reference = continuous_run(newton_bond);

        // the history file contains all bonds in full precision
        std::ifstream in(HIST_FILE);
        ASSERT_TRUE(in.good()) << "newton bond " << newton_bond;

        auto restarted = restarted_run(newton_bond, true);
        EXPECT_LT(max_rel_diff(reference, restarted), 1.0e-10) << "newton bond " << newton_bond;

        // control: without the bond history the results differ
        auto nohistory = restarted_run(newton_bond, false);
        EXPECT_GT(max_rel_diff(reference, nohistory), 1.0e-3) << "newton bond " << newton_bond;
    }
}

// incorrect use of the keywords and incorrect history files are reported

TEST_F(BPMHistoryTest, Errors)
{
    BEGIN_HIDE_OUTPUT();
    create_bonded_system("bond", "off");
    END_HIDE_OUTPUT();

    TEST_FAILURE(".*ERROR: Illegal bond_style bpm read/history command: missing argument.*",
                 command("bond_style bpm/spring read/history"););
    TEST_FAILURE(".*ERROR: Illegal bond_style bpm write/history command: missing argument.*",
                 command("bond_style bpm/spring write/history hist"););
    TEST_FAILURE(".*ERROR: Invalid bond_style bpm write/history frequency 0.*",
                 command("bond_style bpm/spring write/history hist 0"););
    TEST_FAILURE(".*ERROR.*: Cannot read BPM bond history file no_such_file.ref.*",
                 command("bond_style bpm/spring read/history no_such_file.ref"););

    BEGIN_HIDE_OUTPUT();
    command("clear");
    END_HIDE_OUTPUT();

    // write a valid history file for bpm/spring/plastic, then modify it
    continuous_run("off");

    // bond style with a different number of history values
    auto read_with = [&](const std::string &style, const std::string &file) {
        commands({"units lj", "atom_style bond", "boundary p p p", "newton on off",
                  "comm_modify vel yes cutoff 2.6",
                  "special_bonds lj 0.0 1.0 1.0 coul 0.0 1.0 1.0", "pair_style zero 1.0",
                  "bond_style " + style + " read/history " + file,
                  "read_data " + DATA_FILE + " extra/bond/per/atom 20 extra/special/per/atom 50",
                  "pair_coeff * *"});
    };

    BEGIN_HIDE_OUTPUT();
    read_with("bpm/spring break no smooth no", HIST_FILE);
    command("bond_coeff 1 1.0 0 1.0");
    END_HIDE_OUTPUT();
    TEST_FAILURE(".*ERROR: BPM bond history file .* has 4 columns, bond style bpm/spring needs 3.*",
                 command("run 0 post no"););
    BEGIN_HIDE_OUTPUT();
    command("clear");
    END_HIDE_OUTPUT();

    // one bond missing
    std::string nbonds;
    write_modified_history(HIST_FILE, BAD_FILE, [&](int n, const std::string &line) {
        if (n == 4) {
            nbonds = line;
            return std::to_string(std::stol(line) - 1);
        }
        if (n == 10) return std::string();
        return line;
    });
    BEGIN_HIDE_OUTPUT();
    read_with("bpm/spring/plastic break no smooth no", BAD_FILE);
    command("bond_coeff 1 100.0 0 1.0 0.01");
    END_HIDE_OUTPUT();
    TEST_FAILURE(".*ERROR: BPM bond history file .* has [0-9]+ bonds, bond style "
                 "bpm/spring/plastic has " + nbonds + ".*",
                 command("run 0 post no"););
    BEGIN_HIDE_OUTPUT();
    command("clear");
    END_HIDE_OUTPUT();

    // atom IDs written with the default dump local format for large numbers
    write_modified_history(HIST_FILE, BAD_FILE, [](int n, const std::string &line) {
        if (n == 10) return std::string("1e+06 2 1.0 0.0");
        return line;
    });
    BEGIN_HIDE_OUTPUT();
    read_with("bpm/spring/plastic break no smooth no", BAD_FILE);
    command("bond_coeff 1 100.0 0 1.0 0.01");
    END_HIDE_OUTPUT();
    TEST_FAILURE(".*ERROR: Error in bond 1 in BPM bond history file .*: Not a valid integer.*",
                 command("run 0 post no"););
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    ::testing::InitGoogleMock(&argc, argv);

    // handle arguments passed via environment variable
    if (const char *var = getenv("TEST_ARGS")) {
        std::vector<std::string> env = utils::split_words(var);
        for (const auto &arg : env) {
            if (arg == "-v") verbose = true;
        }
    }

    if ((argc > 1) && (strcmp(argv[1], "-v") == 0)) verbose = true;

    int rv = RUN_ALL_TESTS();

    // finalize the KOKKOS package explicitly, same as the other test drivers
    lammps_kokkos_finalize();

    MPI_Finalize();
    return rv;
}
