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

#include "../testing/core.h"

#include "atom.h"
#include "fix.h"
#include "info.h"
#include "lammps.h"
#include "library.h"
#include "modify.h"
#include "platform.h"
#include "utils.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mpi.h>
#include <string>
#include <vector>

// whether to print verbose output (i.e. not capturing LAMMPS screen output).
bool verbose = false;

namespace LAMMPS_NS {

using ::testing::StrEq;

// fix bond/react is tested with a single reaction A + M -> A-M between two
// unbonded atoms of types 1 (A) and 2 (M).  both atoms change to type 3, so
// that each atom can react only once.  there is no time integration fix, so
// the atoms do not move and the candidate pairs are fully determined by the
// geometry.  the choice among the candidates depends on the partner mode and
// on the random seeds.

static const char *pre_template  = "# A + M unreacted\n\n2 atoms\n\n"
                                   "Coords\n\n1 0.0 0.0 0.0\n2 1.0 0.0 0.0\n\n"
                                   "Types\n\n1 1\n2 2\n";
static const char *post_template = "# A + M reacted\n\n2 atoms\n1 bonds\n\n"
                                   "Coords\n\n1 0.0 0.0 0.0\n2 1.0 0.0 0.0\n\n"
                                   "Types\n\n1 3\n2 3\n\n"
                                   "Bonds\n\n1 1 1 2\n";
static const char *map_file      = "# A + M\n\n2 equivalences\n\n"
                                   "InitiatorIDs\n\n1\n2\n\n"
                                   "Equivalences\n\n1 1\n2 2\n";

class FixBondReactTest : public LAMMPSTest {
protected:
    void SetUp() override
    {
        testbinary = "FixBondReactTest";
        LAMMPSTest::SetUp();
        write_file("fix_bond_react_pre.mol", pre_template);
        write_file("fix_bond_react_post.mol", post_template);
        write_file("fix_bond_react.map", map_file);
    }

    void TearDown() override
    {
        LAMMPSTest::TearDown();
        platform::unlink("fix_bond_react_pre.mol");
        platform::unlink("fix_bond_react_post.mol");
        platform::unlink("fix_bond_react.map");
    }

    static void write_file(const char *name, const char *text)
    {
        FILE *fp = fopen(name, "w");
        fputs(text, fp);
        fclose(fp);
    }

    bool have_styles() const
    {
        return info->has_style("atom", "molecular") && info->has_style("fix", "bond/react");
    }

    // periodic 10x10x10 box with pair style cutoff 2.0.  each test case is
    // set up from scratch, so it can be repeated with different seeds.

    void create_system(const std::string &newton = "on")
    {
        BEGIN_HIDE_OUTPUT();
        command("clear");
        command("newton " + newton);
        command("units lj");
        command("atom_style molecular");
        command("region box block 0 10 0 10 0 10");
        command("create_box 3 box bond/types 1 extra/bond/per/atom 2 extra/special/per/atom 4");
        command("mass * 1.0");
        command("pair_style zero 2.0");
        command("pair_coeff * *");
        command("bond_style zero");
        command("bond_coeff *");
        command("molecule pre fix_bond_react_pre.mol");
        command("molecule post fix_bond_react_post.mol");
        END_HIDE_OUTPUT();
    }

    // atom IDs are assigned consecutively starting from 1

    void add_atom(int type, double x, double y, double z)
    {
        command(fmt::format("create_atoms {} single {} {} {} units box", type, x, y, z));
    }

    // fix bond/react with the given common and reaction keywords, Rmax = 1.5 and prob 1.0

    void add_fix(const std::string &keywords, int seed = 1234, const std::string &rxn_keywords = "")
    {
        command(fmt::format("fix rxn all bond/react reset_mol_ids no {} react r1 all 1 0.0 1.5 "
                            "pre post fix_bond_react.map prob 1.0 {} {}",
                            keywords, seed, rxn_keywords));
    }

    // sorted list of all bonds as strings "type:atom1-atom2" with atom1 < atom2

    std::string bond_list()
    {
        bigint num = lmp->atom->nbonds;
        std::vector<tagint> data(3 * num);
        lammps_gather_bonds(lmp, data.data());
        std::vector<std::string> entries;
        for (bigint i = 0; i < num; ++i) {
            auto *entry = &data[3 * i];
            entries.push_back(fmt::format("{}:{}-{}", entry[0], std::min(entry[1], entry[2]),
                                          std::max(entry[1], entry[2])));
        }
        std::sort(entries.begin(), entries.end());
        return utils::join_words(entries, " ");
    }

    // cumulative number of reactions

    double reacted() { return lmp->modify->get_fix_by_id("rxn")->compute_vector(0); }

    // atom 1 (M) has two eligible partners, atom 2 (A) at distance 1.0 and
    // atom 3 (A) at distance 1.3.  atoms 2 and 3 are 1.64 apart.

    void create_two_partners(const std::string &keywords, int seed)
    {
        create_system();
        BEGIN_HIDE_OUTPUT();
        add_atom(2, 5.0, 5.0, 5.0);
        add_atom(1, 6.0, 5.0, 5.0);
        add_atom(1, 5.0, 6.3, 5.0);
        add_fix(keywords, seed);
        command("run 1 post no");
        END_HIDE_OUTPUT();
    }
};

// with the default partner mode, atom 1 always reacts with its closest
// eligible partner

TEST_F(FixBondReactTest, PartnerClosest)
{
    if (!have_styles()) GTEST_SKIP();

    for (const std::string keywords : {"", "partner closest"}) {
        for (int seed = 1; seed <= 5; ++seed) {
            create_two_partners(keywords, seed);
            EXPECT_THAT(bond_list(), StrEq("1:1-2")) << keywords << " seed " << seed;
            EXPECT_EQ(reacted(), 1.0);
        }
    }
}

// with 'partner all' and 'partner random' both pairs are candidates.  they
// share atom 1, so only one of them reacts, and which one depends on the seeds.

TEST_F(FixBondReactTest, PartnerAll)
{
    if (!have_styles()) GTEST_SKIP();

    int nfar = 0;
    for (int seed = 1; seed <= 20; ++seed) {
        create_two_partners("partner all", seed);
        const auto bonds = bond_list();
        EXPECT_THAT(bonds, ::testing::AnyOf(StrEq("1:1-2"), StrEq("1:1-3"))) << "seed " << seed;
        EXPECT_EQ(reacted(), 1.0);
        if (bonds == "1:1-3") ++nfar;
    }
    EXPECT_GT(nfar, 0);
    EXPECT_LT(nfar, 20);
}

TEST_F(FixBondReactTest, PartnerRandom)
{
    if (!have_styles()) GTEST_SKIP();

    int nfar = 0;
    for (int seed = 1; seed <= 20; ++seed) {
        create_two_partners(fmt::format("partner random {}", seed + 100), seed);
        const auto bonds = bond_list();
        EXPECT_THAT(bonds, ::testing::AnyOf(StrEq("1:1-2"), StrEq("1:1-3"))) << "seed " << seed;
        EXPECT_EQ(reacted(), 1.0);
        if (bonds == "1:1-3") ++nfar;
    }
    EXPECT_GT(nfar, 0);
    EXPECT_LT(nfar, 20);
}

// atoms 1 (A) and 2 (M) are an eligible pair and each of them has one more
// neighbor of type 3 that cannot react.  with 'partner random' the pair is
// attempted only if atom 1 or atom 2 draws the other one, which happens with
// probability 3/4.  the other partner modes always attempt the pair.

TEST_F(FixBondReactTest, RandomEncounterCanMiss)
{
    if (!have_styles()) GTEST_SKIP();

    const std::vector<std::string> modes = {"partner closest", "partner all", "partner random"};
    for (const auto &mode : modes) {
        int nmissed = 0;
        for (int seed = 1; seed <= 40; ++seed) {
            create_system();
            BEGIN_HIDE_OUTPUT();
            add_atom(1, 5.0, 5.0, 5.0);
            add_atom(2, 6.0, 5.0, 5.0);
            add_atom(3, 4.0, 5.0, 5.0);
            add_atom(3, 7.0, 5.0, 5.0);
            if (mode == "partner random")
                add_fix(fmt::format("partner random {}", seed), seed);
            else
                add_fix(mode, seed);
            command("run 1 post no");
            END_HIDE_OUTPUT();
            if (lmp->atom->nbonds == 0) {
                ++nmissed;
            } else {
                EXPECT_THAT(bond_list(), StrEq("1:1-2")) << mode << " seed " << seed;
            }
        }
        if (mode == "partner random") {
            EXPECT_GT(nmissed, 0);
            EXPECT_LT(nmissed, 40);
        } else {
            EXPECT_EQ(nmissed, 0) << mode;
        }
    }
}

// a pair across a periodic boundary reacts once for every partner mode and
// for both newton settings

TEST_F(FixBondReactTest, PeriodicPair)
{
    if (!have_styles()) GTEST_SKIP();

    const std::vector<std::string> modes = {"partner closest", "partner all", "partner random 5"};
    for (const std::string newton : {"on", "off"}) {
        for (const auto &mode : modes) {
            create_system(newton);
            BEGIN_HIDE_OUTPUT();
            add_atom(1, 9.6, 5.0, 5.0);
            add_atom(2, 0.4, 5.0, 5.0);
            add_fix(mode);
            command("run 2 post no");
            END_HIDE_OUTPUT();

            // with 'partner random' each atom draws the other one, the only neighbor.
            // with newton_bond off, atom->nbonds counts each created bond twice, so
            // the bond list cannot be gathered.
            if (newton == "on") EXPECT_THAT(bond_list(), StrEq("1:1-2")) << mode;
            EXPECT_EQ(reacted(), 1.0) << mode << " newton " << newton;
        }
    }
}

// stabilize_steps sets the time during which reacted atoms cannot react again
// and may be used without the stabilization keyword

TEST_F(FixBondReactTest, StabilizeStepsWithoutStabilization)
{
    if (!have_styles()) GTEST_SKIP();

    create_system();
    BEGIN_HIDE_OUTPUT();
    add_atom(1, 5.0, 5.0, 5.0);
    add_atom(2, 6.0, 5.0, 5.0);
    add_fix("", 1234, "stabilize_steps 10");
    command("run 1 post no");
    END_HIDE_OUTPUT();

    EXPECT_THAT(bond_list(), StrEq("1:1-2"));
}

TEST_F(FixBondReactTest, InvalidArguments)
{
    if (!have_styles()) GTEST_SKIP();

    create_system();

    TEST_FAILURE(".*ERROR: Unknown option nearest for 'partner' keyword.*",
                 add_fix("partner nearest"););
    TEST_FAILURE(".*ERROR: Fix bond/react partner random seed must be positive.*",
                 add_fix("partner random 0"););
    TEST_FAILURE(".*ERROR: Fix bond/react partner random seed must be positive.*",
                 add_fix("partner random -3"););
    TEST_FAILURE(".*ERROR: Expected integer parameter instead of 'react'.*",
                 add_fix("partner random"););
}

} // namespace LAMMPS_NS

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    ::testing::InitGoogleMock(&argc, argv);

    // handle arguments passed via environment variable
    if (const char *var = getenv("TEST_ARGS")) {
        std::vector<std::string> env = LAMMPS_NS::utils::split_words(var);
        for (auto arg : env) {
            if (arg == "-v") verbose = true;
        }
    }

    if ((argc > 1) && (strcmp(argv[1], "-v") == 0)) verbose = true;

    int rv = RUN_ALL_TESTS();
    MPI_Finalize();
    return rv;
}
