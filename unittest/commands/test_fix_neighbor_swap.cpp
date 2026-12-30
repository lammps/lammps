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

// Unit tests for fix neighbor/swap:
// - actual atom type assignment in 'types' mode (accept, reject rollback, >2 types, region)
// - 1-based charge and per-atom mass tables in both 'types' and 'diff' modes
// - 'ke no' with polydisperse per-atom rmass (no NULL dereference, rmass/v preserved)
// - 'ke yes' accept/reject rmass handling, 3D velocity rescaling, and ghost forward_comm
// - 'diff' and 'types' unequal pair cutoff detection and neighbor list rebuild
// - re-init without leaks, pair_style none safety, and input/property validation
// Can be run with 1, 2, or 4 MPI ranks.

#include "atom.h"
#include "comm.h"
#include "exceptions.h"
#include "fix.h"
#include "input.h"
#include "lammps.h"
#include "modify.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include "../testing/test_mpi_main.h"

#include <cmath>
#include <memory>

namespace LAMMPS_NS {

namespace {
using Lines = std::vector<std::string>;
using ::testing::HasSubstr;

struct AtomProps {
    int type;
    double q;
    double rmass;
    double vx;
    double vy;
    double vz;
};

std::unique_ptr<LAMMPS> make_lmp()
{
    const char *args[] = {"test_fix_neighbor_swap", "-log", "none", "-echo", "none", "-nocite"};
    return std::make_unique<LAMMPS>(6, (char **)args, MPI_COMM_WORLD);
}

void run_lines(LAMMPS *lmp, const Lines &lines)
{
    for (const auto &cmd : lines)
        lmp->input->one(cmd);
}

void expect_lmp_error_substr(LAMMPS *lmp, const std::string &cmd, const std::string &substr)
{
    bool threw = false;
    try {
        lmp->input->one(cmd);
    } catch (const LAMMPSException &e) {
        threw = true;
        EXPECT_THAT(e.what(), HasSubstr(substr));
    }
    EXPECT_TRUE(threw) << "Expected LAMMPSException containing '" << substr << "' for: " << cmd;
}

AtomProps get_atom_props(LAMMPS *lmp, tagint target_tag)
{
    int local_found      = 0;
    int local_type       = 0;
    double local_vals[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    Atom *atom           = lmp->atom;
    for (int i = 0; i < atom->nlocal; ++i) {
        if (atom->tag[i] == target_tag) {
            local_found   = 1;
            local_type    = atom->type[i];
            local_vals[0] = atom->q_flag ? atom->q[i] : 0.0;
            local_vals[1] = atom->rmass_flag ? atom->rmass[i] : 0.0;
            local_vals[2] = atom->v[i][0];
            local_vals[3] = atom->v[i][1];
            local_vals[4] = atom->v[i][2];
            break;
        }
    }
    int global_found      = 0;
    int global_type       = 0;
    double global_vals[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    MPI_Allreduce(&local_found, &global_found, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&local_type, &global_type, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(local_vals, global_vals, 5, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    EXPECT_EQ(global_found, 1) << "Expected unique owner for atom tag " << target_tag;
    return {global_type,    global_vals[0], global_vals[1],
            global_vals[2], global_vals[3], global_vals[4]};
}

// Three-atom non-periodic setup: atoms 1 and 2 are in group 'mobile' and share a
// Voronoi face, while atom 3 is a spectator outside 'mobile' so swap pair (1, 2)
// is 100% deterministic in both 'types' and 'diff' modes.
Lines three_atom_base(int ntypes, int t1, int t2, int t3, const std::string &atom_style = "atomic")
{
    int nprocs = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    Lines lines = {
        "units lj",
        "atom_style " + atom_style,
        "atom_modify map array",
        "boundary f f f",
    };
    // Force atom 1 (x=3.5) and atoms 2,3 (x=4.5, 5.5) onto different MPI ranks when np == 2
    if (nprocs == 2) lines.push_back("processors 2 1 1");
    lines.push_back("region box block 0 8 0 8 0 8 units box");
    lines.push_back(fmt::format("create_box {} box", ntypes));
    lines.push_back(fmt::format("create_atoms {} single 3.5 4.0 4.0 units box", t1));
    lines.push_back(fmt::format("create_atoms {} single 4.5 4.0 4.0 units box", t2));
    lines.push_back(fmt::format("create_atoms {} single 5.5 4.0 4.0 units box", t3));
    lines.push_back("group mobile id 1 2");
    lines.push_back("neighbor 0.1 bin");
    lines.push_back("comm_modify cutoff 3.0");
    return lines;
}

TEST(FixNeighborSwap, Types12SwapsInsteadOfNoop)
{
    auto lmp = make_lmp();
    run_lines(lmp.get(), three_atom_base(3, 1, 2, 3));
    run_lines(lmp.get(), {
                             "mass * 1.0",
                             "pair_style lj/cut 2.5",
                             "pair_coeff * * 0.0 1.0",
                             "compute vor all voronoi/atom neighbors yes",
                             "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types 1 2",
                             "run 1",
                         });

    Fix *sw = lmp->modify->get_fix_by_id("sw");
    ASSERT_NE(sw, nullptr);
    EXPECT_DOUBLE_EQ(sw->compute_vector(0), 1.0);
    EXPECT_DOUBLE_EQ(sw->compute_vector(1), 1.0);
    EXPECT_EQ(get_atom_props(lmp.get(), 1).type, 2);
    EXPECT_EQ(get_atom_props(lmp.get(), 2).type, 1);
    EXPECT_EQ(get_atom_props(lmp.get(), 3).type, 3);
}

TEST(FixNeighborSwap, Types21ControlStillSwaps)
{
    auto lmp = make_lmp();
    run_lines(lmp.get(), three_atom_base(3, 2, 1, 3));
    run_lines(lmp.get(), {
                             "mass * 1.0",
                             "pair_style lj/cut 2.5",
                             "pair_coeff * * 0.0 1.0",
                             "compute vor all voronoi/atom neighbors yes",
                             "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types 2 1",
                             "run 1",
                         });

    Fix *sw = lmp->modify->get_fix_by_id("sw");
    ASSERT_NE(sw, nullptr);
    EXPECT_DOUBLE_EQ(sw->compute_vector(0), 1.0);
    EXPECT_DOUBLE_EQ(sw->compute_vector(1), 1.0);
    EXPECT_EQ(get_atom_props(lmp.get(), 1).type, 1);
    EXPECT_EQ(get_atom_props(lmp.get(), 2).type, 2);
    EXPECT_EQ(get_atom_props(lmp.get(), 3).type, 3);
}

TEST(FixNeighborSwap, Types56AcceptPreservesSpecies)
{
    auto lmp = make_lmp();
    run_lines(lmp.get(), three_atom_base(6, 5, 6, 3));
    run_lines(lmp.get(), {
                             "mass * 1.0",
                             "pair_style lj/cut 2.5",
                             "pair_coeff * * 0.0 1.0",
                             "compute vor all voronoi/atom neighbors yes",
                             "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types 5 6",
                             "run 1",
                         });

    Fix *sw = lmp->modify->get_fix_by_id("sw");
    ASSERT_NE(sw, nullptr);
    EXPECT_DOUBLE_EQ(sw->compute_vector(0), 1.0);
    EXPECT_DOUBLE_EQ(sw->compute_vector(1), 1.0);
    EXPECT_EQ(get_atom_props(lmp.get(), 1).type, 6);
    EXPECT_EQ(get_atom_props(lmp.get(), 2).type, 5);
    EXPECT_EQ(get_atom_props(lmp.get(), 3).type, 3);
}

TEST(FixNeighborSwap, Types56RejectRestoresSpecies)
{
    auto lmp = make_lmp();
    run_lines(lmp.get(), three_atom_base(6, 5, 6, 3));
    run_lines(lmp.get(), {
                             "mass * 1.0",
                             "pair_style lj/cut 1.5",
                             "pair_coeff * * 0.0 1.0 0.5",
                             "pair_coeff 3 5 1.0 1.1 1.5",
                             "compute vor all voronoi/atom neighbors yes",
                             "fix sw mobile neighbor/swap 1 2 12345 1.0e-4 1.0 vor types 5 6",
                             "run 1",
                         });

    Fix *sw = lmp->modify->get_fix_by_id("sw");
    ASSERT_NE(sw, nullptr);
    EXPECT_DOUBLE_EQ(sw->compute_vector(0), 2.0);
    EXPECT_DOUBLE_EQ(sw->compute_vector(1), 0.0);
    EXPECT_EQ(get_atom_props(lmp.get(), 1).type, 5);
    EXPECT_EQ(get_atom_props(lmp.get(), 2).type, 6);
    EXPECT_EQ(get_atom_props(lmp.get(), 3).type, 3);
}

TEST(FixNeighborSwap, TypesMultiSelectsActualType)
{
    auto lmp = make_lmp();
    run_lines(lmp.get(), three_atom_base(6, 5, 4, 3));
    run_lines(lmp.get(), {
                             "mass * 1.0",
                             "pair_style lj/cut 2.5",
                             "pair_coeff * * 0.0 1.0",
                             "compute vor all voronoi/atom neighbors yes",
                             "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types 5 6 4",
                             "run 1",
                         });

    Fix *sw = lmp->modify->get_fix_by_id("sw");
    ASSERT_NE(sw, nullptr);
    EXPECT_DOUBLE_EQ(sw->compute_vector(0), 1.0);
    EXPECT_DOUBLE_EQ(sw->compute_vector(1), 1.0);
    EXPECT_EQ(get_atom_props(lmp.get(), 1).type, 4);
    EXPECT_EQ(get_atom_props(lmp.get(), 2).type, 5);
    EXPECT_EQ(get_atom_props(lmp.get(), 3).type, 3);
}

TEST(FixNeighborSwap, Types56ChargeAcceptAndReject)
{
    // Accept
    {
        auto lmp = make_lmp();
        run_lines(lmp.get(), three_atom_base(6, 5, 6, 3, "charge"));
        run_lines(lmp.get(), {
                                 "mass * 1.0",
                                 "set type 5 charge 1.25",
                                 "set type 6 charge -0.75",
                                 "set type 3 charge 0.0",
                                 "pair_style lj/cut 2.5",
                                 "pair_coeff * * 0.0 1.0",
                                 "compute vor all voronoi/atom neighbors yes",
                                 "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types 5 6",
                                 "run 1",
                             });

        Fix *sw = lmp->modify->get_fix_by_id("sw");
        ASSERT_NE(sw, nullptr);
        EXPECT_DOUBLE_EQ(sw->compute_vector(1), 1.0);
        auto p1 = get_atom_props(lmp.get(), 1);
        auto p2 = get_atom_props(lmp.get(), 2);
        EXPECT_EQ(p1.type, 6);
        EXPECT_DOUBLE_EQ(p1.q, -0.75);
        EXPECT_EQ(p2.type, 5);
        EXPECT_DOUBLE_EQ(p2.q, 1.25);
    }

    // Reject
    {
        auto lmp = make_lmp();
        run_lines(lmp.get(), three_atom_base(6, 5, 6, 3, "charge"));
        run_lines(lmp.get(), {
                                 "mass * 1.0",
                                 "set type 5 charge 1.25",
                                 "set type 6 charge -0.75",
                                 "set type 3 charge 0.0",
                                 "pair_style lj/cut 1.5",
                                 "pair_coeff * * 0.0 1.0 0.5",
                                 "pair_coeff 3 5 1.0 1.1 1.5",
                                 "compute vor all voronoi/atom neighbors yes",
                                 "fix sw mobile neighbor/swap 1 1 12345 1.0e-4 1.0 vor types 5 6",
                                 "run 1",
                             });

        Fix *sw = lmp->modify->get_fix_by_id("sw");
        ASSERT_NE(sw, nullptr);
        EXPECT_DOUBLE_EQ(sw->compute_vector(0), 1.0);
        EXPECT_DOUBLE_EQ(sw->compute_vector(1), 0.0);
        auto p1 = get_atom_props(lmp.get(), 1);
        auto p2 = get_atom_props(lmp.get(), 2);
        EXPECT_EQ(p1.type, 5);
        EXPECT_DOUBLE_EQ(p1.q, 1.25);
        EXPECT_EQ(p2.type, 6);
        EXPECT_DOUBLE_EQ(p2.q, -0.75);
    }
}

TEST(FixNeighborSwap, DiffChargeAcceptAndRejectWithEmptyTypes)
{
    // Accept case: types 1, 2, 4 have 0 atoms; types 5, 6, 3 are populated
    {
        auto lmp = make_lmp();
        run_lines(lmp.get(), three_atom_base(6, 5, 6, 3, "charge"));
        run_lines(lmp.get(), {
                                 "mass * 1.0",
                                 "set type 5 charge 1.25",
                                 "set type 6 charge -0.75",
                                 "set type 3 charge 0.0",
                                 "pair_style lj/cut 2.5",
                                 "pair_coeff * * 0.0 1.0",
                                 "compute vor all voronoi/atom neighbors yes",
                                 "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor diff 5",
                                 "run 1",
                             });

        Fix *sw = lmp->modify->get_fix_by_id("sw");
        ASSERT_NE(sw, nullptr);
        EXPECT_DOUBLE_EQ(sw->compute_vector(1), 1.0);
        auto p1 = get_atom_props(lmp.get(), 1);
        auto p2 = get_atom_props(lmp.get(), 2);
        EXPECT_EQ(p1.type, 6);
        EXPECT_DOUBLE_EQ(p1.q, -0.75);
        EXPECT_EQ(p2.type, 5);
        EXPECT_DOUBLE_EQ(p2.q, 1.25);
    }

    // Reject case: verify both types and charges are restored cleanly
    {
        auto lmp = make_lmp();
        run_lines(lmp.get(), three_atom_base(6, 5, 6, 3, "charge"));
        run_lines(lmp.get(), {
                                 "mass * 1.0",
                                 "set type 5 charge 1.25",
                                 "set type 6 charge -0.75",
                                 "set type 3 charge 0.0",
                                 "pair_style lj/cut 1.5",
                                 "pair_coeff * * 0.0 1.0 0.5",
                                 "pair_coeff 3 5 1.0 1.1 1.5",
                                 "compute vor all voronoi/atom neighbors yes",
                                 "fix sw mobile neighbor/swap 1 1 12345 1.0e-4 1.0 vor diff 5",
                                 "run 1",
                             });

        Fix *sw = lmp->modify->get_fix_by_id("sw");
        ASSERT_NE(sw, nullptr);
        EXPECT_DOUBLE_EQ(sw->compute_vector(0), 1.0);
        EXPECT_DOUBLE_EQ(sw->compute_vector(1), 0.0);
        auto p1 = get_atom_props(lmp.get(), 1);
        auto p2 = get_atom_props(lmp.get(), 2);
        EXPECT_EQ(p1.type, 5);
        EXPECT_DOUBLE_EQ(p1.q, 1.25);
        EXPECT_EQ(p2.type, 6);
        EXPECT_DOUBLE_EQ(p2.q, -0.75);
    }
}

TEST(FixNeighborSwap, DiffAndTypesUnequalCutoffsRebuildNeighborList)
{
    for (const std::string mode : {"diff 5", "types 5 6"}) {
        auto lmp = make_lmp();
        run_lines(lmp.get(), three_atom_base(6, 5, 6, 3));
        run_lines(lmp.get(), {
                                 "mass * 1.0",
                                 "pair_style lj/cut 1.5",
                                 "pair_coeff * * 0.0 1.0 0.5",
                                 "pair_coeff 3 5 1.0 1.1 1.5",
                                 "compute vor all voronoi/atom neighbors yes",
                                 "fix sw mobile neighbor/swap 1 1 12345 1.0e-4 1.0 vor " + mode,
                                 "run 1",
                             });

        Fix *sw = lmp->modify->get_fix_by_id("sw");
        ASSERT_NE(sw, nullptr);
        EXPECT_DOUBLE_EQ(sw->compute_vector(0), 1.0);
        EXPECT_DOUBLE_EQ(sw->compute_vector(1), 0.0);
        EXPECT_EQ(get_atom_props(lmp.get(), 1).type, 5);
        EXPECT_EQ(get_atom_props(lmp.get(), 2).type, 6);
        EXPECT_EQ(get_atom_props(lmp.get(), 3).type, 3);
    }
}

TEST(FixNeighborSwap, SphereKeNoPreservesPolydisperseRmassAndVelocity)
{
    // Both atoms 2 and 3 have type 6 with DIFFERENT masses (1.5 vs 2.5) inside fix group 'all',
    // proving 'ke no' supports true polydisperse per-atom masses without error or corruption.
    for (const std::string mode : {"types 5 6 ke no", "diff 5 ke no"}) {
        auto lmp = make_lmp();
        run_lines(lmp.get(), three_atom_base(6, 5, 6, 6, "sphere"));
        run_lines(lmp.get(), {
                                 "set atom 1 mass 4.0",
                                 "set atom 2 mass 1.5",
                                 "set atom 3 mass 2.5",
                                 "velocity all set 1.0 -2.0 0.5",
                                 "pair_style lj/cut 2.5",
                                 "pair_coeff * * 0.0 1.0",
                                 "compute vor all voronoi/atom neighbors yes",
                                 "fix sw all neighbor/swap 1 1 12345 1.0 1.0 vor " + mode,
                                 "run 1",
                             });

        Fix *sw = lmp->modify->get_fix_by_id("sw");
        ASSERT_NE(sw, nullptr);
        EXPECT_DOUBLE_EQ(sw->compute_vector(1), 1.0);
        auto p1 = get_atom_props(lmp.get(), 1);
        auto p2 = get_atom_props(lmp.get(), 2);
        auto p3 = get_atom_props(lmp.get(), 3);
        // Atom 1's Voronoi neighbor is atom 2 (atom 3 is behind atom 2 along x)
        EXPECT_EQ(p1.type, 6);
        EXPECT_EQ(p2.type, 5);
        EXPECT_EQ(p3.type, 6);
        EXPECT_DOUBLE_EQ(p1.rmass, 4.0);
        EXPECT_DOUBLE_EQ(p2.rmass, 1.5);
        EXPECT_DOUBLE_EQ(p3.rmass, 2.5);
        EXPECT_DOUBLE_EQ(p1.vx, 1.0);
        EXPECT_DOUBLE_EQ(p1.vy, -2.0);
        EXPECT_DOUBLE_EQ(p1.vz, 0.5);
        EXPECT_DOUBLE_EQ(p2.vx, 1.0);
        EXPECT_DOUBLE_EQ(p2.vy, -2.0);
        EXPECT_DOUBLE_EQ(p2.vz, 0.5);
    }
}

TEST(FixNeighborSwap, SphereKeYesSwapsRmassAndConservesKE)
{
    for (const std::string mode : {"types 5 6 ke yes", "diff 5 ke yes"}) {
        auto lmp = make_lmp();
        run_lines(lmp.get(), three_atom_base(6, 5, 6, 3, "sphere"));
        run_lines(lmp.get(), {
                                 "set type 5 mass 4.0",
                                 "set type 6 mass 1.0",
                                 "set type 3 mass 2.0",
                                 "velocity all set 1.0 -2.0 0.5",
                                 "pair_style lj/cut 2.5",
                                 "pair_coeff * * 0.0 1.0",
                                 "compute vor all voronoi/atom neighbors yes",
                                 "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor " + mode,
                                 "run 1",
                             });

        Fix *sw = lmp->modify->get_fix_by_id("sw");
        ASSERT_NE(sw, nullptr);
        EXPECT_DOUBLE_EQ(sw->compute_vector(1), 1.0);
        auto p1 = get_atom_props(lmp.get(), 1);
        auto p2 = get_atom_props(lmp.get(), 2);
        EXPECT_EQ(p1.type, 6);
        EXPECT_EQ(p2.type, 5);
        EXPECT_DOUBLE_EQ(p1.rmass, 1.0);
        EXPECT_DOUBLE_EQ(p2.rmass, 4.0);
        EXPECT_NEAR(p1.vx, 2.0, 1.0e-12);
        EXPECT_NEAR(p1.vy, -4.0, 1.0e-12);
        EXPECT_NEAR(p1.vz, 1.0, 1.0e-12);
        EXPECT_NEAR(p2.vx, 0.5, 1.0e-12);
        EXPECT_NEAR(p2.vy, -1.0, 1.0e-12);
        EXPECT_NEAR(p2.vz, 0.25, 1.0e-12);
        const double ke_before = 0.5 * (4.0 + 1.0) * (1.0 + 4.0 + 0.25);
        const double ke_after  = 0.5 * p1.rmass * (p1.vx * p1.vx + p1.vy * p1.vy + p1.vz * p1.vz) +
                                0.5 * p2.rmass * (p2.vx * p2.vx + p2.vy * p2.vy + p2.vz * p2.vz);
        EXPECT_NEAR(ke_after, ke_before, 1.0e-12);
    }
}

TEST(FixNeighborSwap, SphereKeYesRejectRestoresRmassAndVelocity)
{
    for (const std::string mode : {"types 5 6 ke yes", "diff 5 ke yes"}) {
        auto lmp = make_lmp();
        run_lines(lmp.get(), three_atom_base(6, 5, 6, 3, "sphere"));
        run_lines(lmp.get(), {
                                 "set type 5 mass 4.0",
                                 "set type 6 mass 1.0",
                                 "set type 3 mass 2.0",
                                 "velocity all set 1.0 -2.0 0.5",
                                 "pair_style lj/cut 1.5",
                                 "pair_coeff * * 0.0 1.0 0.5",
                                 "pair_coeff 3 5 1.0 1.1 1.5",
                                 "compute vor all voronoi/atom neighbors yes",
                                 "fix sw mobile neighbor/swap 1 1 12345 1.0e-4 1.0 vor " + mode,
                                 "run 1",
                             });

        Fix *sw = lmp->modify->get_fix_by_id("sw");
        ASSERT_NE(sw, nullptr);
        EXPECT_DOUBLE_EQ(sw->compute_vector(0), 1.0);
        EXPECT_DOUBLE_EQ(sw->compute_vector(1), 0.0);
        auto p1 = get_atom_props(lmp.get(), 1);
        auto p2 = get_atom_props(lmp.get(), 2);
        EXPECT_EQ(p1.type, 5);
        EXPECT_EQ(p2.type, 6);
        EXPECT_DOUBLE_EQ(p1.rmass, 4.0);
        EXPECT_DOUBLE_EQ(p2.rmass, 1.0);
        EXPECT_DOUBLE_EQ(p1.vx, 1.0);
        EXPECT_DOUBLE_EQ(p1.vy, -2.0);
        EXPECT_DOUBLE_EQ(p1.vz, 0.5);
        EXPECT_DOUBLE_EQ(p2.vx, 1.0);
        EXPECT_DOUBLE_EQ(p2.vy, -2.0);
        EXPECT_DOUBLE_EQ(p2.vz, 0.5);
    }
}

TEST(FixNeighborSwap, ForwardCommSynchronizesGhostMass)
{
    auto lmp = make_lmp();
    run_lines(lmp.get(), three_atom_base(6, 5, 6, 3, "sphere"));
    run_lines(lmp.get(), {
                             "set type 5 mass 4.0",
                             "set type 6 mass 1.0",
                             "set type 3 mass 2.0",
                             "pair_style lj/cut 2.5",
                             "pair_coeff * * 0.0 1.0",
                             "compute vor all voronoi/atom neighbors yes",
                             "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types 5 6 ke yes",
                             "run 1",
                         });

    Fix *sw = lmp->modify->get_fix_by_id("sw");
    ASSERT_NE(sw, nullptr);
    EXPECT_EQ(sw->comm_forward, 2);

    // Poison every ghost atom's rmass and type, invoke FixNeighborSwap forward_comm,
    // and verify all ghost copies receive the exact post-swap type and rmass.
    Atom *atom              = lmp->atom;
    int local_ghost_checked = 0;
    for (int i = atom->nlocal; i < atom->nlocal + atom->nghost; ++i) {
        atom->type[i]  = 99;
        atom->rmass[i] = -99.0;
    }
    lmp->comm->forward_comm(sw);
    for (int i = atom->nlocal; i < atom->nlocal + atom->nghost; ++i) {
        if (atom->tag[i] == 1) {
            EXPECT_EQ(atom->type[i], 6);
            EXPECT_DOUBLE_EQ(atom->rmass[i], 1.0);
            local_ghost_checked++;
        } else if (atom->tag[i] == 2) {
            EXPECT_EQ(atom->type[i], 5);
            EXPECT_DOUBLE_EQ(atom->rmass[i], 4.0);
            local_ghost_checked++;
        }
    }
    int global_ghost_checked = 0;
    MPI_Allreduce(&local_ghost_checked, &global_ghost_checked, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    int nprocs = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    if (nprocs > 1) {
        EXPECT_GT(global_ghost_checked, 0);
    }
}

TEST(FixNeighborSwap, AtomicKeYesVelocityScalingDirection)
{
    auto lmp = make_lmp();
    run_lines(lmp.get(), three_atom_base(6, 5, 6, 3));
    run_lines(lmp.get(), {
                             "mass * 1.0",
                             "mass 5 4.0",
                             "mass 6 1.0",
                             "velocity all set 1.0 -2.0 0.5",
                             "pair_style lj/cut 2.5",
                             "pair_coeff * * 0.0 1.0",
                             "compute vor all voronoi/atom neighbors yes",
                             "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types 5 6 ke yes",
                             "run 1",
                         });

    auto p1 = get_atom_props(lmp.get(), 1);
    auto p2 = get_atom_props(lmp.get(), 2);
    EXPECT_EQ(p1.type, 6);
    EXPECT_EQ(p2.type, 5);
    EXPECT_NEAR(p1.vx, 2.0, 1.0e-12);
    EXPECT_NEAR(p1.vy, -4.0, 1.0e-12);
    EXPECT_NEAR(p1.vz, 1.0, 1.0e-12);
    EXPECT_NEAR(p2.vx, 0.5, 1.0e-12);
    EXPECT_NEAR(p2.vy, -1.0, 1.0e-12);
    EXPECT_NEAR(p2.vz, 0.25, 1.0e-12);
}

TEST(FixNeighborSwap, RegionBranchTypesAndMultiType)
{
    // Atom 1 (x=3.5, type 4) and atom 2 (x=4.5, type 5) are inside 'reg';
    // atom 3 (x=5.5, type 6) is outside 'reg'. All are in group 'all'.
    auto lmp = make_lmp();
    run_lines(lmp.get(), three_atom_base(6, 4, 5, 6));
    run_lines(lmp.get(),
              {
                  "mass * 1.0",
                  "region reg block 0 5.0 0 8.0 0 8.0 units box",
                  "pair_style lj/cut 2.5",
                  "pair_coeff * * 0.0 1.0",
                  "compute vor all voronoi/atom neighbors yes",
                  "fix sw all neighbor/swap 1 1 12345 1.0 1.0 vor region reg types 5 6 4",
                  "run 1",
              });

    Fix *sw = lmp->modify->get_fix_by_id("sw");
    ASSERT_NE(sw, nullptr);
    EXPECT_DOUBLE_EQ(sw->compute_vector(1), 1.0);
    EXPECT_EQ(get_atom_props(lmp.get(), 1).type, 5);
    EXPECT_EQ(get_atom_props(lmp.get(), 2).type, 4);
    EXPECT_EQ(get_atom_props(lmp.get(), 3).type, 6);
}

TEST(FixNeighborSwap, InconsistentAndMissingPropertiesRejected)
{
    // Inconsistent charge across atoms of the same type (cross-rank when np==2)
    {
        auto lmp = make_lmp();
        run_lines(lmp.get(), three_atom_base(6, 5, 5, 3, "charge"));
        run_lines(lmp.get(), {
                                 "mass * 1.0",
                                 "set atom 1 charge 1.0",
                                 "set atom 2 charge -1.0",
                                 "set atom 3 charge 0.0",
                                 "pair_style lj/cut 2.5",
                                 "pair_coeff * * 0.0 1.0",
                                 "compute vor all voronoi/atom neighbors yes",
                                 "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor diff 5",
                             });
        expect_lmp_error_substr(lmp.get(), "run 1", "same charge");
    }

    // Inconsistent rmass across atoms of the same type when ke yes
    {
        auto lmp = make_lmp();
        run_lines(lmp.get(), three_atom_base(6, 5, 5, 3, "sphere"));
        run_lines(lmp.get(), {
                                 "set atom 1 mass 4.0",
                                 "set atom 2 mass 1.0",
                                 "set atom 3 mass 2.0",
                                 "pair_style lj/cut 2.5",
                                 "pair_coeff * * 0.0 1.0",
                                 "compute vor all voronoi/atom neighbors yes",
                                 "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor diff 5 ke yes",
                             });
        expect_lmp_error_substr(lmp.get(), "run 1", "same");
    }

    // Explicit 'types' mode must still reject a missing swapped type when q_flag is set
    {
        auto lmp = make_lmp();
        run_lines(lmp.get(), three_atom_base(6, 5, 6, 3, "charge"));
        run_lines(lmp.get(), {
                                 "mass * 1.0",
                                 "set type 5 charge 1.0",
                                 "set type 6 charge -1.0",
                                 "set type 3 charge 0.0",
                                 "pair_style lj/cut 2.5",
                                 "pair_coeff * * 0.0 1.0",
                                 "compute vor all voronoi/atom neighbors yes",
                                 "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types 5 4",
                             });
        expect_lmp_error_substr(lmp.get(), "run 1", "At least one atom");
    }
}

TEST(FixNeighborSwap, RepeatedRunDiffMode)
{
    auto lmp = make_lmp();
    run_lines(lmp.get(), three_atom_base(6, 5, 6, 3, "charge"));
    run_lines(lmp.get(), {
                             "mass * 1.0",
                             "set type 5 charge 1.0",
                             "set type 6 charge -1.0",
                             "set type 3 charge 0.0",
                             "pair_style lj/cut 2.5",
                             "pair_coeff * * 0.0 1.0",
                             "compute vor all voronoi/atom neighbors yes",
                             "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor diff 5",
                             "run 1",
                             "run 1",
                         });

    Fix *sw = lmp->modify->get_fix_by_id("sw");
    ASSERT_NE(sw, nullptr);
    EXPECT_DOUBLE_EQ(sw->compute_vector(0), 2.0);
    EXPECT_DOUBLE_EQ(sw->compute_vector(1), 2.0);
    EXPECT_EQ(get_atom_props(lmp.get(), 1).type, 5);
    EXPECT_EQ(get_atom_props(lmp.get(), 2).type, 6);
}

TEST(FixNeighborSwap, ZeroRatesRejectsWithoutChangingTypes)
{
    auto lmp = make_lmp();
    run_lines(lmp.get(), three_atom_base(3, 1, 2, 3));
    run_lines(lmp.get(), {
                             "mass * 1.0",
                             "pair_style lj/cut 2.5",
                             "pair_coeff * * 0.0 1.0",
                             "compute vor all voronoi/atom neighbors yes",
                             "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor diff 1 rates 0 0 0",
                             "run 1",
                         });

    Fix *sw = lmp->modify->get_fix_by_id("sw");
    ASSERT_NE(sw, nullptr);
    EXPECT_DOUBLE_EQ(sw->compute_vector(0), 1.0);
    EXPECT_DOUBLE_EQ(sw->compute_vector(1), 0.0);
    EXPECT_EQ(get_atom_props(lmp.get(), 1).type, 1);
    EXPECT_EQ(get_atom_props(lmp.get(), 2).type, 2);
}

TEST(FixNeighborSwap, PairStyleNoneDoesNotSegfault)
{
    auto lmp = make_lmp();
    run_lines(lmp.get(), three_atom_base(3, 1, 2, 3));
    run_lines(lmp.get(), {
                             "mass * 1.0",
                             "pair_style none",
                             "compute vor all voronoi/atom neighbors yes",
                             "fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types 1 2",
                             "run 1",
                         });

    EXPECT_EQ(get_atom_props(lmp.get(), 1).type, 2);
    EXPECT_EQ(get_atom_props(lmp.get(), 2).type, 1);
}

TEST(FixNeighborSwap, InvalidArgumentsRejected)
{
    const std::vector<std::pair<std::string, std::string>> bad_cases = {
        {"fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor diff", "missing argument"},
        {"fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types", "missing argument"},
        {"fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types 1", "missing argument"},
        {"fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types diff 2", "at least 2 types"},
        {"fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types 1 ke no", "at least 2 types"},
        {"fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor types 1 2 types 2 3", "multiple times"},
        {"fix sw mobile neighbor/swap 1 1 12345 1.0 1.0 vor diff 1 types 1 2", "together"},
    };

    for (const auto &entry : bad_cases) {
        auto lmp = make_lmp();
        run_lines(lmp.get(), three_atom_base(3, 1, 2, 3));
        run_lines(lmp.get(), {
                                 "mass * 1.0",
                                 "compute vor all voronoi/atom neighbors yes",
                             });
        expect_lmp_error_substr(lmp.get(), entry.first, entry.second);
    }
}

} // namespace
} // namespace LAMMPS_NS
