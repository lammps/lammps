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

#include "domain.h"
#include "fix.h"
#include "force.h"
#include "library.h"
#include "modify.h"
#include "utils.h"

#include "gtest/gtest.h"

#include <cstdlib>
#include <cstring>
#include <mpi.h>
#include <string>
#include <vector>

// whether to print verbose output (i.e. not capturing LAMMPS screen output).
bool verbose = false;

namespace LAMMPS_NS {

// fix press/langevin must sample the isothermal-isobaric ensemble.  For N
// non-interacting atoms the volume follows a Gamma distribution with shape
// N+1 and scale kT/P: mean (N+1) kT/P and variance (N+1) (kT/P)^2.  This is
// a statistical property, so it cannot be checked with the short reference
// trajectories in unittest/force-styles.

class PressLangevinTest : public LAMMPSTest {
protected:
    void SetUp() override
    {
        testbinary = "PressLangevinTest";
        LAMMPSTest::SetUp();
    }

    // the box lengths and tilt factors divided by the x length
    std::vector<double> cell_shape()
    {
        const auto *d = lmp->domain;
        return {d->yprd / d->xprd, d->zprd / d->xprd, d->xy / d->xprd, d->xz / d->xprd,
                d->yz / d->xprd};
    }

    // run 8 atoms at kT/P = 75 volume units in a box with a volume of 600 and
    // check the volume mean and variance and that the shape of the box is kept
    void check_ideal_gas(const std::string &units, double temp, int seed,
                         const std::string &box = "block 0 7.5 0 8 0 10")
    {
        constexpr int natoms     = 8;
        constexpr double kt_by_p = 75.0;

        BEGIN_HIDE_OUTPUT();
        command("units " + units);
        command("region box " + box);
        command("create_box 1 box");
        const auto shape0 = cell_shape();
        command(fmt::format("create_atoms 1 random {} {} box", natoms, seed));
        command("mass 1 100.0");
        command("pair_style zero 0.25");
        command("pair_coeff * *");
        command("neighbor 0.3 bin");
        command(fmt::format("velocity all create {} {}", temp, seed + 1));
        command("fix motion all nve");
        const double press = lmp->force->boltz * temp / kt_by_p * lmp->force->nktv2p;
        command(fmt::format("fix bath all press/langevin iso {0} {0} 0.05 temp {1} {1} {2}",
                            press, temp, seed + 2));
        command("timestep 0.005");
        command("thermo 1000000");
        command("run 10000 post no");
        command("variable volume equal vol");
        command("fix trajectory all vector 20 v_volume");
        command("run 240000 post no");
        END_HIDE_OUTPUT();

        auto *fix   = lmp->modify->get_fix_by_id("trajectory");
        const int n = fix->size_vector;
        ASSERT_GT(n, 10000);
        double sum = 0.0, sumsq = 0.0;
        for (int i = 0; i < n; ++i) {
            const double v = fix->compute_vector(i);
            sum += v;
            sumsq += v * v;
        }
        const double mean     = sum / n;
        const double variance = sumsq / n - mean * mean;
        const double shape    = natoms + 1.0;

        // the tolerances are about 5 standard deviations of the estimates
        EXPECT_NEAR(mean, shape * kt_by_p, 0.05 * shape * kt_by_p);
        EXPECT_NEAR(variance, shape * kt_by_p * kt_by_p, 0.2 * shape * kt_by_p * kt_by_p);

        // iso scales the box lengths and tilt factors by the same factor
        const auto shape1 = cell_shape();
        for (int i = 0; i < 5; ++i)
            EXPECT_NEAR(shape1[i], shape0[i], 1.0e-10);
    }
};

TEST_F(PressLangevinTest, IdealGasVolume)
{
    check_ideal_gas("lj", 1.0, 701);
}

// pressure is converted with nktv2p != 1 in metal units

TEST_F(PressLangevinTest, IdealGasVolumeMetal)
{
    check_ideal_gas("metal", 300.0, 801);
}

TEST_F(PressLangevinTest, IdealGasVolumeTriclinic)
{
    check_ideal_gas("lj", 1.0, 901, "prism 0 7.5 0 8 0 10 1.2 0.9 1.1");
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

    // finalize the KOKKOS package explicitly: otherwise Kokkos is torn down by
    // static destructors at program exit, leading to segfaults in some cases

    lammps_kokkos_finalize();

    MPI_Finalize();
    return rv;
}
