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

#include <cmath>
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

    // the pressure settings of the fix for the given directions
    static std::string settings(const std::vector<std::string> &dirs, double press, double pdamp)
    {
        std::string args;
        for (const auto &dir : dirs)
            args += fmt::format("{0} {1} {1} {2} ", dir, press, pdamp);
        return args;
    }

    // run 8 atoms at kT/P = 75 volume units in a box with a volume of 600 and
    // check the volume mean and variance and that the shape of the box is kept.
    // the volume distribution is the same when only some directions change
    void check_ideal_gas(const std::string &units, double temp, int seed,
                         const std::string &box               = "block 0 7.5 0 8 0 10",
                         const std::vector<std::string> &dirs = {"iso"},
                         const std::string &couple            = "")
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
        // atoms do not interact, so avoid the frequent neighbor list rebuilds from
        // the large changes of the box. they dominate the time of the test on GPUs
        command("neighbor 0.3 bin");
        command("neigh_modify every 100 delay 0 check no");
        command(fmt::format("velocity all create {} {}", temp, seed + 1));
        command("fix motion all nve");
        const double press = lmp->force->boltz * temp / kt_by_p * lmp->force->nktv2p;
        command(fmt::format("fix bath all press/langevin {} {} temp {} {} {}",
                            settings(dirs, press, 0.05), couple, temp, temp, seed + 2));
        command("timestep 0.005");
        command("thermo 1000000");
        command("run 10000 post no");
        command("variable volume equal vol");
        command("fix trajectory all vector 20 v_volume");
        command("run 60000 post no");
        END_HIDE_OUTPUT();

        auto *fix   = lmp->modify->get_fix_by_id("trajectory");
        const int n = fix->size_vector;
        ASSERT_GE(n, 3000);
        double sum = 0.0, sumsq = 0.0;
        for (int i = 0; i < n; ++i) {
            const double v = fix->compute_vector(i);
            sum += v;
            sumsq += v * v;
        }
        const double mean     = sum / n;
        const double variance = sumsq / n - mean * mean;
        const double shape    = natoms + 1.0;

        // the tolerances are more than 5 standard deviations of the estimates
        EXPECT_NEAR(mean, shape * kt_by_p, 0.05 * shape * kt_by_p);
        EXPECT_NEAR(variance, shape * kt_by_p * kt_by_p, 0.2 * shape * kt_by_p * kt_by_p);

        // iso scales the box lengths and tilt factors by the same factor
        // pairs of coupled box lengths keep their ratio
        const auto shape1 = cell_shape();
        if (couple.empty()) {
            for (int i = 0; i < 5; ++i)
                EXPECT_NEAR(shape1[i], shape0[i], 1.0e-10);
        } else if (couple == "couple xy") {
            EXPECT_NEAR(shape1[0], shape0[0], 1.0e-10);
        } else if (couple == "couple xz") {
            EXPECT_NEAR(shape1[1], shape0[1], 1.0e-10);
        } else if (couple == "couple yz") {
            EXPECT_NEAR(shape1[1] / shape1[0], shape0[1] / shape0[0], 1.0e-10);
        }
    }

    // change of the volume of an ideal gas with 64 atoms at 300 K in a cubic box
    // of 4 nm length shortly after the pressure is doubled.  The arguments are
    // the values of 1 nm, 1 ps, and 1 MPa in the given units.
    double volume_change(const std::string &units, double nm, double ps, double mpa)
    {
        BEGIN_HIDE_OUTPUT();
        command("clear");
        command("units " + units);
        command(fmt::format("region box block 0 {0} 0 {0} 0 {0}", 4.0 * nm));
        command("create_box 1 box");
        command("create_atoms 1 random 64 4711 box");
        command("mass 1 1.0");
        command(fmt::format("pair_style zero {}", 0.2 * nm));
        command("pair_coeff * *");
        command(fmt::format("neighbor {} bin", 0.1 * nm));
        command(fmt::format("fix bath all press/langevin iso {0} {0} {1} temp 300.0 300.0 8765",
                            8.2838940 * mpa, ps));
        command(fmt::format("timestep {}", 0.002 * ps));
        const double v0 = lmp->domain->xprd * lmp->domain->yprd * lmp->domain->zprd;
        command("run 200 post no");
        END_HIDE_OUTPUT();
        return lmp->domain->xprd * lmp->domain->yprd * lmp->domain->zprd / v0;
    }

    // shear strain of a box with an ideal gas after 200 steps for a target shear stress
    double shear_strain(const std::string &tilt, double press)
    {
        BEGIN_HIDE_OUTPUT();
        command("clear");
        command("units lj");
        command("region box prism 0 7.5 0 8 0 10 0 0 0");
        command("create_box 1 box");
        command("create_atoms 1 random 1000 4711 box");
        command("mass 1 100.0");
        command("pair_style zero 0.25");
        command("pair_coeff * *");
        command("neighbor 0.3 bin");
        command(fmt::format("fix bath all press/langevin {} flip no temp 1.0 1.0 8765",
                            settings({tilt}, press, 0.5)));
        command("timestep 0.005");
        command("run 200 post no");
        END_HIDE_OUTPUT();
        const auto *d = lmp->domain;
        if (tilt == "xy") return d->xy / d->yprd;
        if (tilt == "xz") return d->xz / d->zprd;
        return d->yz / d->zprd;
    }

    // tilt factors xy, xz, and yz of an fcc crystal after a few steps when
    // starting from a box where only the given one of them is not zero
    std::vector<double> crystal_tilt(int which, double value)
    {
        double tilt[3] = {0.0, 0.0, 0.0};
        tilt[which]    = value;
        BEGIN_HIDE_OUTPUT();
        command("clear");
        command("units lj");
        command("lattice fcc 1.0 origin 0.25 0.25 0.25");
        command("region box prism 0 3 0 3 0 3 0 0 0");
        command("create_box 1 box");
        command("create_atoms 1 box");
        command("mass 1 1.0");
        command("pair_style lj/cut 2.5");
        command("pair_coeff 1 1 1.0 1.0");
        command(fmt::format("change_box all xy final {} xz final {} yz final {} remap units box",
                            tilt[0], tilt[1], tilt[2]));
        command(fmt::format("fix bath all press/langevin {} temp 0.1 0.1 8765",
                            settings({"xy", "xz", "yz"}, 0.0, 2.0)));
        command("timestep 0.005");
        command("run 35 post no");
        END_HIDE_OUTPUT();
        const auto *d = lmp->domain;
        return {d->xy, d->xz, d->yz};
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

TEST_F(PressLangevinTest, IdealGasVolumeCoupleXY)
{
    check_ideal_gas("lj", 1.0, 701, "block 0 7.5 0 8 0 10", {"x", "y"}, "couple xy");
}

TEST_F(PressLangevinTest, IdealGasVolumeCoupleXZ)
{
    check_ideal_gas("lj", 1.0, 701, "block 0 7.5 0 8 0 10", {"x", "z"}, "couple xz");
}

TEST_F(PressLangevinTest, IdealGasVolumeCoupleYZ)
{
    check_ideal_gas("lj", 1.0, 701, "block 0 7.5 0 8 0 10", {"y", "z"}, "couple yz");
}

// the mass of the pistons would be zero without a start temperature

TEST_F(PressLangevinTest, Temperature)
{
    BEGIN_HIDE_OUTPUT();
    command("region box block 0 8 0 8 0 8");
    command("create_box 1 box");
    END_HIDE_OUTPUT();
    TEST_FAILURE(".*ERROR: Fix press/langevin requires the temp keyword with a start "
                 "temperature > 0.*",
                 command("fix bath all press/langevin iso 1.0 1.0 0.5"););
    TEST_FAILURE(".*ERROR: Fix press/langevin requires the temp keyword with a start "
                 "temperature > 0.*",
                 command("fix bath all press/langevin iso 1.0 1.0 0.5 temp 0.0 1.0 8765"););
    TEST_FAILURE(".*ERROR: Fix press/langevin stop temperature must be >= 0.*",
                 command("fix bath all press/langevin iso 1.0 1.0 0.5 temp 1.0 -1.0 8765"););
    BEGIN_HIDE_OUTPUT();
    command("fix bath all press/langevin iso 1.0 1.0 0.5 temp 1.0 0.0 8765");
    END_HIDE_OUTPUT();
    EXPECT_NE(lmp->modify->get_fix_by_id("bath"), nullptr);
}

// the response to a change of the pressure must not depend on the units

TEST_F(PressLangevinTest, ResponseUnits)
{
    const double metal = volume_change("metal", 10.0, 1.0, 10.0);
    const double real  = volume_change("real", 10.0, 1000.0, 1.0e6 / 101325.0);
    const double nano  = volume_change("nano", 1.0, 0.001, 1.0);
    const double si    = volume_change("si", 1.0e-9, 1.0e-12, 1.0e6);

    EXPECT_LT(metal, 0.95);
    EXPECT_NEAR(real, metal, 1.0e-4);
    EXPECT_NEAR(nano, metal, 1.0e-4);
    EXPECT_NEAR(si, metal, 1.0e-4);
}

// without atom interactions, the force on the piston of a tilt factor is
// constant: F = -V * Ptarget.  From two runs with the opposite target and the
// same random forces follows the strain from this force alone, which is
// F*tau/Q * (t - tau*(1 - exp(-t/tau))) with Q = (N+1) kT Pdamp^2, tau = Pdamp

TEST_F(PressLangevinTest, ShearResponse)
{
    constexpr double press  = 0.0734;
    constexpr double tau    = 0.5;
    constexpr double time   = 1.0;
    constexpr double mass   = 1001.0 * tau * tau;
    const double strain_ref = -600.0 * press * tau / mass * (time - tau * (1.0 - exp(-time / tau)));

    for (const std::string tilt : {"xy", "xz", "yz"}) {
        const double strain = 0.5 * (shear_strain(tilt, press) - shear_strain(tilt, -press));
        EXPECT_NEAR(strain, strain_ref, 0.02 * fabs(strain_ref)) << "tilt factor " << tilt;
    }
}

// the shear stress of a strained crystal must act on the piston of the same
// tilt factor and reduce it.  The crystal is cubic, so there is no shear stress
// in the other directions.  Using the difference of two runs with the opposite
// strain and the same random forces removes the effect of the random forces

TEST_F(PressLangevinTest, ShearRelaxation)
{
    constexpr double tilt = 0.2;
    for (int i = 0; i < 3; ++i) {
        const auto plus  = crystal_tilt(i, tilt);
        const auto minus = crystal_tilt(i, -tilt);
        for (int j = 0; j < 3; ++j) {
            const double ratio = 0.5 * (plus[j] - minus[j]) / tilt;
            if (i == j)
                EXPECT_NEAR(ratio, 0.0, 0.5) << "tilt factor " << i;
            else
                EXPECT_NEAR(ratio, 0.0, 0.01) << "tilt factors " << i << " and " << j;
        }
    }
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
