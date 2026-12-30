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

// regression test for https://github.com/lammps/lammps/issues/5374:
// an atom on the lower box faces of a small periodic box, where the periodic
// image x + prd rounds to just below boxhi; a half neighbor list with newton
// on (neighbor bin or multi) must find the same pairs as neighbor nsq

#include "../testing/core.h"
#include "force.h"
#include "input.h"
#include "lammps.h"
#include "library.h"
#include "pair.h"
#include "gtest/gtest.h"

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <mpi.h>
#include <string>

// whether to print verbose output (i.e. not capturing LAMMPS screen output).
bool verbose = false;

namespace LAMMPS_NS {

// hcp Ta from fix box/relax, as in the issue: atom 1 lies on the lower faces
static constexpr double LO[3] = {-0.007490509007426871, -0.012973942175415662,
                                 -0.012231949987944746};
static constexpr double HI[3] = {2.965169112936288, 5.135823556639588, 4.842100885169956};
static constexpr double XYZ[4][3] = {
    {-0.007490509007426871, -0.012973942175415632, -0.012231949987944735},
    {1.4788393019644301, 2.5614248072320858, -0.012231949987944725},
    {1.4788393019644301, 4.277690640170421, 2.414934467591006},
    {-0.00749050900742687, 1.703291890762919, 2.414934467591006}};

class NeighborBoxFaceTest : public LAMMPSTest {
protected:
    void SetUp() override
    {
        testbinary = "NeighborBoxFaceTest";
        LAMMPSTest::SetUp();
    }

    // potential energy of the four atoms, with half neighbor lists built by neighbor style
    double energy(const std::string &style)
    {
        BEGIN_HIDE_OUTPUT();
        command("clear");
        command("units metal");
        command("atom_style atomic");
        command("boundary p p p");
        command("newton on");
        command(fmt::format("region box block {:.17g} {:.17g} {:.17g} {:.17g} {:.17g} {:.17g} units box",
                            LO[0], HI[0], LO[1], HI[1], LO[2], HI[2]));
        command("create_box 1 box");
        command("mass 1 180.94788");
        for (const auto &x : XYZ)
            command(fmt::format("create_atoms 1 single {:.17g} {:.17g} {:.17g} units box", x[0], x[1],
                                x[2]));
        command("pair_style lj/cut 5.6");
        command("pair_coeff * * 0.1 2.65");
        command("neighbor 2.0 " + style);
        command("run 0 post no");
        END_HIDE_OUTPUT();
        return lmp->force->pair->eng_vdwl;
    }
};

TEST_F(NeighborBoxFaceTest, AtomOnLowerFaces)
{
    // the case of the issue: atom 1 sits on xlo and its periodic image rounds to below xhi
    ASSERT_DOUBLE_EQ(XYZ[0][0], LO[0]);
    ASSERT_LT(LO[0] + (HI[0] - LO[0]), HI[0]);

    const double ref = energy("nsq");
    EXPECT_NEAR(energy("bin"), ref, 1.0e-12 * std::fabs(ref));
    EXPECT_NEAR(energy("multi"), ref, 1.0e-12 * std::fabs(ref));
}
} // namespace LAMMPS_NS

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    ::testing::InitGoogleMock(&argc, argv);

    if ((argc > 1) && (strcmp(argv[1], "-v") == 0)) verbose = true;

    int rv = RUN_ALL_TESTS();
    lammps_kokkos_finalize();
    MPI_Finalize();
    return rv;
}
