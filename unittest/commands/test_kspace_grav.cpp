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

// unit tests for the gravity kspace styles ewald/grav and pppm/grav together
// with pair style grav/long.  The YAML force-style tests only check forces of
// kspace styles; these tests check the energy and the pressure, including the
// contribution of the uniform background, against exact results.

#include "../testing/core.h"

#include "atom.h"
#include "library.h"
#include "math_const.h"
#include "utils.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <cstdlib>
#include <mpi.h>
#include <string>
#include <vector>

bool verbose = false;

namespace LAMMPS_NS {

// Madelung constant of the simple cubic lattice with a uniform neutralizing
// background: a single charge q in a periodic cube of side L has the energy
// -XI_SC q^2 / (2 L).  For gravity the sign is reversed.
static constexpr double XI_SC = 2.837297479480620;

// PPPM computes the global energy and virial and their per-atom values with
// separate FFTs, so with single precision FFTs their sums agree only to about
// the FFT precision
#if defined(FFT_SINGLE)
static constexpr double PPPM_TOL     = 1.0e-4;
static constexpr double PPPM_SUM_TOL = 1.0e-5;
#else
static constexpr double PPPM_TOL     = 2.0e-6;
static constexpr double PPPM_SUM_TOL = 1.0e-12;
#endif

struct GravSolver {
    std::string style; // kspace style
    std::string setup; // kspace_style arguments and kspace_modify settings
    double tol;        // relative tolerance for energy and pressure
    double sumtol;     // relative tolerance for sums of per-atom energies and virials
};

static const std::vector<GravSolver> solvers = {
    {"ewald/grav", "ewald/grav 1.0e-12", 1.0e-10, 1.0e-12},
    {"pppm/grav", "pppm/grav 1.0e-8\nkspace_modify order 7", PPPM_TOL, PPPM_SUM_TOL},
    {"pppm/grav", "pppm/grav 1.0e-8\nkspace_modify order 7 diff ad", PPPM_TOL, PPPM_SUM_TOL},
};

class KSpaceGravTest : public LAMMPSTest {
protected:
    void SetUp() override
    {
        testbinary = "KSpaceGravTest";
        LAMMPSTest::SetUp();
        if (!info->has_style("pair", "grav/long")) GTEST_SKIP();
    }

    // random masses in an orthorhombic box, lj units with G = gconst
    void build_random(const std::string &atom_style, int natoms, double gconst = 1.0)
    {
        BEGIN_HIDE_OUTPUT();
        command("clear");
        command("units lj");
        command("atom_style " + atom_style);
        command("atom_modify map array");
        command("region box block 0 10 0 12 0 9");
        command("create_box 1 box");

        uint64_t state    = 1234567ULL;
        auto next_uniform = [&state]() {
            state = state * 6364136223846793005ULL + 1442695040888963407ULL;
            return static_cast<double>((state >> 11) & ((1ULL << 53) - 1)) /
                   static_cast<double>(1ULL << 53);
        };
        for (int i = 1; i <= natoms; ++i) {
            const double x = 10.0 * next_uniform();
            const double y = 12.0 * next_uniform();
            const double z = 9.0 * next_uniform();
            command(fmt::format("create_atoms 1 single {:.15g} {:.15g} {:.15g}", x, y, z));
        }
        if (atom_style != "sphere") {
            // gravity requires per-atom masses
            command("fix mass all property/atom rmass ghost yes");
            command("set group all mass 1.0");
        } else {
            // per-atom masses from diameter 1 and density, m = density * pi / 6
            for (int i = 1; i <= natoms; ++i)
                command(fmt::format("set atom {} density {:.15g}", i,
                                    (0.5 + 1.5 * next_uniform()) * 6.0 / MathConst::MY_PI));
        }
        command(fmt::format("pair_style grav/long 4.0 gconst {}", gconst));
        command("pair_coeff * *");
        END_HIDE_OUTPUT();
    }

    // run 0 and make energy, virial pressure, and their per-atom sums available
    void run_zero(const std::string &kspace)
    {
        BEGIN_HIDE_OUTPUT();
        // the settings may span several lines, e.g. kspace_style + kspace_modify
        bool first = true;
        for (const auto &line : utils::split_lines(kspace)) {
            command(first ? "kspace_style " + line : line);
            first = false;
        }
        command("compute pv all pressure NULL virial");
        command("compute pe_atom all pe/atom");
        command("compute s_atom all stress/atom NULL virial");
        command("compute sums all reduce sum c_pe_atom c_s_atom[1] c_s_atom[2] c_s_atom[3]");
        command("thermo_style custom step pe c_pv c_pv[1] c_pv[2] c_pv[3] c_sums[*]");
        command("thermo_modify norm no");
        command("variable pe equal pe");
        command("variable p equal c_pv");
        for (int k = 1; k <= 3; ++k) {
            command(fmt::format("variable p{} equal c_pv[{}]", k, k));
            command(fmt::format("variable sum{} equal c_sums[{}]", k + 1, k + 1));
        }
        command("variable sum1 equal c_sums[1]");
        command("variable vol equal vol");
        command("run 0 post no");
        END_HIDE_OUTPUT();
    }

    double max_force() const
    {
        double fmax = 0.0;
        for (int i = 0; i < lmp->atom->nlocal; ++i)
            for (int k = 0; k < 3; ++k)
                fmax = std::max(fmax, std::fabs(lmp->atom->f[i][k]));
        return fmax;
    }

    std::vector<std::array<double, 3>> forces() const
    {
        std::vector<std::array<double, 3>> f(lmp->atom->natoms);
        for (int i = 0; i < lmp->atom->nlocal; ++i) {
            const int idx = lmp->atom->tag[i] - 1;
            f[idx]        = {lmp->atom->f[i][0], lmp->atom->f[i][1], lmp->atom->f[i][2]};
        }
        return f;
    }
};

// a single mass in a cube: the energy is the Madelung energy, the force
// vanishes, and E ~ 1/L gives the pressure P = E / (3 V) in each direction,
// which is entirely due to the uniform background and its interaction with
// the periodic images

TEST_F(KSpaceGravTest, SingleMassMadelung)
{
    for (const auto &s : solvers) {
        if (!info->has_style("kspace", s.style)) continue;
        SCOPED_TRACE(s.setup);
        const double L = 10.0, m = 2.0, G = 1.5;
        BEGIN_HIDE_OUTPUT();
        command("clear");
        command("units lj");
        command("atom_style atomic");
        command(fmt::format("region box block 0 {} 0 {} 0 {}", L, L, L));
        command("create_box 1 box");
        command("create_atoms 1 single 3.1 4.7 8.2");
        command("fix mass all property/atom rmass ghost yes");
        command(fmt::format("set group all mass {}", m));
        command(fmt::format("pair_style grav/long 4.0 gconst {}", G));
        command("pair_coeff * *");
        END_HIDE_OUTPUT();
        run_zero(s.setup);

        const double eref = G * m * m * XI_SC / (2.0 * L);
        const double pref = eref / (3.0 * L * L * L);
        EXPECT_NEAR(get_variable_value("pe"), eref, s.tol * eref);
        for (int k = 1; k <= 3; ++k)
            EXPECT_NEAR(get_variable_value(fmt::format("p{}", k)), pref, s.tol * pref);
        EXPECT_LT(max_force(), s.tol * G * m * m / (L * L));
    }
}

// for any configuration, E ~ 1/L under a uniform scaling of the box and the
// positions, so the virial pressure obeys 3 P V = E exactly

TEST_F(KSpaceGravTest, VirialTheorem)
{
    for (const auto &s : solvers) {
        if (!info->has_style("kspace", s.style)) continue;
        SCOPED_TRACE(s.setup);
        build_random("atomic", 40);
        run_zero(s.setup);
        const double pe   = get_variable_value("pe");
        const double ptot = get_variable_value("p");
        const double vol  = get_variable_value("vol");
        EXPECT_NEAR(3.0 * ptot * vol, pe, s.tol * std::fabs(pe));
    }
}

// per-atom energies and virials, including the background terms, must add up
// to the global values

TEST_F(KSpaceGravTest, PerAtomSums)
{
    for (const auto &s : solvers) {
        if (!info->has_style("kspace", s.style)) continue;
        SCOPED_TRACE(s.setup);
        build_random("atomic", 40);
        run_zero(s.setup);
        const double pe  = get_variable_value("pe");
        const double vol = get_variable_value("vol");
        EXPECT_NEAR(get_variable_value("sum1"), pe, s.sumtol * std::fabs(pe));
        for (int k = 1; k <= 3; ++k) {
            const double p = get_variable_value(fmt::format("p{}", k));
            // stress/atom is the negative per-atom virial in pressure*volume units
            EXPECT_NEAR(-get_variable_value(fmt::format("sum{}", k + 1)) / vol, p,
                        s.sumtol * std::fabs(p));
        }
    }
}

// energy and pressure are proportional to G

TEST_F(KSpaceGravTest, ScalesWithG)
{
    for (const auto &s : solvers) {
        if (!info->has_style("kspace", s.style)) continue;
        SCOPED_TRACE(s.setup);
        build_random("atomic", 40, 1.0);
        run_zero(s.setup);
        const double pe1 = get_variable_value("pe");
        const double p1  = get_variable_value("p");
        build_random("atomic", 40, 2.5);
        run_zero(s.setup);
        EXPECT_NEAR(get_variable_value("pe"), 2.5 * pe1, 1.0e-12 * std::fabs(2.5 * pe1));
        EXPECT_NEAR(get_variable_value("p"), 2.5 * p1, 1.0e-12 * std::fabs(2.5 * p1));
    }
}

// per-atom masses from the atom style or from fix property/atom are the
// same, and charges are ignored

TEST_F(KSpaceGravTest, MassSources)
{
    if (!info->has_style("atom", "sphere")) GTEST_SKIP();
    for (const auto &s : solvers) {
        if (!info->has_style("kspace", s.style)) continue;
        SCOPED_TRACE(s.setup);

        // sphere with all densities equal to that of unit mass vs fix property/atom
        // with unit mass
        build_random("sphere", 20);
        BEGIN_HIDE_OUTPUT();
        command(fmt::format("set group all density {:.17g}", 6.0 / MathConst::MY_PI));
        END_HIDE_OUTPUT();
        run_zero(s.setup);
        const double pe_sphere = get_variable_value("pe");
        const auto f_sphere    = forces();

        build_random("atomic", 20);
        run_zero(s.setup);
        EXPECT_NEAR(get_variable_value("pe"), pe_sphere, 1.0e-12 * std::fabs(pe_sphere));

        // charges must not change anything
        build_random("charge", 20);
        BEGIN_HIDE_OUTPUT();
        command("set group all charge 3.0");
        END_HIDE_OUTPUT();
        run_zero(s.setup);
        EXPECT_NEAR(get_variable_value("pe"), pe_sphere, 1.0e-12 * std::fabs(pe_sphere));
        const auto f_charge = forces();
        for (size_t i = 0; i < f_charge.size(); ++i)
            for (int k = 0; k < 3; ++k)
                EXPECT_NEAR(f_charge[i][k], f_sphere[i][k],
                            1.0e-12 * std::fabs(f_sphere[i][k]) + 1.0e-14);
    }
}

// PPPM and Ewald compute the same interaction

TEST_F(KSpaceGravTest, PPPMMatchesEwald)
{
    if (!info->has_style("kspace", "ewald/grav")) GTEST_SKIP();
    if (!info->has_style("kspace", "pppm/grav")) GTEST_SKIP();

    build_random("atomic", 40);
    run_zero("ewald/grav 1.0e-10\nkspace_modify gewald 0.7");
    const double pe_ewald = get_variable_value("pe");
    const double p_ewald  = get_variable_value("p");
    const auto f_ewald    = forces();

    build_random("atomic", 40);
    run_zero("pppm/grav 1.0e-10\nkspace_modify gewald 0.7 mesh 64 64 64 order 7");
    EXPECT_NEAR(get_variable_value("pe"), pe_ewald, PPPM_TOL * std::fabs(pe_ewald));
    EXPECT_NEAR(get_variable_value("p"), p_ewald, PPPM_TOL * std::fabs(p_ewald));

    double fmax = 0.0, dfmax = 0.0;
    const auto f_pppm = forces();
    for (size_t i = 0; i < f_pppm.size(); ++i) {
        for (int k = 0; k < 3; ++k) {
            fmax  = std::max(fmax, std::fabs(f_ewald[i][k]));
            dfmax = std::max(dfmax, std::fabs(f_pppm[i][k] - f_ewald[i][k]));
        }
    }
    EXPECT_LT(dfmax, PPPM_TOL * fmax);
}

TEST_F(KSpaceGravTest, Errors)
{
    for (const auto &style : {"ewald/grav", "pppm/grav"}) {
        if (!info->has_style("kspace", style)) continue;
        SCOPED_TRACE(style);

        // per-type masses are not used
        BEGIN_HIDE_OUTPUT();
        command("clear");
        command("units lj");
        command("atom_style atomic");
        command("region box block 0 10 0 10 0 10");
        command("create_box 1 box");
        command("create_atoms 1 single 1.0 2.0 3.0");
        command("create_atoms 1 single 4.0 5.0 6.0");
        command("mass 1 1.0");
        command("pair_style grav/long 4.0");
        command("pair_coeff * *");
        command(fmt::format("kspace_style {} 1.0e-6", style));
        END_HIDE_OUTPUT();
        TEST_FAILURE(".*ERROR: KSpace style .*/grav requires per-atom masses.*",
                     command("run 0 post no"););

        build_random("atomic", 10);
        BEGIN_HIDE_OUTPUT();
        command(fmt::format("kspace_style {} 1.0e-6", style));
        command("kspace_modify slab 3.0");
        END_HIDE_OUTPUT();
        TEST_FAILURE(".*ERROR: KSpace style .*/grav does not support the slab correction.*",
                     command("run 0 post no"););

        build_random("atomic", 10);
        BEGIN_HIDE_OUTPUT();
        command("pair_style lj/cut 2.0");
        command("pair_coeff * * 1.0 1.0");
        command(fmt::format("kspace_style {} 1.0e-6", style));
        END_HIDE_OUTPUT();
        TEST_FAILURE(".*ERROR: KSpace style .*/grav requires a gravity pair style like grav/long.*",
                     command("run 0 post no"););
    }

    // a coulomb kspace style cannot be used with grav/long; kspace styles are
    // initialized before pair styles, so the atoms need (neutral) charges
    if (info->has_style("kspace", "ewald")) {
        build_random("charge", 10);
        BEGIN_HIDE_OUTPUT();
        command("set atom 1*5 charge 1.0");
        command("set atom 6*10 charge -1.0");
        command("kspace_style ewald 1.0e-6");
        END_HIDE_OUTPUT();
        TEST_FAILURE(".*ERROR: Pair style grav/long requires a gravity KSpace style.*",
                     command("run 0 post no"););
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
    if ((argc > 1) && (std::string(argv[1]) == "-v")) verbose = true;

    const int rv = RUN_ALL_TESTS();
    lammps_kokkos_finalize();
    MPI_Finalize();
    return rv;
}
