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

#include "library.h"

#include "info.h"

#include "gtest/gtest.h"

#include <cstdio>
#include <random>
#include <string>

const char pickle[] = "python create_pickle here \"\"\"\n"
                      "import lammps\n"
                      "import lammps.mliap\n"
                      "from lammps.mliap.mliap_unified_lj import MLIAPUnifiedLJ\n"
                      "def create_pickle():\n"
                      "    unified = MLIAPUnifiedLJ(['Ar'])\n"
                      "    unified.pickle('mliap_unified_lj_Ar.pkl')\n"
                      "\"\"\"\n";

const char first[] = "units           lj\n"
                     "atom_style      atomic\n"
                     "lattice         fcc 0.8442\n"
                     "region          box block 0 2 0 2 0 2\n"
                     "create_box      1 box\n"
                     "create_atoms    1 box\n"
                     "mass            1 1.0\n"
                     "velocity        all create 3.0 87287 loop geom\n";

const char second[] = "neighbor        0.3 bin\n"
                      "neigh_modify    every 20 delay 0 check no\n"
                      "fix             1 all nve\n"
                      "run 2 post no\n";

namespace LAMMPS_NS {

TEST(MliapUnified, VersusLJMelt)
{
    const char *lmpargv[] = {"melt", "-log", "none", "-nocite"};
    int lmpargc           = sizeof(lmpargv) / sizeof(const char *);

    void *ljmelt = lammps_open_no_mpi(lmpargc, (char **)lmpargv, nullptr);
    void *mliap  = lammps_open_no_mpi(lmpargc, (char **)lmpargv, nullptr);

    lammps_commands_string(ljmelt, first);
    lammps_command(ljmelt, "pair_style lj/cut 2.5");
    lammps_command(ljmelt, "pair_coeff * * 1.0 1.0");
    lammps_commands_string(ljmelt, second);

    lammps_command(mliap, pickle);
    lammps_command(mliap, "python create_pickle invoke");

    lammps_commands_string(mliap, first);
    lammps_command(mliap, "pair_style mliap unified mliap_unified_lj_Ar.pkl 0");
    lammps_command(mliap, "pair_coeff * * Ar");
    lammps_commands_string(mliap, second);

    double lj_pe = lammps_get_thermo(ljmelt, "pe");
    double ml_pe = lammps_get_thermo(mliap, "pe");
    EXPECT_NEAR(lj_pe, ml_pe, 1.0e-14);
    double lj_ke = lammps_get_thermo(ljmelt, "ke");
    double ml_ke = lammps_get_thermo(mliap, "ke");
    EXPECT_NEAR(lj_ke, ml_ke, 1.0e-14);
    double lj_press = lammps_get_thermo(ljmelt, "press");
    double ml_press = lammps_get_thermo(mliap, "press");
    EXPECT_NEAR(lj_press, ml_press, 1.0e-14);

    lammps_command(mliap, "shell rm mliap_unified_lj_Ar.pkl");
    lammps_close(ljmelt);
    lammps_close(mliap);
}

TEST(MliapUnified, VersusLJMeltGhost)
{
    const char *lmpargv[] = {"melt", "-log", "none", "-nocite"};
    int lmpargc           = sizeof(lmpargv) / sizeof(const char *);

    void *ljmelt = lammps_open_no_mpi(lmpargc, (char **)lmpargv, nullptr);
    void *mliap  = lammps_open_no_mpi(lmpargc, (char **)lmpargv, nullptr);

    lammps_commands_string(ljmelt, first);
    lammps_command(ljmelt, "pair_style lj/cut 2.5");
    lammps_command(ljmelt, "pair_coeff * * 1.0 1.0");
    lammps_commands_string(ljmelt, second);

    lammps_command(mliap, pickle);
    lammps_command(mliap, "python create_pickle invoke");

    lammps_commands_string(mliap, first);
    lammps_command(mliap, "pair_style mliap unified mliap_unified_lj_Ar.pkl 1");
    lammps_command(mliap, "pair_coeff * * Ar");
    lammps_commands_string(mliap, second);

    double lj_pe = lammps_get_thermo(ljmelt, "pe");
    double ml_pe = lammps_get_thermo(mliap, "pe");
    EXPECT_NEAR(lj_pe, ml_pe, 1.0e-14);
    double lj_ke = lammps_get_thermo(ljmelt, "ke");
    double ml_ke = lammps_get_thermo(mliap, "ke");
    EXPECT_NEAR(lj_ke, ml_ke, 1.0e-14);
    double lj_press = lammps_get_thermo(ljmelt, "press");
    double ml_press = lammps_get_thermo(mliap, "press");
    EXPECT_NEAR(lj_press, ml_press, 1.0e-14);

    lammps_command(mliap, "shell rm mliap_unified_lj_Ar.pkl");
    lammps_close(ljmelt);
    lammps_close(mliap);
}

TEST(MliapUnified, VersusLJMeltKokkos)
{
    if (!Info::has_package("KOKKOS")) GTEST_SKIP();
    // test either OpenMP or Serial
    if (!Info::has_accelerator_feature("KOKKOS", "api", "serial") &&
        !Info::has_accelerator_feature("KOKKOS", "api", "openmp"))
        GTEST_SKIP();
    // if KOKKOS has GPU support enabled, it *must* be used. We cannot test OpenMP only.
    if (Info::has_accelerator_feature("KOKKOS", "api", "cuda") ||
        Info::has_accelerator_feature("KOKKOS", "api", "hip") ||
        Info::has_accelerator_feature("KOKKOS", "api", "sycl")) {
        GTEST_SKIP() << "Cannot test KOKKOS/OpenMP with GPU support enabled";
    }

    const char *lmpargv[] = {"melt", "-log", "none", "-echo", "screen", "-nocite",
                             "-k",   "on",   "t",    "4",     "-sf",    "kk"};
    // fall back to serial if openmp is not available
    if (!Info::has_accelerator_feature("KOKKOS", "api", "openmp")) lmpargv[9] = "1";
    int lmpargc = sizeof(lmpargv) / sizeof(const char *);

    void *ljmelt = lammps_open_no_mpi(lmpargc, (char **)lmpargv, nullptr);
    void *mliap  = lammps_open_no_mpi(lmpargc, (char **)lmpargv, nullptr);

    lammps_commands_string(ljmelt, first);
    lammps_command(ljmelt, "pair_style lj/cut 2.5");
    lammps_command(ljmelt, "pair_coeff * * 1.0 1.0");
    lammps_commands_string(ljmelt, second);

    lammps_command(mliap, pickle);
    lammps_command(mliap, "python create_pickle invoke");

    lammps_commands_string(mliap, first);
    lammps_command(mliap, "pair_style mliap unified mliap_unified_lj_Ar.pkl 0");
    lammps_command(mliap, "pair_coeff * * Ar");
    lammps_commands_string(mliap, second);

    double lj_pe = lammps_get_thermo(ljmelt, "pe");
    double ml_pe = lammps_get_thermo(mliap, "pe");
    EXPECT_NEAR(lj_pe, ml_pe, 1.0e-14);
    double lj_ke = lammps_get_thermo(ljmelt, "ke");
    double ml_ke = lammps_get_thermo(mliap, "ke");
    EXPECT_NEAR(lj_ke, ml_ke, 1.0e-14);
    double lj_press = lammps_get_thermo(ljmelt, "press");
    double ml_press = lammps_get_thermo(mliap, "press");
    EXPECT_NEAR(lj_press, ml_press, 1.0e-14);

    lammps_command(mliap, "shell rm mliap_unified_lj_Ar.pkl");
    lammps_close(ljmelt);
    lammps_close(mliap);
}

TEST(MliapUnified, VersusLJMeltGhostKokkos)
{
    if (!Info::has_package("KOKKOS")) GTEST_SKIP();
    // test either OpenMP or Serial
    if (!Info::has_accelerator_feature("KOKKOS", "api", "openmp") &&
        !Info::has_accelerator_feature("KOKKOS", "api", "serial"))
        GTEST_SKIP();
    // if KOKKOS has GPU support enabled, it *must* be used. We cannot test OpenMP only.
    if (Info::has_accelerator_feature("KOKKOS", "api", "cuda") ||
        Info::has_accelerator_feature("KOKKOS", "api", "hip") ||
        Info::has_accelerator_feature("KOKKOS", "api", "sycl")) {
        GTEST_SKIP() << "Cannot test KOKKOS/OpenMP with GPU support enabled";
    }

    const char *lmpargv[] = {"melt", "-log", "none", "-echo", "screen", "-nocite",
                             "-k",   "on",   "t",    "4",     "-sf",    "kk"};
    // fall back to serial if openmp is not available
    if (!Info::has_accelerator_feature("KOKKOS", "api", "openmp")) lmpargv[9] = "1";

    int lmpargc = sizeof(lmpargv) / sizeof(const char *);

    void *ljmelt = lammps_open_no_mpi(lmpargc, (char **)lmpargv, nullptr);
    void *mliap  = lammps_open_no_mpi(lmpargc, (char **)lmpargv, nullptr);

    lammps_commands_string(ljmelt, first);
    lammps_command(ljmelt, "pair_style lj/cut 2.5");
    lammps_command(ljmelt, "pair_coeff * * 1.0 1.0");
    lammps_commands_string(ljmelt, second);

    lammps_command(mliap, pickle);
    lammps_command(mliap, "python create_pickle invoke");

    lammps_commands_string(mliap, first);
    lammps_command(mliap, "pair_style mliap unified mliap_unified_lj_Ar.pkl 1");
    lammps_command(mliap, "pair_coeff * * Ar");
    lammps_commands_string(mliap, second);

    double lj_pe = lammps_get_thermo(ljmelt, "pe");
    double ml_pe = lammps_get_thermo(mliap, "pe");
    EXPECT_NEAR(lj_pe, ml_pe, 1.0e-14);
    double lj_ke = lammps_get_thermo(ljmelt, "ke");
    double ml_ke = lammps_get_thermo(mliap, "ke");
    EXPECT_NEAR(lj_ke, ml_ke, 1.0e-14);
    double lj_press = lammps_get_thermo(ljmelt, "press");
    double ml_press = lammps_get_thermo(mliap, "press");
    EXPECT_NEAR(lj_press, ml_press, 1.0e-14);

    lammps_command(mliap, "shell rm mliap_unified_lj_Ar.pkl");
    lammps_close(ljmelt);
    lammps_close(mliap);
}
// Mock ML-IAP unified model that needs no ML framework.  Its compute_forces()
// calls forward_exchange() and reverse_exchange() with per-atom vectors that are
// much longer than the pair style's default communication width, as message
// passing models (e.g. MACE, NequIP, SevenNet) do with their node features, and
// checks the result exactly against the atom IDs: a forward exchange must copy
// each owned row to all its ghost images, a reverse exchange must sum each ghost
// row back into its owner.  On a single MPI rank all ghost atoms come from
// periodic self-exchange.
const char exchange_mock[] = R"(python exchange_setup input 2 SELF v_xfile format ps here """
import numpy as np
from lammps import lammps
from lammps.mliap.mliap_unified_abc import MLIAPUnified

class ExchangeBuffer:
    # the exchange API takes any object with a dtype and a data.ptr attribute
    class Pointer:
        def __init__(self, ptr):
            self.ptr = ptr
    def __init__(self, array):
        self.array = array
        self.dtype = array.dtype
        self.data = ExchangeBuffer.Pointer(array.ctypes.data)

# results are kept outside the model, since LAMMPS loads a pickled copy of it
exchange_stats = {'calls': 0, 'ghosts': 0, 'maxerr': 0.0}

def exchange_error(received, expected):
    # largest deviation, with any non-finite received value counting as infinite
    if not np.all(np.isfinite(received)):
        return float('inf')
    return float(np.max(np.abs(received - expected), initial=0))

class ExchangeMock(MLIAPUnified):
    def __init__(self):
        super().__init__(element_types=['Ar'], ndescriptors=1, nparams=1, rcutfac=1.4)

    def compute_descriptors(self, data):
        pass

    def compute_gradients(self, data):
        pass

    def compute_forces(self, data):
        nlocal, ntotal = data.nlocal, data.ntotal
        tags = exchange_lmp.numpy.extract_atom('id')[:ntotal].astype(np.int64)
        count = np.bincount(tags)
        stats = exchange_stats
        stats['ghosts'] += ntotal - nlocal
        # alternate short and long vectors so the buffers must grow on demand
        for length in (3, 4096, 7, 8192, 3):
            for dtype in (np.float32, np.float64):
                expected = (tags[:, None] * 32 + np.arange(length)[None, :]).astype(dtype)
                src = expected.copy()
                src[nlocal:] = -1
                dst = np.full_like(src, -99)
                data.forward_exchange(ExchangeBuffer(src), ExchangeBuffer(dst), length)
                stats['maxerr'] = max(stats['maxerr'], exchange_error(dst, expected))

                src = expected.copy()
                dst = np.full_like(src, -99)
                data.reverse_exchange(ExchangeBuffer(src), ExchangeBuffer(dst), length)
                summed = np.zeros_like(src)
                summed[:nlocal] = expected[:nlocal] * count[tags[:nlocal], None]
                stats['maxerr'] = max(stats['maxerr'], exchange_error(dst, summed))
        data.energy = 0.0
        if data.eflag and data.nlistatoms > 0:
            data.eatoms[:] = 0.0
        stats['calls'] += 1

def exchange_setup(ptr, filename):
    global exchange_lmp
    exchange_lmp = lammps(ptr=ptr)
    ExchangeMock().pickle(filename)
""")";

const char exchange_report[] = R"(python exchange_report input 1 SELF format p here """
def exchange_report(ptr):
    lmp = lammps(ptr=ptr)
    lmp.command(f"variable xerr equal {exchange_stats['maxerr']}")
    lmp.command(f"variable xcalls equal {exchange_stats['calls']}")
    lmp.command(f"variable xghosts equal {exchange_stats['ghosts']}")
""")";

const char exchange_system[] = "units           metal\n"
                               "atom_style      atomic\n"
                               "atom_modify     map array sort 0 0.0\n"
                               "boundary        p p p\n"
                               "region          box block 0 5 0 5 0 5\n"
                               "create_box      1 box\n"
                               "create_atoms    1 single 0.1 0.1 0.1\n"
                               "create_atoms    1 single 0.2 0.2 0.25\n"
                               "create_atoms    1 single 2.4 0.3 0.28\n"
                               "create_atoms    1 single 4.8 4.8 4.7\n"
                               "create_atoms    1 single 3.2 2.7 0.15\n"
                               "mass            1 39.948\n"
                               "pair_style      mliap unified ${xfile} 0\n"
                               "pair_coeff      * * Ar\n"
                               "neighbor        0.3 bin\n"
                               "run 0 post no\n"
                               "displace_atoms  all move 0.35 0.47 0.18 units box\n"
                               "run 0 post no\n";

static double get_equal_variable(void *lmp, const char *name)
{
    auto *ptr    = (double *)lammps_extract_variable(lmp, name, nullptr);
    double value = ptr ? *ptr : -1.0;
    lammps_free(ptr);
    return value;
}

// Regression test for exchanges through the host communication path of the KOKKOS
// package, where CommBrick and CommTiled forward_comm(Pair *, int) and
// reverse_comm(Pair *, int) must grow their buffers to the requested vector length.
static void long_exchange_kokkos(const std::string &style)
{
    if (!Info::has_package("KOKKOS")) GTEST_SKIP();
    if (!Info::has_accelerator_feature("KOKKOS", "api", "serial") &&
        !Info::has_accelerator_feature("KOKKOS", "api", "openmp"))
        GTEST_SKIP();
    // the host communication path can only be tested without GPU support
    if (Info::has_accelerator_feature("KOKKOS", "api", "cuda") ||
        Info::has_accelerator_feature("KOKKOS", "api", "hip") ||
        Info::has_accelerator_feature("KOKKOS", "api", "sycl")) {
        GTEST_SKIP() << "Cannot test KOKKOS/OpenMP with GPU support enabled";
    }

    for (const char *exchange : {"no", "host", "device"}) {
        SCOPED_TRACE(std::string("comm/exchange ") + exchange);
        const char *lmpargv[] = {"exchange", "-log",  "none",   "-nocite", "-k",
                                 "on",       "t",     "1",      "-sf",     "kk",
                                 "-pk",      "kokkos", "newton", "on",      "neigh",
                                 "half",     "comm/exchange",   exchange};
        int lmpargc           = sizeof(lmpargv) / sizeof(const char *);
        void *lmp             = lammps_open_no_mpi(lmpargc, (char **)lmpargv, nullptr);
        ASSERT_NE(lmp, nullptr);

        // a model file name of its own, so concurrent test runs do not collide
        const std::string model = "mliap_exchange_mock_" + style + "_" +
            std::to_string(std::random_device{}()) + ".pkl";

        // stop at, and report, the first command that fails
        std::string failed;
        auto run = [&](const std::string &commands) {
            if (!failed.empty()) return;
            lammps_commands_string(lmp, commands.c_str());
            if (lammps_has_error(lmp)) {
                char errmsg[1024] = {'\0'};
                lammps_get_last_error_message(lmp, errmsg, sizeof(errmsg));
                failed = commands.substr(0, commands.find('\n')) + ": " + errmsg;
            }
        };
        run("variable xfile string " + model);
        run(exchange_mock);
        run("python exchange_setup invoke");
        run("comm_style " + style);
        run(exchange_system);
        run(exchange_report);
        run("python exchange_report invoke");
        std::remove(model.c_str());

        EXPECT_EQ(failed, "");
        EXPECT_GE(get_equal_variable(lmp, "xcalls"), 2.0);
        EXPECT_GT(get_equal_variable(lmp, "xghosts"), 0.0);
        EXPECT_EQ(get_equal_variable(lmp, "xerr"), 0.0);
        lammps_close(lmp);
    }
}

TEST(MliapUnified, LongExchangeKokkos)
{
    long_exchange_kokkos("brick");
}

TEST(MliapUnified, LongExchangeKokkosTiled)
{
    long_exchange_kokkos("tiled");
}
} // namespace LAMMPS_NS
