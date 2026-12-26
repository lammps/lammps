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
#include "comm.h"
#include "force.h"
#include "info.h"
#include "lammps.h"
#include "library.h"
#include "pair_zero.h"
#include "lmptype.h"
#include "utils.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <functional>
#include <set>
#include <mpi.h>
#include <string>
#include <vector>

// whether to print verbose output (i.e. not capturing LAMMPS screen output).
bool verbose = false;

namespace LAMMPS_NS {

using ::testing::ContainsRegex;

// Comm::forward_comm(Pair *, int) and Comm::reverse_comm(Pair *, int) must size
// their buffers for the per-atom width a pair style requests at the time of the
// call.  Pair styles such as the KOKKOS version of ML-IAP change comm_forward
// and comm_reverse at run time to a width far beyond the one the buffers were
// sized for during setup.  This pair style lets a test choose the width: its
// pack functions write exactly "width" values per atom, all derived from the
// atom ID, its unpack functions check every value they receive, and both record
// the largest atom count passed to them.  The tests run with both the brick and
// the tiled communication pattern.

class PairCommProbe : public PairZero {
public:
    PairCommProbe(LAMMPS *lmp) : PairZero(lmp) {}

    int width       = 1;
    int maxpack     = 0;
    int maxunpack   = 0;
    int sumunpack   = 0;
    double maxerror = 0.0;
    // receive buffer positions that nonempty data from other ranks was unpacked from
    std::set<const double *> sources;
    const double *lastpack = nullptr;

    void reset(int w)
    {
        width     = w;
        maxpack   = 0;
        maxunpack = 0;
        sumunpack = 0;
        maxerror  = 0.0;
        sources.clear();
        lastpack = nullptr;
    }

    // data packed into one buffer and unpacked from the same buffer was a
    // self-exchange; anything else came from another rank.  Within one swap the
    // tiled pattern receives at offsets that are running sums of the message
    // sizes, so a nonempty message at a position other than the start of the
    // receive buffer means that one swap received several nonempty messages.
    void unpacked(const double *buf, int n)
    {
        maxunpack = std::max(maxunpack, n);
        sumunpack += n;
        if ((n > 0) && (buf != lastpack)) sources.insert(buf);
    }

    int pack_forward_comm(int n, int *list, double *buf, int, int *) override
    {
        maxpack  = std::max(maxpack, n);
        lastpack = buf;
        int m   = 0;
        for (int i = 0; i < n; ++i)
            for (int k = 0; k < width; ++k) buf[m++] = value(atom->tag[list[i]], k);
        return m;
    }

    void unpack_forward_comm(int n, int first, double *buf) override
    {
        unpacked(buf, n);
        int m = 0;
        for (int i = first; i < first + n; ++i)
            for (int k = 0; k < width; ++k) check(buf[m++], value(atom->tag[i], k));
    }

    int pack_reverse_comm(int n, int first, double *buf) override
    {
        maxpack  = std::max(maxpack, n);
        lastpack = buf;
        int m   = 0;
        for (int i = first; i < first + n; ++i)
            for (int k = 0; k < width; ++k) buf[m++] = value(atom->tag[i], k);
        return m;
    }

    void unpack_reverse_comm(int n, int *list, double *buf) override
    {
        unpacked(buf, n);
        int m = 0;
        for (int i = 0; i < n; ++i)
            for (int k = 0; k < width; ++k) check(buf[m++], value(atom->tag[list[i]], k));
    }

    // record the deviation of a received value; a NaN counts as infinitely wrong
    void check(double received, double expected)
    {
        double diff = std::fabs(received - expected);
        if (std::isnan(diff)) diff = HUGE_VAL;
        maxerror = std::max(maxerror, diff);
    }

    // exactly representable for all atom IDs and widths used here
    static double value(tagint tag, int k) { return 65536.0 * tag + k; }
};

static Pair *commprobe_creator(LAMMPS *lmp)
{
    return new PairCommProbe(lmp);
}

// a little slack for the extra space the buffer growth functions add
static constexpr double SLACK = 1.5 * 8.0 * 4096.0;

class CommPairBuffers : public LAMMPSTest, public ::testing::WithParamInterface<std::string> {
protected:
    PairCommProbe *probe = nullptr;
    int nprocs           = 1;
    int me               = 0;

    void SetUp() override
    {
        testbinary = "CommPairBuffers";
        Force::pair_styles().set_plugin("commprobe", &commprobe_creator);
        MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
        MPI_Comm_rank(MPI_COMM_WORLD, &me);
        LAMMPSTest::SetUp();
        BEGIN_HIDE_OUTPUT();
        command("comm_style      " + GetParam());
        command("units           lj");
        command("atom_style      atomic");
        command("lattice         fcc 0.8442");
        create_system();
        command("mass            1 1.0");
        command("pair_style      commprobe 2.5");
        command("pair_coeff      * *");
        command("run 0 post no");
        END_HIDE_OUTPUT();
        probe = dynamic_cast<PairCommProbe *>(lmp->force->pair);
    }

    virtual void create_system()
    {
        command("region          box block 0 4 0 4 0 4");
        command("create_box      1 box");
        command("create_atoms    1 box");
    }

    void TearDown() override
    {
        LAMMPSTest::TearDown();
        Force::pair_styles().clear_plugin("commprobe");
    }

    // largest error and per-atom count across all MPI ranks
    double max_error()
    {
        double all = 0.0;
        MPI_Allreduce(&probe->maxerror, &all, 1, MPI_DOUBLE, MPI_MAX, lmp->world);
        return all;
    }

    // smallest per-rank count across all MPI ranks
    int min_count(int count)
    {
        int all = 0;
        MPI_Allreduce(&count, &all, 1, MPI_INT, MPI_MIN, lmp->world);
        return all;
    }

    // every rank owns atoms and ghost atoms in this periodic system, so every
    // exchange must pack and unpack (and thus check) data on every rank
    void expect_exchanged()
    {
        EXPECT_EQ(max_error(), 0.0);
        EXPECT_GT(min_count(probe->maxpack), 0);
        EXPECT_GT(min_count(probe->maxunpack), 0);
    }

    // whether a condition holds on all MPI ranks
    bool all_ranks(bool flag)
    {
        int mine = flag ? 1 : 0, all = 0;
        MPI_Allreduce(&mine, &all, 1, MPI_INT, MPI_MIN, lmp->world);
        return all == 1;
    }

    // on one rank all swaps are periodic self-exchanges, which pack into the send
    // buffer and unpack from it: the receive buffer must not grow then.
    // otherwise the receive buffer may need to hold all atoms received in one
    // swap, which with the tiled pattern may come from several ranks.
    double max_growth(int width)
    {
        double atoms = probe->maxpack;
        if (nprocs > 1) atoms += probe->sumunpack;
        return 1.5 * 8.0 * atoms * width + 2.0 * SLACK;
    }
};

TEST_P(CommPairBuffers, Forward)
{
    ASSERT_NE(probe, nullptr);
    for (int width : {3, 2048, 7, 4096, 3}) {
        SCOPED_TRACE("width " + std::to_string(width));
        probe->reset(width);
        probe->comm_forward = width;
        double before       = lmp->comm->memory_usage();
        lmp->comm->forward_comm(probe);
        double growth = lmp->comm->memory_usage() - before;
        expect_exchanged();
        EXPECT_LE(growth, max_growth(width));
    }
}

TEST_P(CommPairBuffers, Reverse)
{
    ASSERT_NE(probe, nullptr);
    for (int width : {3, 2048, 7, 4096, 3}) {
        SCOPED_TRACE("width " + std::to_string(width));
        probe->reset(width);
        probe->comm_reverse     = width;
        probe->comm_reverse_off = 0;
        double before           = lmp->comm->memory_usage();
        lmp->comm->reverse_comm(probe);
        double growth = lmp->comm->memory_usage() - before;
        expect_exchanged();
        EXPECT_LE(growth, max_growth(width));
    }
}

// without an explicit size, reverse communication uses the larger of comm_reverse
// and comm_reverse_off
TEST_P(CommPairBuffers, ReverseOffWidth)
{
    ASSERT_NE(probe, nullptr);
    for (int width : {2048, 3, 4096}) {
        SCOPED_TRACE("width " + std::to_string(width));
        probe->reset(width);
        probe->comm_reverse     = 1;
        probe->comm_reverse_off = width;
        double before           = lmp->comm->memory_usage();
        lmp->comm->reverse_comm(probe);
        double growth = lmp->comm->memory_usage() - before;
        expect_exchanged();
        EXPECT_LE(growth, max_growth(width));
    }
}

// an explicit size bounds what the pair style packs per atom: the buffers must
// be sized for it and not for a (much larger) default width
TEST_P(CommPairBuffers, ForwardExplicitSize)
{
    ASSERT_NE(probe, nullptr);
    probe->comm_forward = 65536;
    for (int width : {2, 1024, 2}) {
        SCOPED_TRACE("width " + std::to_string(width));
        probe->reset(width);
        double before = lmp->comm->memory_usage();
        lmp->comm->forward_comm(probe, width);
        double growth = lmp->comm->memory_usage() - before;
        expect_exchanged();
        EXPECT_LE(growth, max_growth(width));
    }
}

TEST_P(CommPairBuffers, ReverseExplicitSize)
{
    ASSERT_NE(probe, nullptr);
    probe->comm_reverse     = 65536;
    probe->comm_reverse_off = 65536;
    for (int width : {2, 1024, 2}) {
        SCOPED_TRACE("width " + std::to_string(width));
        probe->reset(width);
        double before = lmp->comm->memory_usage();
        lmp->comm->reverse_comm(probe, width);
        double growth = lmp->comm->memory_usage() - before;
        expect_exchanged();
        EXPECT_LE(growth, max_growth(width));
    }
}

// requests beyond the largest buffer size are rejected before any buffer is
// grown or any data is packed: a count times width product exceeding the int
// range, and a product that fits, but not with the growth slack added
TEST_P(CommPairBuffers, SizeLimit)
{
    ASSERT_NE(probe, nullptr);
    // error->one() on only some ranks would abort an MPI run
    if (nprocs > 1) GTEST_SKIP() << "Size limit test requires a single MPI rank";

    probe->reset(1);
    probe->comm_forward = 1;
    lmp->comm->forward_comm(probe);
    const int count = probe->maxpack;
    ASSERT_GT(count, 1);

    const char *limit_error = ".*ERROR on proc 0: Pair communication buffer exceeds maximum size.*";
    const int huge      = MAXSMALLINT / count + 1;    // count * huge exceeds MAXSMALLINT
    const int padded    = MAXSMALLINT / count;        // fits, but not with growth slack
    const double before = lmp->comm->memory_usage();

    for (int width : {huge, padded}) {
        SCOPED_TRACE("width " + std::to_string(width));
        probe->reset(width);
        probe->comm_forward = width;
        TEST_FAILURE(limit_error, lmp->comm->forward_comm(probe););
        TEST_FAILURE(limit_error, lmp->comm->forward_comm(probe, width););
        probe->comm_reverse     = width;
        probe->comm_reverse_off = 0;
        TEST_FAILURE(limit_error, lmp->comm->reverse_comm(probe););
        probe->comm_reverse     = 1;
        probe->comm_reverse_off = width;
        TEST_FAILURE(limit_error, lmp->comm->reverse_comm(probe););
        TEST_FAILURE(limit_error, lmp->comm->reverse_comm(probe, width););
        EXPECT_EQ(probe->maxpack, 0);
    }
    EXPECT_EQ(lmp->comm->memory_usage(), before);
}

// With an irregular recursive bisection, the tiled pattern receives from several
// ranks in one swap, at increasing offsets of the receive buffer, which must then
// hold the data from all of them
TEST_P(CommPairBuffers, TiledSeveralSources)
{
    ASSERT_NE(probe, nullptr);
    if ((GetParam() != "tiled") || (nprocs < 4))
        GTEST_SKIP() << "Test requires comm style tiled and at least four MPI ranks";

    BEGIN_HIDE_OUTPUT();
    command("region          corner block 0 2.5 0 2.5 0 2.5");
    command("delete_atoms    region corner");
    command("balance         1.0 rcb");
    command("run 0 post no");
    END_HIDE_OUTPUT();

    int nforward = 0, nreverse = 0;
    for (int width : {3, 2048, 7, 4096, 3}) {
        SCOPED_TRACE("width " + std::to_string(width));
        probe->reset(width);
        probe->comm_forward = width;
        double before       = lmp->comm->memory_usage();
        lmp->comm->forward_comm(probe);
        double growth = lmp->comm->memory_usage() - before;
        nforward      = std::max(nforward, (int)probe->sources.size());
        expect_exchanged();
        EXPECT_LE(growth, max_growth(width));

        probe->reset(width);
        probe->comm_reverse     = width;
        probe->comm_reverse_off = 0;
        before                  = lmp->comm->memory_usage();
        lmp->comm->reverse_comm(probe);
        growth   = lmp->comm->memory_usage() - before;
        nreverse = std::max(nreverse, (int)probe->sources.size());
        expect_exchanged();
        EXPECT_LE(growth, max_growth(width));
    }
    int all = 0;
    MPI_Allreduce(&nforward, &all, 1, MPI_INT, MPI_MAX, lmp->world);
    EXPECT_GT(all, 1);
    MPI_Allreduce(&nreverse, &all, 1, MPI_INT, MPI_MAX, lmp->world);
    EXPECT_GT(all, 1);
}

// With two ranks and all atoms owned by rank 0, rank 1 only receives in forward
// and only sends in reverse communication, and rank 0 the other way round.  The
// boundaries perpendicular to the decomposition are not periodic, so there are
// no periodic self-exchanges.  A request too large for the buffers is then
// rejected on the receiving rank by its receive buffer requirement alone.  If it
// were not, that rank would go on to wait for data the other rank never sends;
// the MPI tests therefore have a time limit.

class CommPairReceiveLimit : public CommPairBuffers {
protected:
    void create_system() override
    {
        command("boundary        p f f");
        if (nprocs == 2) command("processors      2 1 1");
        command("region          box block 0 4 0 4 0 4");
        command("create_box      1 box");
        command("region          left block 0 1.9 0 3.9 0 3.9");
        command("create_atoms    1 region left");
    }

    // whether the call fails with the buffer size error on this rank
    bool rejected(const std::function<void()> &call)
    {
        bool flag = false;
        BEGIN_HIDE_OUTPUT();
        try {
            call();
        } catch (std::exception &e) {
            flag = utils::strmatch(e.what(), "Pair communication buffer exceeds maximum size");
        }
        END_HIDE_OUTPUT();
        return flag;
    }
};

TEST_P(CommPairReceiveLimit, ReceiveOnly)
{
    ASSERT_NE(probe, nullptr);
    if (nprocs != 2) GTEST_SKIP() << "Receive limit test requires two MPI ranks";

    // check the communication pattern this test relies on
    probe->reset(1);
    probe->comm_forward = 1;
    lmp->comm->forward_comm(probe);
    EXPECT_EQ(max_error(), 0.0);
    ASSERT_TRUE(all_ranks((me == 0) ? (probe->maxunpack == 0) : (probe->maxpack == 0)));
    int count = 0;
    MPI_Allreduce(&probe->maxpack, &count, 1, MPI_INT, MPI_MAX, lmp->world);
    ASSERT_TRUE(all_ranks((me == 0) || (probe->maxunpack == count)));
    ASSERT_GT(count, 1);

    probe->reset(1);
    probe->comm_reverse     = 1;
    probe->comm_reverse_off = 0;
    lmp->comm->reverse_comm(probe);
    EXPECT_EQ(max_error(), 0.0);
    ASSERT_TRUE(all_ranks((me == 0) ? (probe->maxpack == 0) : (probe->maxunpack == 0)));
    ASSERT_TRUE(all_ranks((me == 1) || (probe->maxunpack == count)));

    const int huge      = MAXSMALLINT / count + 1;    // count * huge exceeds MAXSMALLINT
    const int padded    = MAXSMALLINT / count;        // fits, but not with growth slack
    const double before = lmp->comm->memory_usage();

    for (int width : {huge, padded}) {
        SCOPED_TRACE("width " + std::to_string(width));
        probe->reset(width);
        probe->comm_forward = width;
        EXPECT_TRUE(all_ranks(rejected([&] { lmp->comm->forward_comm(probe); })));
        EXPECT_TRUE(all_ranks(rejected([&] { lmp->comm->forward_comm(probe, width); })));
        probe->comm_reverse     = width;
        probe->comm_reverse_off = 0;
        EXPECT_TRUE(all_ranks(rejected([&] { lmp->comm->reverse_comm(probe); })));
        probe->comm_reverse     = 1;
        probe->comm_reverse_off = width;
        EXPECT_TRUE(all_ranks(rejected([&] { lmp->comm->reverse_comm(probe); })));
        EXPECT_TRUE(all_ranks(rejected([&] { lmp->comm->reverse_comm(probe, width); })));
        EXPECT_TRUE(all_ranks(probe->maxpack == 0));
    }
    EXPECT_TRUE(all_ranks(lmp->comm->memory_usage() == before));
}

static std::string style_name(const ::testing::TestParamInfo<std::string> &info)
{
    return info.param;
}

INSTANTIATE_TEST_SUITE_P(CommStyle, CommPairBuffers, ::testing::Values("brick", "tiled"),
                         style_name);
INSTANTIATE_TEST_SUITE_P(CommStyle, CommPairReceiveLimit, ::testing::Values("brick", "tiled"),
                         style_name);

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

    // only rank 0 reports and writes --gtest_output files in MPI runs
    int me = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &me);
    if (me != 0) {
        auto &listeners = ::testing::UnitTest::GetInstance()->listeners();
        delete listeners.Release(listeners.default_result_printer());
        delete listeners.Release(listeners.default_xml_generator());
    }

    int rv = RUN_ALL_TESTS();

    // finalize the KOKKOS package explicitly: otherwise Kokkos is torn down by
    // static destructors at program exit, leading to segfaults in some cases

    lammps_kokkos_finalize();

    MPI_Finalize();
    return rv;
}
