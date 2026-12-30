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

// Tests for compute reduce/sphere/atom.
//
// Results are compared against an independent brute-force reference: every
// rank gathers the positions, types and molecule IDs of all atoms and sums
// the input values over all periodic images within the cutoff, honoring the
// self and group keywords, neigh_modify exclusions, triclinic boxes, 2d and
// non-periodic dimensions.  It does not use LAMMPS neighbor lists.
//
// The executable is also registered as a test with 4 MPI ranks.

#include "../testing/core.h"
#include "../testing/mpitesting.h"

#include "atom.h"
#include "comm.h"
#include "compute.h"
#include "domain.h"
#include "fmt/format.h"
#include "group.h"
#include "info.h"
#include "input.h"
#include "lammps.h"
#include "library.h"
#include "modify.h"
#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <mpi.h>
#include <string>
#include <unordered_map>
#include <vector>

#define STRINGIFY(val) XSTR(val)
#define XSTR(val) #val

// whether to print verbose output (i.e. not capturing LAMMPS screen output).
bool verbose = false;

using ::testing::HasSubstr;
using ::testing::Not;

// an error must be raised, and its message (available on all MPI ranks)
// must contain the given text
#define EXPECT_ERROR(text, ...)                                                   \
    {                                                                             \
        bool thrown = false;                                                      \
        std::string what;                                                         \
        BEGIN_HIDE_OUTPUT();                                                      \
        try {                                                                     \
            __VA_ARGS__;                                                          \
        } catch (LAMMPSException & e) {                                           \
            thrown = true;                                                        \
            what   = e.what();                                                    \
        }                                                                         \
        END_HIDE_OUTPUT();                                                        \
        EXPECT_TRUE(thrown) << "no error raised, expected: " << text;             \
        EXPECT_THAT(what, HasSubstr(text));                                       \
    }

static const char WARNTEXT[] = "WARNING: Compute reduce/sphere/atom cutoff";

namespace LAMMPS_NS {

class ComputeReduceSphereAtomTest : public LAMMPSTest {
protected:
    // all atoms of the system, gathered on every rank
    struct Snapshot {
        int n = 0;
        std::vector<double> x;              // 3 per atom
        std::vector<long> tag;
        std::vector<int> type, mol;
        std::unordered_map<long, int> index; // tag -> position in the lists
        double a[3], b[3], c[3];            // box edge vectors
        int periodic[3];
        int dimension;
        bool orthogonal;
    };

    using ValueFn   = std::function<double(const Snapshot &, int)>;
    using SelectFn  = std::function<bool(const Snapshot &, int)>;
    using ExcludeFn = std::function<bool(const Snapshot &, int, int)>;

    void SetUp() override
    {
        testbinary = "ComputeReduceSphereAtomTest";
        LAMMPSTest::SetUp();
        if (!Info::has_package("EXTRA-COMPUTE")) GTEST_SKIP() << "EXTRA-COMPUTE not installed";
    }

    int me() const { return lmp->comm->me; }

    Snapshot snapshot()
    {
        Snapshot s;
        const int nlocal = lmp->atom->nlocal;
        const int nper   = 6;
        std::vector<double> mine(nper * nlocal);
        for (int i = 0; i < nlocal; ++i) {
            mine[nper * i + 0] = (double)lmp->atom->tag[i];
            mine[nper * i + 1] = lmp->atom->type[i];
            mine[nper * i + 2] = lmp->atom->molecule ? (double)lmp->atom->molecule[i] : 0.0;
            for (int k = 0; k < 3; ++k) mine[nper * i + 3 + k] = lmp->atom->x[i][k];
        }
        int nprocs;
        MPI_Comm_size(lmp->world, &nprocs);
        std::vector<int> counts(nprocs), displs(nprocs);
        int mycount = nper * nlocal;
        MPI_Allgather(&mycount, 1, MPI_INT, counts.data(), 1, MPI_INT, lmp->world);
        int total = 0;
        for (int p = 0; p < nprocs; ++p) {
            displs[p] = total;
            total += counts[p];
        }
        std::vector<double> all(total);
        MPI_Allgatherv(mine.data(), mycount, MPI_DOUBLE, all.data(), counts.data(),
                       displs.data(), MPI_DOUBLE, lmp->world);

        s.n = total / nper;
        s.x.resize(3 * s.n);
        s.tag.resize(s.n);
        s.type.resize(s.n);
        s.mol.resize(s.n);
        for (int g = 0; g < s.n; ++g) {
            s.tag[g]  = (long)all[nper * g + 0];
            s.type[g] = (int)all[nper * g + 1];
            s.mol[g]  = (int)all[nper * g + 2];
            for (int k = 0; k < 3; ++k) s.x[3 * g + k] = all[nper * g + 3 + k];
            s.index[s.tag[g]] = g;
        }

        auto *domain = lmp->domain;
        s.a[0] = domain->xprd, s.a[1] = 0.0, s.a[2] = 0.0;
        s.b[0] = domain->xy, s.b[1] = domain->yprd, s.b[2] = 0.0;
        s.c[0] = domain->xz, s.c[1] = domain->yz, s.c[2] = domain->zprd;
        for (int k = 0; k < 3; ++k) s.periodic[k] = domain->periodicity[k];
        s.dimension = domain->dimension;
        if (s.dimension == 2) s.periodic[2] = 0;
        s.orthogonal = (domain->triclinic == 0);
        return s;
    }

    // brute-force reference for every atom of the snapshot
    std::vector<double> reference(const Snapshot &s, double rc, const ValueFn &value,
                                  bool ave = false, bool self = true,
                                  const SelectFn &nb = nullptr, const ExcludeFn &excl = nullptr)
    {
        const double rcsq = rc * rc;
        const double L[3] = {s.a[0], s.b[1], s.c[2]};

        // the minimum image is the only one within rc for an orthogonal box
        // if rc is at most half the box length in all periodic dimensions
        bool fast = s.orthogonal;
        for (int k = 0; k < 3; ++k)
            if (s.periodic[k] && (rc > 0.5 * L[k])) fast = false;

        std::vector<std::array<double, 3>> shifts;
        const int nmax[3] = {s.periodic[0] ? 2 : 0, s.periodic[1] ? 2 : 0, s.periodic[2] ? 2 : 0};
        for (int i = -nmax[0]; i <= nmax[0]; ++i)
            for (int j = -nmax[1]; j <= nmax[1]; ++j)
                for (int k = -nmax[2]; k <= nmax[2]; ++k)
                    shifts.push_back({i * s.a[0] + j * s.b[0] + k * s.c[0],
                                      i * s.a[1] + j * s.b[1] + k * s.c[1],
                                      i * s.a[2] + j * s.b[2] + k * s.c[2]});

        std::vector<double> result(s.n, 0.0);
        for (int gi = 0; gi < s.n; ++gi) {
            double sum = 0.0;
            int count  = 0;
            if (self && (!nb || nb(s, gi))) {
                sum += value(s, gi);
                ++count;
            }
            for (int gj = 0; gj < s.n; ++gj) {
                if (nb && !nb(s, gj)) continue;
                if (excl && excl(s, gi, gj)) continue;
                double d[3];
                for (int k = 0; k < 3; ++k) d[k] = s.x[3 * gj + k] - s.x[3 * gi + k];
                if (fast) {
                    for (int k = 0; k < 3; ++k)
                        if (s.periodic[k]) d[k] -= L[k] * std::round(d[k] / L[k]);
                    const double rsq = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
                    if ((gj != gi) && (rsq < rcsq)) {
                        sum += value(s, gj);
                        ++count;
                    }
                } else {
                    for (const auto &sh : shifts) {
                        const double dx = d[0] + sh[0], dy = d[1] + sh[1], dz = d[2] + sh[2];
                        const double rsq = dx * dx + dy * dy + dz * dz;
                        if ((rsq > 0.0) && (rsq < rcsq)) {
                            sum += value(s, gj);
                            ++count;
                        }
                    }
                }
            }
            result[gi] = (ave && count) ? sum / count : sum;
        }
        return result;
    }

    // evaluate a compute outside of a run, as at the end of a step
    Compute *evaluate(const std::string &id)
    {
        auto *compute = lmp->modify->get_compute_by_id(id);
        EXPECT_NE(compute, nullptr) << "compute " << id;
        if (!compute) return nullptr;
        lmp->modify->clearstep_compute();
        compute->compute_peratom();
        return compute;
    }

    // compare one output column (0 = per-atom vector) with the reference;
    // atoms not in the compute group must report 0.0
    void check(const std::string &id, int col, const Snapshot &s, const std::vector<double> &ref,
               const std::string &where = "")
    {
        auto *compute = evaluate(id);
        if (!compute) return;
        const int nlocal = lmp->atom->nlocal;
        const int *mask  = lmp->atom->mask;
        int nbad         = 0;
        for (int i = 0; i < nlocal; ++i) {
            const double got = (col == 0) ? compute->vector_atom[i] : compute->array_atom[i][col - 1];
            const long tag   = (long)lmp->atom->tag[i];
            const double expect =
                (mask[i] & compute->groupbit) ? ref[s.index.at(tag)] : 0.0;
            const double tol = 1.0e-12 * std::max(1.0, std::fabs(expect));
            if (std::fabs(got - expect) > tol) {
                if (++nbad <= 5)
                    ADD_FAILURE() << "compute " << id << " column " << col << " atom " << tag
                                  << ": got " << got << ", expected " << expect << " " << where;
            }
        }
        int allbad = 0;
        MPI_Allreduce(&nbad, &allbad, 1, MPI_INT, MPI_SUM, lmp->world);
        EXPECT_EQ(allbad, 0) << "compute " << id << " column " << col << " " << where;
    }

    // values used as inputs, as functions of atom ID and type
    static double val_id(const Snapshot &s, int g) { return (double)s.tag[g]; }
    static double val_type(const Snapshot &s, int g) { return (double)s.type[g]; }

    // a randomly displaced fcc lattice of LJ atoms, 2 types, with a shorter
    // pair cutoff for the 1-2 type pair.  box length 8.4, half 4.2
    void lj_system(int ncell = 5)
    {
        HIDE_OUTPUT([&] {
            command("units lj");
            command("atom_style atomic");
            command("atom_modify map array");
            command("lattice fcc 0.8442");
            command(fmt::format("region box block 0 {0} 0 {0} 0 {0}", ncell));
            command("create_box 2 box");
            command("create_atoms 1 box");
            command("set type 1 type/fraction 2 0.4 777");
            command("mass * 1.0");
            command("displace_atoms all random 0.1 0.1 0.1 4321 units box");
            command("pair_style lj/cut 2.5");
            command("pair_coeff * * 1.0 1.0");
            command("pair_coeff 1 2 1.0 1.0 1.3");
            command("neighbor 0.3 bin");
            command("comm_modify cutoff 4.0");
            command("group A type 1");
            command("group B type 2");
            command("variable id atom id");
        });
    }

    // the 29 atom, 4 molecule system of the unit tests, without forces
    void fourmol_system(const std::string &special)
    {
        HIDE_OUTPUT([&] {
            command("variable input_dir index \"" STRINGIFY(TEST_INPUT_FOLDER) "\"");
            command("include \"${input_dir}/in.fourmol\"");
            command("special_bonds lj/coul " + special);
            command("variable id atom id");
        });
    }

    // water molecules from a molecule template (atom style template with
    // charges), with the given pair style and special_bonds weights.  in a
    // 3-atom molecule every pair of atoms is a 1-2 or 1-3 special pair
    void template_system(const std::string &pairstyle, const std::string &special)
    {
        if (me() == 0) {
            std::ofstream mol("reduce_sphere_atom_water.mol");
            mol << "# water\n\n3 atoms\n2 bonds\n1 angles\n\n"
                << "Coords\n\n1 0.0 0.0 0.0\n2 0.9572 0.0 0.0\n3 -0.2400 0.9266 0.0\n\n"
                << "Types\n\n1 1\n2 2\n3 2\n\n"
                << "Charges\n\n1 -0.8\n2 0.4\n3 0.4\n\n"
                << "Bonds\n\n1 1 1 2\n2 1 1 3\n\n"
                << "Angles\n\n1 1 2 1 3\n\n"
                << "Special Bond Counts\n\n1 2 0 0\n2 1 1 0\n3 1 1 0\n\n"
                << "Special Bonds\n\n1 2 3\n2 1 3\n3 1 2\n";
        }
        MPI_Barrier(lmp->world);
        HIDE_OUTPUT([&] {
            command("units real");
            command("molecule water reduce_sphere_atom_water.mol");
            command("atom_style hybrid template water charge");
            command("region box block 0 20 0 20 0 20 units box");
            command("create_box 2 box bond/types 1 angle/types 1");
            command("create_atoms 0 random 60 12345 NULL mol water 67890 overlap 2.5 maxtry 200");
            command("mass * 1.0");
            command("bond_style zero");
            command("bond_coeff *");
            command("angle_style zero");
            command("angle_coeff *");
            command("pair_style " + pairstyle);
            command("special_bonds lj/coul " + special);
            command("variable id atom id");
        });
    }

    int count_warnings(const std::string &output)
    {
        int n = 0;
        for (auto pos = output.find(WARNTEXT); pos != std::string::npos;
             pos      = output.find(WARNTEXT, pos + 1))
            ++n;
        return n;
    }
};

// ----------------------------------------------------------------------
// results
// ----------------------------------------------------------------------

TEST_F(ComputeReduceSphereAtomTest, sum_and_average)
{
    lj_system();
    HIDE_OUTPUT([&] {
        command("compute s all reduce/sphere/atom sum v_id cutoff 2.0");
        command("compute a all reduce/sphere/atom ave v_id cutoff 2.0");
        command("run 0 post no");
    });
    auto s = snapshot();
    check("s", 0, s, reference(s, 2.0, val_id));
    check("a", 0, s, reference(s, 2.0, val_id, true));
}

TEST_F(ComputeReduceSphereAtomTest, output_shape)
{
    lj_system();
    HIDE_OUTPUT([&] {
        command("compute p all property/atom id type x");
        command("compute one all reduce/sphere/atom sum v_id cutoff 2.0");
        command("compute two all reduce/sphere/atom sum v_id c_p[2] cutoff 2.0");
        command("compute wild all reduce/sphere/atom sum c_p[*] cutoff 2.0");
        command("compute part all reduce/sphere/atom sum c_p[2*] cutoff 2.0");
    });
    auto *one  = lmp->modify->get_compute_by_id("one");
    auto *two  = lmp->modify->get_compute_by_id("two");
    auto *wild = lmp->modify->get_compute_by_id("wild");
    auto *part = lmp->modify->get_compute_by_id("part");
    EXPECT_EQ(one->peratom_flag, 1);
    EXPECT_EQ(one->size_peratom_cols, 0);
    EXPECT_EQ(two->size_peratom_cols, 2);
    EXPECT_EQ(wild->size_peratom_cols, 3);
    EXPECT_EQ(part->size_peratom_cols, 2);
}

TEST_F(ComputeReduceSphereAtomTest, compute_group_self_and_group_keyword)
{
    lj_system();
    HIDE_OUTPUT([&] {
        command("compute noself all reduce/sphere/atom sum v_id self no cutoff 2.0");
        command("compute grpA A reduce/sphere/atom sum v_id cutoff 2.0");
        command("compute nbB all reduce/sphere/atom ave v_id cutoff 2.0 group B");
        command("compute mixed A reduce/sphere/atom sum v_id group B self no cutoff 2.7");
        command("compute selfout A reduce/sphere/atom sum v_id group B cutoff 2.0");
        command("run 0 post no");
    });
    auto s     = snapshot();
    auto inB   = [](const Snapshot &s, int g) { return s.type[g] == 2; };
    check("noself", 0, s, reference(s, 2.0, val_id, false, false));
    check("grpA", 0, s, reference(s, 2.0, val_id));    // atoms not in A must be 0
    check("nbB", 0, s, reference(s, 2.0, val_id, true, true, inB));
    check("mixed", 0, s, reference(s, 2.7, val_id, false, false, inB));
    // self yes, but an atom of type 1 is not in the neighbor group B
    check("selfout", 0, s, reference(s, 2.0, val_id, false, true, inB));
}

TEST_F(ComputeReduceSphereAtomTest, input_types)
{
    lj_system();
    HIDE_OUTPUT([&] {
        command("compute pid all property/atom id");
        command("compute p all property/atom id type");
        command("fix store all store/state 0 v_id");
        command("fix prop all property/atom i_iv d_dv i2_ia 2 d2_da 2");
        command("variable iv atom id%7-3");
        command("variable dv atom 0.5*id");
        command("variable ia1 atom id%5");
        command("variable ia2 atom 1000-id");
        command("variable da1 atom 0.25*id");
        command("variable da2 atom -1.5*id");
        command("set group all i_iv v_iv");
        command("set group all d_dv v_dv");
        command("set group all i2_ia[1] v_ia1");
        command("set group all i2_ia[2] v_ia2");
        command("set group all d2_da[1] v_da1");
        command("set group all d2_da[2] v_da2");
        command("compute cv all reduce/sphere/atom sum c_pid cutoff 2.0");
        command("compute ca all reduce/sphere/atom sum c_p[*] cutoff 2.0");
        command("compute fx all reduce/sphere/atom sum f_store cutoff 2.0");
        command("compute cust all reduce/sphere/atom sum i_iv d_dv i2_ia[1] i2_ia[2] "
                "d2_da[1] d2_da[2] cutoff 2.0");
        command("compute custw all reduce/sphere/atom ave d2_da[*] i2_ia[*] cutoff 2.7");
        command("compute partw all reduce/sphere/atom sum i2_ia[2*] d2_da[*1] cutoff 2.0");
        command("run 0 post no");
    });
    auto s = snapshot();
    auto f = [](std::function<double(long)> fn) {
        return [fn](const Snapshot &s, int g) { return fn(s.tag[g]); };
    };
    auto iv  = f([](long t) { return (double)(t % 7 - 3); });
    auto dv  = f([](long t) { return 0.5 * t; });
    auto ia1 = f([](long t) { return (double)(t % 5); });
    auto ia2 = f([](long t) { return (double)(1000 - t); });
    auto da1 = f([](long t) { return 0.25 * t; });
    auto da2 = f([](long t) { return -1.5 * t; });

    check("cv", 0, s, reference(s, 2.0, val_id));
    check("ca", 1, s, reference(s, 2.0, val_id));
    check("ca", 2, s, reference(s, 2.0, val_type));
    check("fx", 0, s, reference(s, 2.0, val_id));
    check("cust", 1, s, reference(s, 2.0, iv));
    check("cust", 2, s, reference(s, 2.0, dv));
    check("cust", 3, s, reference(s, 2.0, ia1));
    check("cust", 4, s, reference(s, 2.0, ia2));
    check("cust", 5, s, reference(s, 2.0, da1));
    check("cust", 6, s, reference(s, 2.0, da2));
    check("custw", 1, s, reference(s, 2.7, da1, true));
    check("custw", 2, s, reference(s, 2.7, da2, true));
    check("custw", 3, s, reference(s, 2.7, ia1, true));
    check("custw", 4, s, reference(s, 2.7, ia2, true));
    check("partw", 1, s, reference(s, 2.0, ia2));
    check("partw", 2, s, reference(s, 2.0, da1));
}

// ----------------------------------------------------------------------
// cutoff
// ----------------------------------------------------------------------

TEST_F(ComputeReduceSphereAtomTest, default_cutoff_is_pair_cutoff)
{
    // with per-type pair cutoffs, the default is the largest one (2.5)
    lj_system();
    HIDE_OUTPUT([&] {
        command("compute def all reduce/sphere/atom sum v_id");
        command("compute exp all reduce/sphere/atom sum v_id cutoff 2.5");
        command("run 0 post no");
    });
    auto s = snapshot();
    check("def", 0, s, reference(s, 2.5, val_id));
    check("exp", 0, s, reference(s, 2.5, val_id));
}

TEST_F(ComputeReduceSphereAtomTest, default_cutoff_follows_pair_style)
{
    // compute defined before the pair style, pair cutoff changed between runs
    HIDE_OUTPUT([&] {
        command("units lj");
        command("atom_style atomic");
        command("lattice fcc 0.8442");
        command("region box block 0 5 0 5 0 5");
        command("create_box 1 box");
        command("create_atoms 1 box");
        command("mass 1 1.0");
        command("displace_atoms all random 0.1 0.1 0.1 4321 units box");
        command("variable id atom id");
        // a ghost cutoff large enough for either radius, so that using the
        // wrong one shows up as wrong values instead of an error
        command("comm_modify cutoff 3.0");
        command("compute def all reduce/sphere/atom sum v_id");
        command("pair_style lj/cut 2.5");
        command("pair_coeff * * 1.0 1.0");
        command("run 0 post no");
    });
    auto s = snapshot();
    check("def", 0, s, reference(s, 2.5, val_id), "with pair cutoff 2.5");
    HIDE_OUTPUT([&] {
        command("pair_style lj/cut 1.6");
        command("pair_coeff * * 1.0 1.0");
        command("run 0 post no");
    });
    s = snapshot();
    check("def", 0, s, reference(s, 1.6, val_id), "with pair cutoff 1.6");
}

TEST_F(ComputeReduceSphereAtomTest, no_pair_style_with_cutoff)
{
    HIDE_OUTPUT([&] {
        command("units lj");
        command("atom_style atomic");
        command("lattice fcc 0.8442");
        command("region box block 0 5 0 5 0 5");
        command("create_box 1 box");
        command("create_atoms 1 box");
        command("mass 1 1.0");
        command("displace_atoms all random 0.1 0.1 0.1 4321 units box");
        command("variable id atom id");
        command("comm_modify cutoff 2.5");
        command("compute s all reduce/sphere/atom sum v_id cutoff 2.0");
        command("run 0 post no");
    });
    auto s = snapshot();
    check("s", 0, s, reference(s, 2.0, val_id));
}

TEST_F(ComputeReduceSphereAtomTest, cutoff_beyond_pair_cutoff)
{
    // 3.5 + skin 0.3 needs a ghost cutoff of 3.8; lj_system() sets 4.0
    lj_system();
    HIDE_OUTPUT([&] {
        command("compute big all reduce/sphere/atom ave v_id cutoff 3.5");
        command("run 0 post no");
    });
    auto s = snapshot();
    check("big", 0, s, reference(s, 3.5, val_id, true));
}

// ----------------------------------------------------------------------
// neighbor lists are rebuilt only on reneighboring steps and reused in
// between, so the compute must request cutoff + skin.  check every step of
// a short run for cutoffs inside the pair cutoff, between the pair cutoff
// and the pair cutoff + skin, and beyond, with a shorter 1-2 pair cutoff
// ----------------------------------------------------------------------

TEST_F(ComputeReduceSphereAtomTest, neighbor_list_between_rebuilds)
{
    lj_system();
    HIDE_OUTPUT([&] {
        command("velocity all create 2.5 87287 loop geom");
        command("fix nve all nve");
        command("neigh_modify every 1 delay 0 check yes");
        command("compute r14 all reduce/sphere/atom sum v_id cutoff 1.4");
        command("compute r27 all reduce/sphere/atom sum v_id cutoff 2.7");
        command("compute r35 all reduce/sphere/atom ave v_id cutoff 3.5");
        command("run 0 post no");
    });
    const int nsteps = 60;
    for (int step = 1; step <= nsteps; ++step) {
        HIDE_OUTPUT([&] {
            command("run 1 pre no post no");
        });
        auto s           = snapshot();
        std::string where = fmt::format("at step {}", step);
        check("r14", 0, s, reference(s, 1.4, val_id), where);
        check("r27", 0, s, reference(s, 2.7, val_id), where);
        check("r35", 0, s, reference(s, 3.5, val_id, true), where);
        if (HasFailure()) break;
    }
}

// ----------------------------------------------------------------------
// bonded systems: special_bonds and neigh_modify exclude
// ----------------------------------------------------------------------

TEST_F(ComputeReduceSphereAtomTest, special_bonds_are_counted)
{
    if (!Info::has_package("MOLECULE")) GTEST_SKIP() << "MOLECULE not installed";
    for (const std::string special : {"0.0 0.0 0.0", "0.0 1.0 1.0", "1.0 1.0 1.0", "0.0 0.5 0.0"}) {
        HIDE_OUTPUT([&] {
            command("clear");
        });
        fourmol_system(special);
        HIDE_OUTPUT([&] {
            command("compute s all reduce/sphere/atom sum v_id cutoff 3.0");
            command("compute n all reduce/sphere/atom sum v_id self no cutoff 1.6");
            command("run 0 post no");
        });
        auto s = snapshot();
        check("s", 0, s, reference(s, 3.0, val_id), "special_bonds " + special);
        check("n", 0, s, reference(s, 1.6, val_id, false, false), "special_bonds " + special);
    }
}

TEST_F(ComputeReduceSphereAtomTest, neigh_modify_exclude)
{
    if (!Info::has_package("MOLECULE")) GTEST_SKIP() << "MOLECULE not installed";
    // exclusions apply to all pairs, including special pairs that would
    // otherwise be added back
    for (const std::string special : {"0.0 0.0 0.0", "1.0 1.0 1.0"}) {
        HIDE_OUTPUT([&] {
            command("clear");
        });
        fourmol_system(special);
        HIDE_OUTPUT([&] {
            command("neigh_modify exclude type 1 2");
            command("compute s all reduce/sphere/atom sum v_id cutoff 3.0");
            command("run 0 post no");
        });
        auto s     = snapshot();
        auto extyp = [](const Snapshot &s, int i, int j) {
            return (s.type[i] == 1 && s.type[j] == 2) || (s.type[i] == 2 && s.type[j] == 1);
        };
        check("s", 0, s, reference(s, 3.0, val_id, false, true, nullptr, extyp),
              "exclude type, special_bonds " + special);

        HIDE_OUTPUT([&] {
            command("clear");
        });
        fourmol_system(special);
        HIDE_OUTPUT([&] {
            command("neigh_modify exclude molecule/intra all");
            command("compute s all reduce/sphere/atom sum v_id cutoff 3.0");
            command("run 0 post no");
        });
        s          = snapshot();
        auto exmol = [](const Snapshot &s, int i, int j) { return s.mol[i] == s.mol[j]; };
        check("s", 0, s, reference(s, 3.0, val_id, false, true, nullptr, exmol),
              "exclude molecule/intra, special_bonds " + special);
    }
}

// ----------------------------------------------------------------------
// molecule template systems: dropped special pairs are not added back, and
// a warning says so.  KSPACE and some pair styles (e.g. coul/dsf) keep the
// special pairs in the neighbor list with zero weight: they are counted and
// there must be no warning
// ----------------------------------------------------------------------

static const char TMPLTEXT[] = "special pairs excluded by special_bonds are not counted";

TEST_F(ComputeReduceSphereAtomTest, template_special_pairs_dropped)
{
    if (!Info::has_package("MOLECULE")) GTEST_SKIP() << "MOLECULE not installed";
    template_system("lj/cut 6.0", "0.0 0.0 0.0");
    HIDE_OUTPUT([&] {
        command("pair_coeff * * 0.1 3.0");
        command("compute s all reduce/sphere/atom sum v_id cutoff 3.0");
    });
    auto out = CAPTURE_OUTPUT([&] {
        command("run 0 post no");
    });
    if (me() == 0) EXPECT_THAT(out, HasSubstr(TMPLTEXT));
    auto s     = snapshot();
    auto exmol = [](const Snapshot &s, int i, int j) { return (i != j) && (s.mol[i] == s.mol[j]); };
    check("s", 0, s, reference(s, 3.0, val_id, false, true, nullptr, exmol));
}

TEST_F(ComputeReduceSphereAtomTest, template_special_pairs_kept)
{
    if (!Info::has_package("MOLECULE")) GTEST_SKIP() << "MOLECULE not installed";
    template_system("coul/dsf 0.2 6.0", "0.0 0.0 0.0");
    HIDE_OUTPUT([&] {
        command("pair_coeff * *");
        command("compute s all reduce/sphere/atom sum v_id cutoff 3.0");
    });
    auto out = CAPTURE_OUTPUT([&] {
        command("run 0 post no");
    });
    if (me() == 0) EXPECT_THAT(out, Not(HasSubstr(TMPLTEXT))) << out;
    auto s = snapshot();
    check("s", 0, s, reference(s, 3.0, val_id));
}

TEST_F(ComputeReduceSphereAtomTest, template_warning_follows_pair_style)
{
    if (!Info::has_package("MOLECULE")) GTEST_SKIP() << "MOLECULE not installed";
    template_system("coul/dsf 0.2 6.0", "0.0 0.0 0.0");
    HIDE_OUTPUT([&] {
        command("pair_coeff * *");
        command("compute s all reduce/sphere/atom sum v_id cutoff 3.0");
    });
    auto out = CAPTURE_OUTPUT([&] {
        command("run 0 post no");
    });
    if (me() == 0) EXPECT_THAT(out, Not(HasSubstr(TMPLTEXT))) << out;
    out = CAPTURE_OUTPUT([&] {
        command("pair_style lj/cut 6.0");
        command("pair_coeff * * 0.1 3.0");
        command("run 0 post no");
    });
    if (me() == 0) EXPECT_THAT(out, HasSubstr(TMPLTEXT));
}

TEST_F(ComputeReduceSphereAtomTest, template_no_zero_weights)
{
    if (!Info::has_package("MOLECULE")) GTEST_SKIP() << "MOLECULE not installed";
    template_system("lj/cut 6.0", "0.5 0.5 0.5");
    HIDE_OUTPUT([&] {
        command("pair_coeff * * 0.1 3.0");
        command("compute s all reduce/sphere/atom sum v_id cutoff 3.0");
    });
    auto out = CAPTURE_OUTPUT([&] {
        command("run 0 post no");
    });
    if (me() == 0) EXPECT_THAT(out, Not(HasSubstr(TMPLTEXT))) << out;
    auto s = snapshot();
    check("s", 0, s, reference(s, 3.0, val_id));
}

// ----------------------------------------------------------------------
// periodic images and the warning for a cutoff > half the box width
// ----------------------------------------------------------------------

TEST_F(ComputeReduceSphereAtomTest, half_box_exactly)
{
    // box length 8.0 and cutoff 4.0 are exact: no warning, no double counting
    HIDE_OUTPUT([&] {
        command("units lj");
        command("atom_style atomic");
        command("region box block 0 8 0 8 0 8 units box");
        command("create_box 1 box");
        command("lattice sc 1.0");
        command("create_atoms 1 box");
        command("mass 1 1.0");
        command("displace_atoms all random 0.1 0.1 0.1 4321 units box");
        command("pair_style lj/cut 1.0");
        command("pair_coeff * * 1.0 1.0");
        command("comm_modify cutoff 4.5");
        command("variable id atom id");
        command("compute s all reduce/sphere/atom sum v_id cutoff 4.0");
    });
    auto out = CAPTURE_OUTPUT([&] {
        command("run 0 post no");
    });
    auto s = snapshot();
    ASSERT_DOUBLE_EQ(s.a[0], 8.0);
    check("s", 0, s, reference(s, 4.0, val_id));
    if (me() == 0) EXPECT_EQ(count_warnings(out), 0) << out;
}

TEST_F(ComputeReduceSphereAtomTest, half_box_warning_once)
{
    lj_system();
    HIDE_OUTPUT([&] {
        command("comm_modify cutoff 4.9");
        command("compute s all reduce/sphere/atom sum v_id cutoff 4.5");
    });
    auto out = CAPTURE_OUTPUT([&] {
        command("run 0 post no");
    });
    // images of the same atom inside the sphere are each counted
    auto s = snapshot();
    check("s", 0, s, reference(s, 4.5, val_id));
    if (me() == 0) {
        EXPECT_EQ(count_warnings(out), 1) << out;
        EXPECT_THAT(out, HasSubstr("in x on step 0"));
    }
    out = CAPTURE_OUTPUT([&] {
        command("run 0 post no");
        command("run 0 post no");
    });
    evaluate("s");
    if (me() == 0) EXPECT_EQ(count_warnings(out), 0) << "warning was repeated: " << out;
}

TEST_F(ComputeReduceSphereAtomTest, half_box_warning_shrinking_box)
{
    lj_system();    // box length 8.4: half 4.2 > cutoff 4.1 at the start
    HIDE_OUTPUT([&] {
        command("velocity all create 1.0 87287 loop geom");
        command("fix nve all nve");
        command("fix shrink all deform 1 x scale 0.9 remap x");
        command("comm_modify cutoff 4.5");
        command("compute s all reduce/sphere/atom sum v_id cutoff 4.1");
        command("compute total all reduce sum c_s");
        command("thermo_style custom step lx c_total");
        command("thermo 1");
    });
    auto out = CAPTURE_OUTPUT([&] {
        command("run 50 post no");
    });
    // lx/2 = 4.2 * (1 - 0.1 * step / 50) drops below 4.1 at step 12
    if (me() == 0) {
        EXPECT_EQ(count_warnings(out), 1) << out;
        EXPECT_THAT(out, HasSubstr("in x on step 12"));
    }
    out = CAPTURE_OUTPUT([&] {
        command("run 10 post no");
    });
    if (me() == 0) EXPECT_EQ(count_warnings(out), 0) << "warning was repeated: " << out;
}

TEST_F(ComputeReduceSphereAtomTest, triclinic_box)
{
    // a tilted box: the face-to-face width in x is smaller than the edge
    HIDE_OUTPUT([&] {
        command("units lj");
        command("atom_style atomic");
        command("lattice fcc 0.8442");
        command("region box prism 0 5 0 5 0 5 2.5 0 0");
        command("create_box 1 box");
        command("create_atoms 1 box");
        command("mass 1 1.0");
        command("displace_atoms all random 0.1 0.1 0.1 4321 units box");
        command("pair_style lj/cut 2.5");
        command("pair_coeff * * 1.0 1.0");
        command("comm_modify cutoff 4.6");
        command("variable id atom id");
        command("run 0 post no");
    });
    auto s = snapshot();
    // widths between opposite faces from the edge vectors
    auto cross = [](const double *u, const double *v, double *w) {
        w[0] = u[1] * v[2] - u[2] * v[1];
        w[1] = u[2] * v[0] - u[0] * v[2];
        w[2] = u[0] * v[1] - u[1] * v[0];
    };
    double bc[3];
    cross(s.b, s.c, bc);
    const double vol   = s.a[0] * bc[0] + s.a[1] * bc[1] + s.a[2] * bc[2];
    const double halfx = 0.5 * vol / std::sqrt(bc[0] * bc[0] + bc[1] * bc[1] + bc[2] * bc[2]);
    const double halfedge = 0.5 * s.a[0];
    ASSERT_LT(halfx + 0.2, halfedge);

    const double below = halfx - 0.1, above = halfx + 0.1;
    HIDE_OUTPUT([&] {
        command(fmt::format("compute below all reduce/sphere/atom sum v_id cutoff {:.10f}", below));
    });
    auto out = CAPTURE_OUTPUT([&] {
        command("run 0 post no");
    });
    check("below", 0, s, reference(s, below, val_id));
    if (me() == 0) EXPECT_EQ(count_warnings(out), 0) << out;

    HIDE_OUTPUT([&] {
        command(fmt::format("compute above all reduce/sphere/atom sum v_id cutoff {:.10f}", above));
    });
    out = CAPTURE_OUTPUT([&] {
        command("run 0 post no");
    });
    check("above", 0, s, reference(s, above, val_id));
    if (me() == 0) {
        EXPECT_EQ(count_warnings(out), 1) << out;
        EXPECT_THAT(out, HasSubstr("in x on step"));
    }
}

TEST_F(ComputeReduceSphereAtomTest, two_dimensions)
{
    // z is never limited in 2d, even for a thin box
    HIDE_OUTPUT([&] {
        command("units lj");
        command("dimension 2");
        command("atom_style atomic");
        command("lattice sq 0.8");
        command("region box block 0 10 0 10 -0.5 0.5");
        command("create_box 1 box");
        command("create_atoms 1 box");
        command("mass 1 1.0");
        command("displace_atoms all random 0.1 0.1 0.0 4321 units box");
        command("pair_style lj/cut 2.5");
        command("pair_coeff * * 1.0 1.0");
        command("comm_modify cutoff 5.5");
        command("variable id atom id");
        command("compute s all reduce/sphere/atom sum v_id cutoff 5.0");
    });
    auto out = CAPTURE_OUTPUT([&] {
        command("run 0 post no");
    });
    auto s = snapshot();
    check("s", 0, s, reference(s, 5.0, val_id));
    if (me() == 0) EXPECT_EQ(count_warnings(out), 0) << out;
}

TEST_F(ComputeReduceSphereAtomTest, non_periodic_dimension)
{
    // the box is thin in z, which is not periodic: no images, no warning
    HIDE_OUTPUT([&] {
        command("units lj");
        command("atom_style atomic");
        command("boundary p p f");
        command("lattice fcc 0.8442");
        command("region box block 0 6 0 6 0 2");
        command("create_box 1 box");
        command("create_atoms 1 box");
        command("mass 1 1.0");
        command("displace_atoms all random 0.1 0.1 0.0 4321 units box");
        command("pair_style lj/cut 2.5");
        command("pair_coeff * * 1.0 1.0");
        command("comm_modify cutoff 3.5");
        command("variable id atom id");
        command("compute s all reduce/sphere/atom sum v_id cutoff 3.0");
    });
    auto out = CAPTURE_OUTPUT([&] {
        command("run 0 post no");
    });
    auto s = snapshot();
    check("s", 0, s, reference(s, 3.0, val_id));
    if (me() == 0) EXPECT_EQ(count_warnings(out), 0) << out;
}

// ----------------------------------------------------------------------
// errors
// ----------------------------------------------------------------------

TEST_F(ComputeReduceSphereAtomTest, argument_errors)
{
    lj_system();
    EXPECT_ERROR("Illegal compute reduce/sphere/atom command: missing argument",
                 command("compute r all reduce/sphere/atom sum"););
    EXPECT_ERROR("the sphere radius is set with the optional 'cutoff' keyword",
                 command("compute r all reduce/sphere/atom 3.0 sum v_id"););
    EXPECT_ERROR("Unknown compute reduce/sphere/atom mode max",
                 command("compute r all reduce/sphere/atom max v_id"););
    EXPECT_ERROR("requires at least one input",
                 command("compute r all reduce/sphere/atom sum cutoff 2.0"););
    EXPECT_ERROR("cutoff must be > 0.0",
                 command("compute r all reduce/sphere/atom sum v_id cutoff 0.0"););
    EXPECT_ERROR("cutoff must be > 0.0",
                 command("compute r all reduce/sphere/atom sum v_id cutoff -1.0"););
    EXPECT_ERROR("Illegal compute reduce/sphere/atom cutoff command: missing argument",
                 command("compute r all reduce/sphere/atom sum v_id cutoff"););
    EXPECT_ERROR("Illegal compute reduce/sphere/atom self command: missing argument",
                 command("compute r all reduce/sphere/atom sum v_id self"););
    EXPECT_ERROR("Expected boolean parameter",
                 command("compute r all reduce/sphere/atom sum v_id self maybe"););
    EXPECT_ERROR("Illegal compute reduce/sphere/atom group command: missing argument",
                 command("compute r all reduce/sphere/atom sum v_id group"););
    EXPECT_ERROR("Compute reduce/sphere/atom group nosuch does not exist",
                 command("compute r all reduce/sphere/atom sum v_id group nosuch"););
    EXPECT_ERROR("Unknown compute reduce/sphere/atom keyword: bogus",
                 command("compute r all reduce/sphere/atom sum v_id self yes bogus 1"););
}

TEST_F(ComputeReduceSphereAtomTest, input_errors)
{
    lj_system();
    HIDE_OUTPUT([&] {
        command("compute pid all property/atom id");
        command("compute p all property/atom id type");
        command("compute t all temp");
        command("fix nve all nve");
        command("fix store1 all store/state 0 v_id");
        command("fix store2 all store/state 0 v_id v_id");
        command("variable eq equal 1.0");
        command("fix prop all property/atom i_iv d_dv i2_ia 2 d2_da 2");
    });
    const std::string cmd = "compute r all reduce/sphere/atom sum ";
    // attributes are not accepted directly
    EXPECT_ERROR("Invalid compute reduce/sphere/atom input: vx", command(cmd + "vx"););
    EXPECT_ERROR("Invalid compute reduce/sphere/atom input: bogus", command(cmd + "bogus"););
    EXPECT_ERROR("Invalid compute reduce/sphere/atom input: c_p[1][2]", command(cmd + "c_p[1][2]"););
    // computes
    EXPECT_ERROR("Compute ID nosuch for compute reduce/sphere/atom does not exist",
                 command(cmd + "c_nosuch"););
    // a compute referring to itself: inputs are looked up while the compute
    // is constructed, before it is registered, so its own ID is not found
    EXPECT_ERROR("Compute ID r for compute reduce/sphere/atom does not exist",
                 command(cmd + "c_r"););
    EXPECT_ERROR("compute t does not calculate per-atom values", command(cmd + "c_t"););
    EXPECT_ERROR("compute p does not calculate a per-atom vector", command(cmd + "c_p"););
    EXPECT_ERROR("compute pid does not calculate a per-atom array", command(cmd + "c_pid[1]"););
    EXPECT_ERROR("compute p array is accessed out-of-range", command(cmd + "c_p[3]"););
    // fixes
    EXPECT_ERROR("Fix ID nosuch for compute reduce/sphere/atom does not exist",
                 command(cmd + "f_nosuch"););
    EXPECT_ERROR("fix nve does not calculate per-atom values", command(cmd + "f_nve"););
    EXPECT_ERROR("fix store2 does not calculate a per-atom vector", command(cmd + "f_store2"););
    EXPECT_ERROR("fix store1 does not calculate a per-atom array", command(cmd + "f_store1[1]"););
    EXPECT_ERROR("fix store2 array is accessed out-of-range", command(cmd + "f_store2[3]"););
    // variables
    EXPECT_ERROR("Variable name nosuch for compute reduce/sphere/atom does not exist",
                 command(cmd + "v_nosuch"););
    EXPECT_ERROR("variable eq is not an atom-style variable", command(cmd + "v_eq"););
    EXPECT_ERROR("does not support indexed variables", command(cmd + "v_id[1]"););
    // custom per-atom properties
    EXPECT_ERROR("Custom per-atom property nosuch for compute reduce/sphere/atom does not exist",
                 command(cmd + "d_nosuch"););
    EXPECT_ERROR("custom property iv has wrong data type", command(cmd + "d_iv"););
    EXPECT_ERROR("custom property dv has wrong data type", command(cmd + "i_dv"););
    EXPECT_ERROR("custom property ia is an array", command(cmd + "i_ia"););
    EXPECT_ERROR("custom property da is an array", command(cmd + "d_da"););
    EXPECT_ERROR("custom property iv is not an array", command(cmd + "i2_iv[1]"););
    EXPECT_ERROR("custom property dv is not an array", command(cmd + "d2_dv[1]"););
    EXPECT_ERROR("custom property ia column is out-of-range", command(cmd + "i2_ia[3]"););
    EXPECT_ERROR("custom property da column is out-of-range", command(cmd + "d2_da[3]"););
}

TEST_F(ComputeReduceSphereAtomTest, error_no_pair_style_no_cutoff)
{
    HIDE_OUTPUT([&] {
        command("units lj");
        command("atom_style atomic");
        command("lattice fcc 0.8442");
        command("region box block 0 4 0 4 0 4");
        command("create_box 1 box");
        command("create_atoms 1 box");
        command("mass 1 1.0");
        command("variable id atom id");
        command("compute s all reduce/sphere/atom sum v_id");
    });
    EXPECT_ERROR("requires the cutoff keyword or a pair style", command("run 0 post no"););
}

TEST_F(ComputeReduceSphereAtomTest, error_ghost_cutoff)
{
    // 3.5 + skin 0.3 = 3.8 > pair cutoff + skin 2.8
    lj_system();
    HIDE_OUTPUT([&] {
        command("comm_modify cutoff 0.0");
        command("compute s all reduce/sphere/atom sum v_id cutoff 3.5");
    });
    EXPECT_ERROR("use comm_modify cutoff 3.8 or larger", command("run 0 post no"););
}

TEST_F(ComputeReduceSphereAtomTest, error_neighbor_multi)
{
    lj_system();
    HIDE_OUTPUT([&] {
        command("neighbor 0.3 multi");
        command("compute s all reduce/sphere/atom sum v_id");
    });
    EXPECT_ERROR("requires neighbor style 'bin' or 'nsq'", command("run 0 post no"););
}

TEST_F(ComputeReduceSphereAtomTest, error_fix_incompatible_time)
{
    lj_system();
    HIDE_OUTPUT([&] {
        command("fix nve all nve");
        // per-atom values of fix ave/atom are valid only every 10 steps
        command("fix avg all ave/atom 1 10 10 v_id");
        command("compute s all reduce/sphere/atom sum f_avg");
        command("run 1 post no");
    });
    EXPECT_ERROR("Fix avg used in compute reduce/sphere/atom not computed at compatible time",
                 evaluate("s"););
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
            if (arg == "-v") {
                verbose = true;
            }
        }
    }

    if ((argc > 1) && (strcmp(argv[1], "-v") == 0)) verbose = true;

    // print the test results only once with multiple MPI ranks

    auto &listeners       = ::testing::UnitTest::GetInstance()->listeners();
    auto default_listener = listeners.Release(listeners.default_result_printer());
    listeners.Append(new MPIPrinter(default_listener));

    int rv = RUN_ALL_TESTS();

    lammps_kokkos_finalize();

    MPI_Finalize();
    return rv;
}
