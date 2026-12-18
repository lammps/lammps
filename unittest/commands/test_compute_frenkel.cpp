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
#include "domain.h"
#include "info.h"
#include "fmt/format.h"
#include "input.h"
#include "lammps.h"
#include "library.h"
#include "utils.h"
#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <mpi.h>
#include <vector>

// whether to print verbose output (i.e. not capturing LAMMPS screen output).
bool verbose = false;

namespace LAMMPS_NS {

// a bcc crystal of 6x6x6 unit cells that exactly matches the reference lattice,
// so a defect free crystal must be reported as free of defects

class ComputeFrenkelTest : public LAMMPSTest {
protected:
    void SetUp() override
    {
        testbinary = "ComputeFrenkelTest";
        LAMMPSTest::SetUp();
        if (!Info::has_package("EXTRA-COMPUTE")) GTEST_SKIP();
        BEGIN_HIDE_OUTPUT();
        command("units metal");
        command("atom_style atomic");
        command("atom_modify map array");
        command("boundary p p p");
        command("lattice bcc 2.8553");
        command("region box block 0 6 0 6 0 6");
        command("create_box 1 box");
        command("create_atoms 1 box");
        command("mass 1 55.845");
        command("pair_style zero 5.0");
        command("pair_coeff * *");
        END_HIDE_OUTPUT();
    }

    // remove the single atom sitting at the given position in lattice units
    void remove_site(const std::string &pos, const std::string &id)
    {
        command(fmt::format("region {} sphere {} 0.2 units lattice", id, pos));
        command(fmt::format("delete_atoms region {} compress no", id));
    }

    void setup_compute(const std::string &args)
    {
        BEGIN_HIDE_OUTPUT();
        command("compute fr all frenkel " + args);
        command("run 0 post no");
        END_HIDE_OUTPUT();
    }

    double *get_vector()
    {
        return (double *)lammps_extract_compute(lmp, "fr", LMP_STYLE_GLOBAL, LMP_TYPE_VECTOR);
    }

    double **get_array()
    {
        return (double **)lammps_extract_compute(lmp, "fr", LMP_STYLE_GLOBAL, LMP_TYPE_ARRAY);
    }

    // check that a command stops with the given error.  The TEST_FAILURE macro
    // matches the message in the captured screen output, which only MPI rank 0
    // prints, so the message is matched in the exception instead, which all
    // ranks receive.  The check must also not return early on a mismatch, since
    // the ranks would then diverge in the collective calls that follow.
    void expect_error(const std::string &errmsg, const std::function<void()> &f)
    {
#if defined(LAMMPS_SKIP_DEATH_TESTS)
        (void)errmsg;
        (void)f;
#else
        std::string mesg;
        BEGIN_HIDE_OUTPUT();
        try {
            f();
        } catch (LAMMPSException &e) {
            mesg = e.what();
        }
        END_HIDE_OUTPUT();
        EXPECT_THAT(mesg, ContainsRegex(errmsg));
#endif
    }
};

TEST_F(ComputeFrenkelTest, defect_free_crystal)
{
    setup_compute("");
    auto *vec = get_vector();
    ASSERT_NE(vec, nullptr);
    EXPECT_DOUBLE_EQ(vec[0], 0.0);
    EXPECT_DOUBLE_EQ(vec[1], 0.0);
    EXPECT_DOUBLE_EQ(vec[2], 0.0);
}

TEST_F(ComputeFrenkelTest, frenkel_pair)
{
    BEGIN_HIDE_OUTPUT();
    remove_site("3.0 3.0 3.0", "hole");
    // a second atom close to an occupied site makes that site an interstitial
    command("create_atoms 1 single 1.5 1.5 1.6 units lattice");
    END_HIDE_OUTPUT();
    setup_compute("");
    auto *vec = get_vector();
    EXPECT_DOUBLE_EQ(vec[0], 1.0);    // one vacancy
    EXPECT_DOUBLE_EQ(vec[1], 1.0);    // one interstitial
    EXPECT_DOUBLE_EQ(vec[2], 0.0);    // no site with more than two atoms
}

TEST_F(ComputeFrenkelTest, irregular_site)
{
    BEGIN_HIDE_OUTPUT();
    command("create_atoms 1 single 1.5 1.5 1.6 units lattice");
    command("create_atoms 1 single 1.5 1.6 1.5 units lattice");
    END_HIDE_OUTPUT();
    setup_compute("");
    auto *vec = get_vector();
    EXPECT_DOUBLE_EQ(vec[0], 0.0);
    EXPECT_DOUBLE_EQ(vec[1], 1.0);    // three atoms on one site are one interstitial
    EXPECT_DOUBLE_EQ(vec[2], 1.0);    // and one irregular site
}

// three pairs of vacancies, at first (0.866a), second (1.0a) and third
// (1.414a) neighbor distance.  The default drvac connects the first two pairs
// but not the third, so there must be two clusters of size 2 and two of size 1.

class ComputeFrenkelClusterTest : public ComputeFrenkelTest {
protected:
    void SetUp() override
    {
        ComputeFrenkelTest::SetUp();
        if (IsSkipped()) return;
        BEGIN_HIDE_OUTPUT();
        remove_site("1.0 1.0 1.0", "a1");
        remove_site("1.5 1.5 1.5", "a2");
        remove_site("3.0 1.0 1.0", "b1");
        remove_site("4.0 1.0 1.0", "b2");
        remove_site("1.0 4.0 1.0", "c1");
        remove_site("2.0 5.0 1.0", "c2");
        END_HIDE_OUTPUT();
    }
};

TEST_F(ComputeFrenkelClusterTest, default_connection_distance)
{
    setup_compute("");
    auto *vec = get_vector();
    auto **arr = get_array();
    ASSERT_NE(arr, nullptr);
    EXPECT_DOUBLE_EQ(vec[0], 6.0);       // six vacancies
    EXPECT_DOUBLE_EQ(arr[0][0], 2.0);    // the third neighbor pair stays apart
    EXPECT_DOUBLE_EQ(arr[0][1], 2.0);    // first and second neighbor pairs merge
}

TEST_F(ComputeFrenkelClusterTest, larger_connection_distance)
{
    // 1.7 nearest neighbor distances also reaches the third neighbor shell of a
    // bcc lattice, which is at 1.633 nearest neighbor distances
    setup_compute("drvac 1.7");
    auto *vec = get_vector();
    auto **arr = get_array();
    EXPECT_DOUBLE_EQ(vec[0], 6.0);
    EXPECT_DOUBLE_EQ(arr[0][0], 0.0);
    EXPECT_DOUBLE_EQ(arr[0][1], 3.0);    // now all three pairs are clusters
}

TEST_F(ComputeFrenkelTest, compute_group)
{
    // atoms outside the group of the compute do not count as occupants, so
    // excluding a single atom from the group leaves its site empty
    BEGIN_HIDE_OUTPUT();
    command("group one id 1");
    command("group rest subtract all one");
    command("compute fr rest frenkel");
    command("run 0 post no");
    END_HIDE_OUTPUT();
    auto *vec = get_vector();
    EXPECT_DOUBLE_EQ(vec[0], 1.0);
    EXPECT_DOUBLE_EQ(vec[1], 0.0);
}

TEST_F(ComputeFrenkelTest, region_restriction)
{
    BEGIN_HIDE_OUTPUT();
    command("region inner block 1 5 1 5 1 5 units lattice");
    END_HIDE_OUTPUT();
    setup_compute("drvac 1.6 drint 1.9 region inner rescale no site_file none");
    auto *vec = get_vector();
    EXPECT_DOUBLE_EQ(vec[0], 0.0);
    EXPECT_DOUBLE_EQ(vec[1], 0.0);
}

TEST_F(ComputeFrenkelTest, unsupported_settings)
{
    expect_error(".*ERROR: Unknown compute frenkel keyword: bogus.*", [&] {
        command("compute fr all frenkel bogus 1.0");
    });
    expect_error(".*ERROR: Illegal compute frenkel drvac command: missing argument.*", [&] {
        command("compute fr all frenkel drvac");
    });
    expect_error(".*ERROR: Compute frenkel drvac value must be > 0.0.*", [&] {
        command("compute fr all frenkel drvac -1.0");
    });
    expect_error(".*ERROR: Compute frenkel drint value must be > 0.0.*", [&] {
        command("compute fr all frenkel drint 0.0");
    });
    expect_error(".*ERROR: Region nosuchregion for compute frenkel.*", [&] {
        command("compute fr all frenkel region nosuchregion");
    });
    expect_error(".*ERROR: Compute frenkel site file .* is not readable.*", [&] {
        command("compute fr all frenkel site_file no_such_file.txt");
    });

    // the settings are keywords of the compute command, not of compute_modify
    BEGIN_HIDE_OUTPUT();
    command("compute fr all frenkel");
    END_HIDE_OUTPUT();
    expect_error(".*ERROR: Compute fr frenkel does not support compute_modify drvac.*", [&] {
        command("compute_modify fr drvac 1.2");
    });
}

TEST_F(ComputeFrenkelTest, bad_site_file)
{
    // only MPI rank 0 reads the site file, so it alone writes it; the file name
    // includes the number of ranks, since ctest may run the serial and the MPI
    // test at the same time in the same directory.  A read error on rank 0 must
    // stop all ranks with an error.
    int me, nprocs;
    MPI_Comm_rank(lmp->world, &me);
    MPI_Comm_size(lmp->world, &nprocs);
    const std::string name = fmt::format("frenkel_bad_sites_np{}.txt", nprocs);
    if (me == 0) {
        FILE *fp = fopen(name.c_str(), "w");
        EXPECT_NE(fp, nullptr);
        if (fp) {
            fputs("# x y z\n0.0 0.0 0.0\n1.0 one 1.0\n", fp);
            fclose(fp);
        }
    }
    BEGIN_HIDE_OUTPUT();
    command("compute fr all frenkel site_file " + name);
    END_HIDE_OUTPUT();
    expect_error(".*ERROR: Cannot read compute frenkel site file " + name + ".*",
                 [&] { command("run 0 post no"); });
    if (me == 0) remove(name.c_str());
}

// The atoms of a crystal that matches the reference lattice are displaced a
// little and some of them a lot, so that many sites end up empty or multiply
// occupied.  The counts of the compute must agree with assigning every atom to
// its nearest site by brute force, using the initial atom positions as sites.
// This must hold for lattices whose primitive vectors are not orthonormal (hcp,
// simple hexagonal) and whose sites have differently oriented surroundings (hcp,
// diamond), and on any number of MPI ranks (the test is also run on 4 ranks).

class ComputeFrenkelExactTest : public LAMMPSTest {
protected:
    void SetUp() override
    {
        testbinary = "ComputeFrenkelExactTest";
        LAMMPSTest::SetUp();
        if (!Info::has_package("EXTRA-COMPUTE")) GTEST_SKIP();
    }

    // create a crystal in region "xtal", store its atom positions as reference
    // sites in fix "sites", and displace the atoms
    void create_crystal(const std::string &boundary, const std::string &lattice,
                        const std::string &box, const std::string &xtal, bool large)
    {
        BEGIN_HIDE_OUTPUT();
        command("units lj");
        command("atom_modify map array");
        command("boundary " + boundary);
        command("lattice " + lattice);
        command("region box " + box);
        command("region xtal " + xtal);
        command("create_box 1 box");
        // a prism region can miss lattice points on its tilted faces, so fill
        // the whole box without a region when the crystal is the whole box
        if (xtal == box)
            command("create_atoms 1 box");
        else
            command("create_atoms 1 region xtal");
        command("mass 1 1.0");
        command("pair_style zero 2.5");
        command("pair_coeff * *");
        command("fix sites all store/state 0 x y z");
        command("displace_atoms all random 0.08 0.08 0.08 8123 units lattice");
        if (large) {
            command("variable far atom (x*1.37+y*2.11+z*0.73)%3<0.5");
            command("group far variable far");
            command("displace_atoms far random 0.6 0.6 0.6 4711 units lattice");
        }
        END_HIDE_OUTPUT();
    }

    // assign every atom to its nearest site by brute force and return the
    // number of sites with no atom, with two or more, and with more than two.
    // the sites are stretched from box "lo0" with lengths "prd0" to the current box.
    std::vector<double> exact_counts(const double *lo0, const double *prd0)
    {
        auto *atom   = lmp->atom;
        auto *domain = lmp->domain;
        auto **sites =
            (double **)lammps_extract_fix(lmp, "sites", LMP_STYLE_ATOM, LMP_TYPE_ARRAY, 0, 0);

        // collect the sites and atom positions of all MPI ranks
        std::vector<double> mine;
        for (int i = 0; i < atom->nlocal; ++i) {
            for (int k = 0; k < 3; ++k)
                mine.push_back((sites[i][k] - lo0[k]) * domain->prd[k] / prd0[k] +
                               domain->boxlo[k]);
            for (int k = 0; k < 3; ++k)
                mine.push_back(atom->x[i][k]);
        }
        int nprocs, nmine = (int)mine.size();
        MPI_Comm_size(lmp->world, &nprocs);
        std::vector<int> counts(nprocs), displs(nprocs, 0);
        MPI_Allgather(&nmine, 1, MPI_INT, counts.data(), 1, MPI_INT, lmp->world);
        for (int p = 1; p < nprocs; ++p)
            displs[p] = displs[p - 1] + counts[p - 1];
        std::vector<double> all(displs[nprocs - 1] + counts[nprocs - 1]);
        MPI_Allgatherv(mine.data(), nmine, MPI_DOUBLE, all.data(), counts.data(), displs.data(),
                       MPI_DOUBLE, lmp->world);

        const int n = (int)all.size() / 6;
        std::vector<int> occupants(n, 0);
        for (int i = 0; i < n; ++i) {
            int closest      = -1;
            double rsq_min   = 1.0e300;
            const double *xi = &all[6 * i + 3];
            for (int j = 0; j < n; ++j) {
                double d[3];
                for (int k = 0; k < 3; ++k)
                    d[k] = xi[k] - all[6 * j + k];
                domain->minimum_image(FLERR, d[0], d[1], d[2]);
                const double rsq = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
                if (rsq < rsq_min) {
                    rsq_min = rsq;
                    closest = j;
                }
            }
            ++occupants[closest];
        }
        std::vector<double> result(3, 0.0);
        for (int j = 0; j < n; ++j) {
            if (occupants[j] == 0) result[0] += 1.0;
            if (occupants[j] > 1) result[1] += 1.0;
            if (occupants[j] > 2) result[2] += 1.0;
        }
        return result;
    }

    // compare the vacancies, interstitials, and irregular sites with brute force
    void check_counts(const std::string &args, bool expect_defects, const double *lo0 = nullptr,
                      const double *prd0 = nullptr)
    {
        if (!lo0) lo0 = lmp->domain->boxlo;
        if (!prd0) prd0 = lmp->domain->prd;
        auto *vec   = (double *)lammps_extract_compute(lmp, "fr", LMP_STYLE_GLOBAL, LMP_TYPE_VECTOR);
        auto exact = exact_counts(lo0, prd0);
        ASSERT_NE(vec, nullptr);
        if (expect_defects) {
            EXPECT_GT(exact[0], 0.0) << args;
            EXPECT_GT(exact[1], 0.0) << args;
        }
        EXPECT_DOUBLE_EQ(vec[0], exact[0]) << args;
        EXPECT_DOUBLE_EQ(vec[1], exact[1]) << args;
        EXPECT_DOUBLE_EQ(vec[2], exact[2]) << args;
    }

    void run_compute(const std::string &args)
    {
        BEGIN_HIDE_OUTPUT();
        command("compute fr all frenkel " + args);
        command("run 0 post no");
        END_HIDE_OUTPUT();
    }

    // cluster sizes from the local arrays of all MPI ranks, sorted
    std::vector<int> local_cluster_sizes()
    {
        auto *nrows = (int *)lammps_extract_compute(lmp, "fr", LMP_STYLE_LOCAL, LMP_SIZE_ROWS);
        auto **local =
            (double **)lammps_extract_compute(lmp, "fr", LMP_STYLE_LOCAL, LMP_TYPE_ARRAY);
        std::vector<int> mine;
        if (nrows)
            for (int i = 0; i < *nrows; ++i)
                mine.push_back((int)local[i][1]);
        int nprocs, nmine = (int)mine.size();
        MPI_Comm_size(lmp->world, &nprocs);
        std::vector<int> counts(nprocs), displs(nprocs, 0);
        MPI_Allgather(&nmine, 1, MPI_INT, counts.data(), 1, MPI_INT, lmp->world);
        for (int p = 1; p < nprocs; ++p)
            displs[p] = displs[p - 1] + counts[p - 1];
        std::vector<int> sizes(displs[nprocs - 1] + counts[nprocs - 1]);
        MPI_Allgatherv(mine.data(), nmine, MPI_INT, sizes.data(), counts.data(), displs.data(),
                       MPI_INT, lmp->world);
        std::sort(sizes.begin(), sizes.end());
        return sizes;
    }

    // compare the global array of the compute with the histogram of the given
    // cluster sizes (vacancy clusters are negative, larger clusters than the
    // array has columns are counted in the last column)
    void check_array(const std::vector<int> &sizes)
    {
        std::vector<double> histogram(40, 0.0);
        for (int size : sizes)
            if (size < 0)
                histogram[std::min(-size, 20) - 1] += 1.0;
            else if (size > 0)
                histogram[20 + std::min(size, 20) - 1] += 1.0;
        auto **array =
            (double **)lammps_extract_compute(lmp, "fr", LMP_STYLE_GLOBAL, LMP_TYPE_ARRAY);
        ASSERT_NE(array, nullptr);
        for (int i = 0; i < 20; ++i) {
            EXPECT_DOUBLE_EQ(array[0][i], histogram[i]) << "vacancy clusters of size " << i + 1;
            EXPECT_DOUBLE_EQ(array[1][i], histogram[20 + i])
                << "interstitial clusters of size " << i + 1;
        }
    }

    // every cluster must be in the local array of exactly one MPI rank, so the
    // local arrays of all ranks must have the same clusters as the global array
    void check_local_clusters() { check_array(local_cluster_sizes()); }

    // compare the clusters in the global and local arrays with the expected sizes
    void check_clusters(std::vector<int> expected)
    {
        check_array(expected);
        std::sort(expected.begin(), expected.end());
        EXPECT_EQ(local_cluster_sizes(), expected);
    }
};

TEST_F(ComputeFrenkelExactTest, hcp)
{
    create_crystal("p p p", "hcp 0.8442", "block 0 6 0 4 0 4", "block 0 6 0 4 0 4", true);
    run_compute("");
    check_counts("hcp", true);
    check_local_clusters();
}

TEST_F(ComputeFrenkelExactTest, diamond)
{
    create_crystal("p p p", "diamond 0.8442", "block 0 4 0 4 0 4", "block 0 4 0 4 0 4", true);
    run_compute("");
    check_counts("diamond", true);
    check_local_clusters();
}

TEST_F(ComputeFrenkelExactTest, simple_hexagonal)
{
    create_crystal("p p p",
                   "custom 0.8442 a1 1 0 0 a2 0 1.7320508075688772 0 a3 0 0 1 "
                   "basis 0 0 0 basis 0.5 0.5 0",
                   "block 0 6 0 4 0 6", "block 0 6 0 4 0 6", true);
    run_compute("");
    check_counts("simple hexagonal", true);
    check_local_clusters();
}

TEST_F(ComputeFrenkelExactTest, diamond_surface)
{
    // a crystal surrounded by empty space; only small displacements so no
    // atom leaves the crystal, which must therefore be free of defects
    create_crystal("f f f", "diamond 0.8442", "block -1 5 -1 5 -1 5", "block 0 4 0 4 0 4", false);
    run_compute("region xtal");
    check_counts("diamond surface", false);
    check_local_clusters();
    auto *vec = (double *)lammps_extract_compute(lmp, "fr", LMP_STYLE_GLOBAL, LMP_TYPE_VECTOR);
    EXPECT_DOUBLE_EQ(vec[0], 0.0);
    EXPECT_DOUBLE_EQ(vec[1], 0.0);
}

TEST_F(ComputeFrenkelExactTest, hcp_rescale)
{
    // stretch the box during a run with "rescale yes"; the box changes on
    // step 5 only, so the ghost atoms are up to date on the last step
    create_crystal("p p p", "hcp 0.8442", "block 0 6 0 4 0 4", "block 0 6 0 4 0 4", true);
    const double lo0[3]  = {lmp->domain->boxlo[0], lmp->domain->boxlo[1], lmp->domain->boxlo[2]};
    const double prd0[3] = {lmp->domain->prd[0], lmp->domain->prd[1], lmp->domain->prd[2]};
    BEGIN_HIDE_OUTPUT();
    command("compute fr all frenkel rescale yes");
    command("fix stretch all deform 5 x scale 1.05 z scale 0.98 remap x");
    command("thermo_style custom step c_fr[1]");
    command("run 7 post no");
    END_HIDE_OUTPUT();
    check_counts("hcp rescale", true, lo0, prd0);
    check_local_clusters();
}

TEST_F(ComputeFrenkelExactTest, fcc_triclinic)
{
    // the tilt factors are whole lattice spacings, so the box matches the lattice
    create_crystal("p p p", "fcc 0.8442", "prism 0 6 0 6 0 6 2 1 1", "prism 0 6 0 6 0 6 2 1 1",
                   true);
    run_compute("");
    check_counts("fcc triclinic", true);
    check_local_clusters();
}

TEST_F(ComputeFrenkelExactTest, rhombohedral)
{
    // primitive cell of an fcc lattice in a box of 8x8x8 primitive cells
    create_crystal("p p p",
                   "custom 0.8442 a1 1 0 0 a2 0.5 0.8660254037844386 0 "
                   "a3 0.5 0.28867513459481287 0.816496580927726 basis 0 0 0",
                   "prism 0 4 0 6 0 8 2 2 2", "prism 0 4 0 6 0 8 2 2 2", true);
    run_compute("");
    check_counts("rhombohedral", true);
    check_local_clusters();
}

TEST_F(ComputeFrenkelExactTest, clusters_periodic)
{
    // vacancy clusters around a corner and across a face of the periodic box,
    // and three isolated interstitials next to its faces
    BEGIN_HIDE_OUTPUT();
    command("units lj");
    command("atom_modify map array");
    command("lattice fcc 0.8442");
    command("region box block 0 12 0 12 0 12");
    command("create_box 1 box");
    command("create_atoms 1 box");
    command("mass 1 1.0");
    command("pair_style zero 2.5");
    command("pair_coeff * *");
    std::string corners;
    for (int i = 0; i < 8; ++i) {
        command(fmt::format("region c{} sphere {} {} {} 1.05 units lattice", i, 12 * (i & 1),
                            12 * ((i >> 1) & 1), 12 * ((i >> 2) & 1)));
        corners += fmt::format(" c{}", i);
    }
    command("region f0 sphere 6 0 6 0.8 units lattice");
    command("region f1 sphere 6 12 6 0.8 units lattice");
    command("region vac union 10" + corners + " f0 f1");
    command("delete_atoms region vac");
    command("create_atoms 1 single 0.31 6 5.73 units lattice remap yes");
    command("create_atoms 1 single 6.52 -0.23 1.56 units lattice remap yes");
    command("create_atoms 1 single 6 6 12.29 units lattice remap yes");
    command("displace_atoms all random 0.05 0.05 0.05 8123 units lattice");
    END_HIDE_OUTPUT();
    run_compute("");
    auto *vec = (double *)lammps_extract_compute(lmp, "fr", LMP_STYLE_GLOBAL, LMP_TYPE_VECTOR);
    ASSERT_NE(vec, nullptr);
    EXPECT_DOUBLE_EQ(vec[0], 32.0);
    EXPECT_DOUBLE_EQ(vec[1], 3.0);
    EXPECT_DOUBLE_EQ(vec[2], 0.0);
    check_clusters({-19, -13, 1, 1, 1});
}

TEST_F(ComputeFrenkelExactTest, ties)
{
    // interstitials exactly on the faces of the Wigner-Seitz cells: at octahedral
    // (6 equally close sites) and tetrahedral (4 sites) positions and halfway
    // between nearest neighbors (2 sites), next to the subdomain boundaries.
    // each is assigned to the equally close site that comes first in the order
    // of x, then y, then z coordinates, which puts two of them on the same site.
    // all positions are whole numbers, which single precision represents exactly:
    // KOKKOS in mixed or single precision keeps the positions as float on the
    // device, and a tie needs the atom on the face within a relative 1.0e-8.
    BEGIN_HIDE_OUTPUT();
    command("units metal");
    command("atom_modify map array");
    command("lattice fcc 4.0");
    command("region box block 0 8 0 8 0 8");
    command("create_box 1 box");
    command("create_atoms 1 box");
    command("mass 1 1.0");
    command("pair_style zero 6.0");
    command("pair_coeff * *");
    for (const auto *pos : {"4 4 4.5", "0 0 0.5", "0 4.5 4", "3.75 3.75 3.75", "0.25 7.75 0.25",
                            "3.75 3.75 4", "4 0.25 7.75", "1.5 6.5 2.5"})
        command(fmt::format("create_atoms 1 single {} units lattice remap yes", pos));
    END_HIDE_OUTPUT();
    run_compute("");
    auto *vec = (double *)lammps_extract_compute(lmp, "fr", LMP_STYLE_GLOBAL, LMP_TYPE_VECTOR);
    ASSERT_NE(vec, nullptr);
    EXPECT_DOUBLE_EQ(vec[0], 0.0);
    EXPECT_DOUBLE_EQ(vec[1], 7.0);
    EXPECT_DOUBLE_EQ(vec[2], 1.0);
    check_clusters({1, 1, 1, 2, 2});
}

TEST_F(ComputeFrenkelExactTest, site_file)
{
    // the reference sites read from a file: the initial atom positions, which
    // the brute force counts also use.  MPI rank 0 reads the file and broadcasts
    // the sites in chunks of 1024; the 2048 sites fill two chunks exactly, so a
    // third, empty one ends the file.  Only rank 0 writes it, and the name
    // includes the number of ranks, since ctest may run the serial and the MPI
    // test at the same time in the same directory.
    create_crystal("p p p", "fcc 0.8442", "block 0 8 0 8 0 8", "block 0 8 0 8 0 8", true);
    auto *atom = lmp->atom;
    auto **sites =
        (double **)lammps_extract_fix(lmp, "sites", LMP_STYLE_ATOM, LMP_TYPE_ARRAY, 0, 0);
    std::vector<double> mine;
    for (int i = 0; i < atom->nlocal; ++i)
        for (int k = 0; k < 3; ++k)
            mine.push_back(sites[i][k]);
    int me, nprocs, nmine = (int)mine.size();
    MPI_Comm_rank(lmp->world, &me);
    MPI_Comm_size(lmp->world, &nprocs);
    std::vector<int> counts(nprocs), displs(nprocs, 0);
    MPI_Allgather(&nmine, 1, MPI_INT, counts.data(), 1, MPI_INT, lmp->world);
    for (int p = 1; p < nprocs; ++p)
        displs[p] = displs[p - 1] + counts[p - 1];
    std::vector<double> all(displs[nprocs - 1] + counts[nprocs - 1]);
    MPI_Allgatherv(mine.data(), nmine, MPI_DOUBLE, all.data(), counts.data(), displs.data(),
                   MPI_DOUBLE, lmp->world);
    ASSERT_EQ((int)all.size(), 3 * 2048);

    // with a comment line, a blank line, and a comment after a site
    const std::string name = fmt::format("frenkel_sites_np{}.txt", nprocs);
    if (me == 0) {
        FILE *fp = fopen(name.c_str(), "w");
        EXPECT_NE(fp, nullptr);
        if (fp) {
            fputs("# initial atom positions\n\n", fp);
            for (std::size_t i = 0; i < all.size(); i += 3)
                utils::print(fp, "{:.17g} {:.17g} {:.17g}{}\n", all[i], all[i + 1], all[i + 2],
                             (i == 3) ? "  # second site" : "");
            fclose(fp);
        }
    }
    run_compute("site_file " + name);
    if (me == 0) remove(name.c_str());
    check_counts("fcc site file", true);
    check_local_clusters();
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

    int rv = RUN_ALL_TESTS();

    // finalize the KOKKOS package explicitly: otherwise Kokkos is torn down by
    // static destructors at program exit, leading to segfaults in some cases
    // same workaround as the force-style and FFT3d test drivers

    lammps_kokkos_finalize();

    MPI_Finalize();
    return rv;
}
