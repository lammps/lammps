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
#include "../testing/utils.h"
#include "atom.h"
#include "domain.h"
#include "error.h"
#include "library.h"
#include "update.h"
#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

using namespace LAMMPS_NS;

using testing::StrEq;
using testing::StartsWith;
using testing::EndsWith;

using utils::read_lines_from_file;
using utils::sfgets;
using utils::sfread;
using utils::split_words;

// whether to print verbose output (i.e. not capturing LAMMPS screen output).
bool verbose = false;

class FileOperationsTest : public LAMMPSTest {
protected:
    void SetUp() override
    {
        testbinary = "FileOperationsTest";
        LAMMPSTest::SetUp();
        ASSERT_NE(lmp, nullptr);

        std::ofstream out("safe_file_read_test.txt", std::ios_base::out | std::ios_base::binary);
        ASSERT_TRUE(out.good());
        out << "one line\ntwo_lines\n\nno newline";
        out.close();

        out.open("file_with_long_lines_test.txt", std::ios_base::out | std::ios_base::binary);
        ASSERT_TRUE(out.good());
        out << "zero ##########################################################"
               "##################################################################"
               "##################################################################"
               "############################################################\n";
        out << "one line\ntwo_lines\n\n";
        for (int i = 0; i < 100; ++i)
            out << "one two ";
        out << "\nthree\nfour five #";
        for (int i = 0; i < 1000; ++i)
            out << '#';
        out.close();
    }

    void TearDown() override
    {
        LAMMPSTest::TearDown();
        remove("safe_file_read_test.txt");
        remove("file_with_long_lines_test.txt");
    }
};

static constexpr int MAX_BUF_SIZE = 128;

TEST_F(FileOperationsTest, safe_fgets)
{
    char buf[MAX_BUF_SIZE];

    FILE *fp = fopen("safe_file_read_test.txt", "rb");
    ASSERT_NE(fp, nullptr);

    memset(buf, 0, MAX_BUF_SIZE);
    utils::sfgets(FLERR, buf, MAX_BUF_SIZE, fp, "safe_file_read_test.txt", lmp->error);
    ASSERT_THAT(buf, StrEq("one line\n"));

    memset(buf, 0, MAX_BUF_SIZE);
    utils::sfgets(FLERR, buf, MAX_BUF_SIZE, fp, "safe_file_read_test.txt", lmp->error);
    ASSERT_THAT(buf, StrEq("two_lines\n"));

    memset(buf, 0, MAX_BUF_SIZE);
    utils::sfgets(FLERR, buf, MAX_BUF_SIZE, fp, "safe_file_read_test.txt", lmp->error);
    ASSERT_THAT(buf, StrEq("\n"));

    memset(buf, 0, MAX_BUF_SIZE);
    utils::sfgets(FLERR, buf, 4, fp, "safe_file_read_test.txt", lmp->error);
    ASSERT_THAT(buf, StrEq("no "));

    memset(buf, 0, MAX_BUF_SIZE);
    utils::sfgets(FLERR, buf, MAX_BUF_SIZE, fp, "safe_file_read_test.txt", lmp->error);
    ASSERT_THAT(buf, StrEq("newline"));

    memset(buf, 0, MAX_BUF_SIZE);
    TEST_FAILURE(
        ".*ERROR on proc 0: Unexpected end of file while "
        "reading file 'safe_file_read_test.txt'.*",
        utils::sfgets(FLERR, buf, MAX_BUF_SIZE, fp, "safe_file_read_test.txt", lmp->error););
    fclose(fp);
}

TEST_F(FileOperationsTest, fgets_trunc)
{
    char buf[MAX_BUF_SIZE];
    char *ptr;

    FILE *fp = fopen("safe_file_read_test.txt", "rb");
    ASSERT_NE(fp, nullptr);

    // read line shorter than buffer
    memset(buf, 0, MAX_BUF_SIZE);
    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_THAT(buf, StrEq("one line\n"));
    ASSERT_NE(ptr, nullptr);

    // read line of exactly the buffer length
    memset(buf, 0, MAX_BUF_SIZE);
    ptr = utils::fgets_trunc(buf, sizeof("two_lines\n"), fp);
    ASSERT_THAT(buf, StrEq("two_lines\n"));
    ASSERT_NE(ptr, nullptr);

    memset(buf, 0, MAX_BUF_SIZE);
    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_THAT(buf, StrEq("\n"));
    ASSERT_NE(ptr, nullptr);

    memset(buf, 0, MAX_BUF_SIZE);
    ptr = utils::fgets_trunc(buf, 4, fp);
    ASSERT_THAT(buf, StrEq("no\n"));
    ASSERT_NE(ptr, nullptr);

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_EQ(ptr, nullptr);
    fclose(fp);

    fp = fopen("file_with_long_lines_test.txt", "r");
    ASSERT_NE(fp, nullptr);

    memset(buf, 0, MAX_BUF_SIZE);
    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_NE(ptr, nullptr);
    ASSERT_THAT(buf, StrEq("zero ##########################################################"
                           "###############################################################\n"));

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_THAT(buf, StrEq("one line\n"));
    ASSERT_NE(ptr, nullptr);

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_THAT(buf, StrEq("two_lines\n"));
    ASSERT_NE(ptr, nullptr);

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_THAT(buf, StrEq("\n"));
    ASSERT_NE(ptr, nullptr);

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_NE(ptr, nullptr);
    ASSERT_THAT(buf, StrEq("one two one two one two one two one two one two one two one two "
                           "one two one two one two one two one two one two one two one tw\n"));

    fclose(fp);
}

TEST_F(FileOperationsTest, fgets_trunc_boundary)
{
    char buf[MAX_BUF_SIZE];
    const char *fname = "fgets_trunc_boundary_test.txt";

    // Create lines whose truncated tails hit exact multiples of MAXDUMMY - 1 (255 bytes),
    // plus adjacent lengths (254 and 256) and a truncated line without a trailing newline at EOF.
    {
        std::ofstream out(fname, std::ios_base::out | std::ios_base::binary);
        ASSERT_TRUE(out.good());
        // (MAX_BUF_SIZE - 1) + 254 chars + '\n' -> remainder is 255 bytes (1 * 255)
        out << std::string(MAX_BUF_SIZE - 1 + 254, 'a') << '\n';
        out << "after_single_dummy\n";
        // (MAX_BUF_SIZE - 1) + 255 + 254 chars + '\n' -> remainder is 510 bytes (2 * 255)
        out << std::string(MAX_BUF_SIZE - 1 + 255 + 254, 'b') << '\n';
        out << "after_double_dummy\n";
        // Adjacent remainder lengths: 254 and 256 bytes
        out << std::string(MAX_BUF_SIZE - 1 + 253, 'c') << '\n';
        out << "after_254\n";
        out << std::string(MAX_BUF_SIZE - 1 + 255, 'd') << '\n';
        out << "after_256\n";
        // Truncated line at EOF without trailing newline and remainder of 255 bytes
        out << std::string(MAX_BUF_SIZE - 1 + 255, 'e');
        out.close();
    }

    FILE *fp = fopen(fname, "rb");
    ASSERT_NE(fp, nullptr);

    char *ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_NE(ptr, nullptr);
    EXPECT_THAT(buf, StrEq(std::string(MAX_BUF_SIZE - 2, 'a') + '\n'));

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_NE(ptr, nullptr);
    EXPECT_THAT(buf, StrEq("after_single_dummy\n"));

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_NE(ptr, nullptr);
    EXPECT_THAT(buf, StrEq(std::string(MAX_BUF_SIZE - 2, 'b') + '\n'));

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_NE(ptr, nullptr);
    EXPECT_THAT(buf, StrEq("after_double_dummy\n"));

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_NE(ptr, nullptr);
    EXPECT_THAT(buf, StrEq(std::string(MAX_BUF_SIZE - 2, 'c') + '\n'));

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_NE(ptr, nullptr);
    EXPECT_THAT(buf, StrEq("after_254\n"));

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_NE(ptr, nullptr);
    EXPECT_THAT(buf, StrEq(std::string(MAX_BUF_SIZE - 2, 'd') + '\n'));

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_NE(ptr, nullptr);
    EXPECT_THAT(buf, StrEq("after_256\n"));

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_NE(ptr, nullptr);
    EXPECT_THAT(buf, StrEq(std::string(MAX_BUF_SIZE - 2, 'e') + '\n'));

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    EXPECT_EQ(ptr, nullptr);

    fclose(fp);
    remove(fname);
}

TEST_F(FileOperationsTest, fgets_trunc_edge_cases)
{
    char buf[MAX_BUF_SIZE];
    const char *fname = "fgets_trunc_edge_test.txt";

    {
        std::ofstream out(fname, std::ios_base::out | std::ios_base::binary);
        ASSERT_TRUE(out.good());
        out.put('\0');
        out << "hidden\nafter_nul\n";
        out.close();
    }

    FILE *fp = fopen(fname, "rb");
    ASSERT_NE(fp, nullptr);

    // Invalid or too-small buffers must not underflow buf
    EXPECT_EQ(utils::fgets_trunc(nullptr, MAX_BUF_SIZE, fp), nullptr);
    EXPECT_EQ(utils::fgets_trunc(buf, MAX_BUF_SIZE, nullptr), nullptr);
    EXPECT_EQ(utils::fgets_trunc(buf, 0, fp), nullptr);
    EXPECT_EQ(utils::fgets_trunc(buf, 1, fp), nullptr);

    // A line starting with a NUL byte must not read buf[-1]
    memset(buf, 'x', MAX_BUF_SIZE);
    char *ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_NE(ptr, nullptr);
    EXPECT_THAT(buf, StrEq("\n"));

    ptr = utils::fgets_trunc(buf, MAX_BUF_SIZE, fp);
    ASSERT_NE(ptr, nullptr);
    EXPECT_THAT(buf, StrEq("after_nul\n"));

    // Minimum valid buffer size (2 bytes: '\n' + '\0')
    rewind(fp);
    ptr = utils::fgets_trunc(buf, 2, fp);
    ASSERT_NE(ptr, nullptr);
    EXPECT_THAT(buf, StrEq("\n"));

    fclose(fp);
    remove(fname);
}

TEST_F(FileOperationsTest, read_data_long_line_boundary)
{
    const char *fname = "read_data_long_line_test.data";
    // ReadData uses MAXLINE = 256, so a 510-byte line (255 + 254 chars + '\n') hits the
    // exact 255-byte remainder boundary of utils::fgets_trunc().
    {
        std::ofstream out(fname, std::ios_base::out | std::ios_base::binary);
        ASSERT_TRUE(out.good());
        out << "LAMMPS data file " << std::string(255 + 254 - 17, '#') << '\n';
        out << "2 atoms\n";
        out << "1 atom types\n\n";
        out << "0.0 10.0 xlo xhi\n";
        out << "0.0 10.0 ylo yhi\n";
        out << "0.0 10.0 zlo zhi\n\n";
        out << "Masses\n\n";
        out << "1 1.0\n\n";
        out << "Atoms\n\n";
        std::string atom1 = "1 1 1.0 1.0 1.0 # ";
        out << atom1 << std::string(255 + 254 - atom1.size(), '#') << '\n';
        out << "2 1 2.0 2.0 2.0\n";
        out.close();
    }

    BEGIN_HIDE_OUTPUT();
    command("read_data read_data_long_line_test.data");
    END_HIDE_OUTPUT();

    ASSERT_EQ(lmp->atom->natoms, 2);
    ASSERT_EQ(lmp->atom->nlocal, 2);
    EXPECT_DOUBLE_EQ(lmp->atom->x[0][0], 1.0);
    EXPECT_DOUBLE_EQ(lmp->atom->x[1][0], 2.0);

    remove(fname);
}

TEST_F(FileOperationsTest, safe_fread)
{
    char buf[MAX_BUF_SIZE];

    FILE *fp = fopen("safe_file_read_test.txt", "rb");
    ASSERT_NE(fp, nullptr);

    memset(buf, 0, MAX_BUF_SIZE);
    utils::sfread(FLERR, buf, 1, 9, fp, "safe_file_read_test.txt", lmp->error);
    ASSERT_THAT(buf, StrEq("one line\n"));

    memset(buf, 0, MAX_BUF_SIZE);
    utils::sfread(FLERR, buf, 1, 10, fp, "safe_file_read_test.txt", nullptr);
    ASSERT_THAT(buf, StrEq("two_lines\n"));

    TEST_FAILURE(".*ERROR on proc 0: Unexpected end of file while "
                 "reading file 'safe_file_read_test.txt'.*",
                 utils::sfread(FLERR, buf, 1, 100, fp, "safe_file_read_test.txt", lmp->error););

    // short read but no error triggered due to passing a NULL pointer
    memset(buf, 0, MAX_BUF_SIZE);
    clearerr(fp);
    rewind(fp);
    utils::sfread(FLERR, buf, 1, 100, fp, "safe_file_read_test.txt", nullptr);
    ASSERT_THAT(buf, StrEq("one line\ntwo_lines\n\nno newline"));
    fclose(fp);
}

TEST_F(FileOperationsTest, read_lines_from_file)
{
    char *buf      = new char[MAX_BUF_SIZE];
    FILE *fp       = nullptr;
    MPI_Comm world = MPI_COMM_WORLD;
    int me, rv;
    memset(buf, 0, MAX_BUF_SIZE);
    MPI_Comm_rank(world, &me);

    rv = utils::read_lines_from_file(nullptr, 1, MAX_BUF_SIZE, buf, me, world);
    ASSERT_EQ(rv, 1);

    if (me == 0) {
        fp = fopen("safe_file_read_test.txt", "r");
        ASSERT_NE(fp, nullptr);
    } else
        ASSERT_EQ(fp, nullptr);

    rv = utils::read_lines_from_file(fp, 2, MAX_BUF_SIZE / 2, buf, me, world);
    ASSERT_EQ(rv, 0);
    ASSERT_THAT(buf, StrEq("one line\ntwo_lines\n"));

    rv = utils::read_lines_from_file(fp, 2, MAX_BUF_SIZE / 2, buf, me, world);
    ASSERT_EQ(rv, 0);
    ASSERT_THAT(buf, StrEq("\nno newline\n"));

    rv = utils::read_lines_from_file(fp, 2, MAX_BUF_SIZE / 2, buf, me, world);
    ASSERT_EQ(rv, 1);
    delete[] buf;
    if (me == 0) fclose(fp);
}

TEST_F(FileOperationsTest, logmesg)
{
    char buf[128];
    BEGIN_HIDE_OUTPUT();
    command("echo none");
    END_HIDE_OUTPUT();
    BEGIN_CAPTURE_OUTPUT();
    utils::logmesg(lmp, "one\n");
    command("log test_logmesg.log");
    utils::logmesg(lmp, "two\n");
    utils::logmesg(lmp, "three={}\n", 3);
    utils::logmesg(lmp, "four {} {}\n", 4);
    utils::logmesg(lmp, "five\n", 5);
    utils::logmesg(lmp, "six {}\n");
    command("log none");
    std::string out = END_CAPTURE_OUTPUT();
    memset(buf, 0, 128);
    FILE *fp = fopen("test_logmesg.log", "r");
    fread(buf, 1, 128, fp);
    fclose(fp);

    ASSERT_THAT(out,StartsWith("one\ntwo\nthree=3\n"));
    ASSERT_THAT(out,EndsWith("\nfive\nsix {}\n"));
    ASSERT_THAT(buf,StartsWith("two\nthree=3\n"));
    ASSERT_THAT(buf,EndsWith("\nfive\nsix {}\n"));
    remove("test_logmesg.log");
}

TEST_F(FileOperationsTest, error_warn)
{
    char buf[64];
    BEGIN_HIDE_OUTPUT();
    command("echo none");
    command("log test_warn.log");
    END_HIDE_OUTPUT();
    BEGIN_CAPTURE_OUTPUT();
    lmp->error->warning("testme.cpp", 100, "warn me");
    command("log none");
    std::string out = END_CAPTURE_OUTPUT();
    memset(buf, 0, 64);
    FILE *fp = fopen("test_warn.log", "r");
    fread(buf, 1, 64, fp);
    fclose(fp);
    auto msg = StrEq("WARNING: warn me (testme.cpp:100)\n");
    ASSERT_THAT(out, msg);
    ASSERT_THAT(buf, msg);
    remove("test_warn.log");
}

TEST_F(FileOperationsTest, error_all_one)
{
    BEGIN_HIDE_OUTPUT();
    command("echo none");
    command("log none");
    END_HIDE_OUTPUT();
    TEST_FAILURE(".*ERROR: exit \\(testme.cpp:10\\).*", lmp->error->all("testme.cpp", 10, "exit"););
    TEST_FAILURE(".*ERROR: exit too \\(testme.cpp:10\\).*",
                 lmp->error->all("testme.cpp", 10, "exit {}", "too"););
    // NOTE: we can only make a very generic check for an error, since the actual error
    // message depends on whether we use fmt::format() or std::format() and which compiler we use
    TEST_FAILURE(".*ERROR:.*\\(testme.cpp:10\\).*",
                 lmp->error->all("testme.cpp", 10, "exit {} {}", "too"););
    TEST_FAILURE(".*ERROR on proc 0: exit \\(testme.cpp:10\\).*",
                 lmp->error->one("testme.cpp", 10, "exit"););
    TEST_FAILURE(".*ERROR on proc 0: exit too \\(testme.cpp:10\\).*",
                 lmp->error->one("testme.cpp", 10, "exit {}", "too"););
    TEST_FAILURE(".*ERROR on proc 0:.*\\(testme.cpp:10\\).*",
                 lmp->error->one("testme.cpp", 10, "exit {} {}", "too"););
}

TEST_F(FileOperationsTest, write_restart)
{
    ASSERT_EQ(lmp->restart_ver, -1);
    BEGIN_HIDE_OUTPUT();
    command("echo none");
    END_HIDE_OUTPUT();
    TEST_FAILURE(".*ERROR: Write_restart command before simulation box is defined.*",
                 command("write_restart test.restart"););

    BEGIN_HIDE_OUTPUT();
    command("region box block -2 2 -2 2 -2 2");
    command("create_box 1 box");
    command("create_atoms 1 single 0.0 0.0 0.0");
    command("mass 1 1.0");
    command("reset_timestep 333");
    command("comm_modify cutoff 0.2");
    command("write_restart noinit.restart noinit");
    command("run 0 post no");
    command("write_restart test.restart");
    command("write_restart step*.restart");
    command("write_restart multi-%.restart");
    command("write_restart multi2-%.restart fileper 2");
    command("write_restart multi3-%.restart nfile 1");
    END_HIDE_OUTPUT();

    ASSERT_FILE_EXISTS("noinit.restart");
    ASSERT_FILE_EXISTS("test.restart");
    ASSERT_FILE_EXISTS("step333.restart");
    ASSERT_FILE_EXISTS("multi-base.restart");
    ASSERT_FILE_EXISTS("multi-0.restart");
    ASSERT_FILE_EXISTS("multi2-base.restart");
    ASSERT_FILE_EXISTS("multi2-0.restart");
    ASSERT_FILE_EXISTS("multi3-base.restart");
    ASSERT_FILE_EXISTS("multi3-0.restart");
    TEST_FAILURE(".*ERROR: Illegal write_restart command.*", command("write_restart"););
    TEST_FAILURE(".*ERROR: Unknown write_restart keyword: xxxx.*",
                 command("write_restart test.restart xxxx"););
    TEST_FAILURE(".*ERROR on proc 0: Cannot open restart file some_crazy_dir/test.restart:"
                 " No such file or directory.*",
                 command("write_restart some_crazy_dir/test.restart"););
    BEGIN_HIDE_OUTPUT();
    command("clear");
    END_HIDE_OUTPUT();
    ASSERT_EQ(lmp->restart_ver, -1);
    ASSERT_EQ(lmp->atom->natoms, 0);
    ASSERT_EQ(lmp->update->ntimestep, 0);
    ASSERT_EQ(lmp->domain->triclinic, 0);

    TEST_FAILURE(
        ".*ERROR on proc 0: Cannot open restart file noexist.restart: No such file or directory.*",
        command("read_restart noexist.restart"););
    TEST_FAILURE(".*ERROR on proc 0: Found no restart file matching pattern.*",
                 command("read_restart nomatch*.restart"););

    // files that must not match the wildcard pattern "step*.restart"
    for (const auto *decoy : {"step999.restart.bak", "oldstep777.restart", "step555xrestart"}) {
        std::ofstream out(decoy);
        out << "not a restart file\n";
    }

    BEGIN_HIDE_OUTPUT();
    command("read_restart step*.restart");
    command("change_box all triclinic");
    command("write_restart triclinic.restart");
    END_HIDE_OUTPUT();
    // increment restart version if it differs by 1,
    //  i.e. it was written by a development version
    if (lmp->num_ver - lmp->restart_ver == 1) lmp->restart_ver++;
    ASSERT_EQ(lmp->restart_ver, lmp->num_ver);
    ASSERT_EQ(lmp->atom->natoms, 1);
    ASSERT_EQ(lmp->update->ntimestep, 333);
    ASSERT_EQ(lmp->domain->triclinic, 1);
    BEGIN_HIDE_OUTPUT();
    command("clear");
    END_HIDE_OUTPUT();
    ASSERT_EQ(lmp->restart_ver, -1);
    ASSERT_EQ(lmp->atom->natoms, 0);
    ASSERT_EQ(lmp->update->ntimestep, 0);
    ASSERT_EQ(lmp->domain->triclinic, 0);
    BEGIN_HIDE_OUTPUT();
    command("read_restart triclinic.restart");
    END_HIDE_OUTPUT();
    // increment restart version if it differs by 1,
    //  i.e. it was written by a development version
    if (lmp->num_ver - lmp->restart_ver == 1) lmp->restart_ver++;
    ASSERT_EQ(lmp->restart_ver, lmp->num_ver);
    ASSERT_EQ(lmp->atom->natoms, 1);
    ASSERT_EQ(lmp->update->ntimestep, 333);
    ASSERT_EQ(lmp->domain->triclinic, 1);

    // clean up
    delete_file("noinit.restart");
    delete_file("test.restart");
    delete_file("step333.restart");
    delete_file("step999.restart.bak");
    delete_file("oldstep777.restart");
    delete_file("step555xrestart");
    delete_file("multi-base.restart");
    delete_file("multi-0.restart");
    delete_file("multi2-base.restart");
    delete_file("multi2-0.restart");
    delete_file("multi3-base.restart");
    delete_file("multi3-0.restart");
    delete_file("triclinic.restart");
}

TEST_F(FileOperationsTest, corrupted_restart)
{
    BEGIN_HIDE_OUTPUT();
    command("echo none");
    command("region box block -2 2 -2 2 -2 2");
    command("create_box 1 box");
    command("create_atoms 1 single 0.0 0.0 0.0");
    command("mass 1 1.0");
    command("run 0 post no");
    command("write_restart good.restart");
    command("clear");
    END_HIDE_OUTPUT();

    std::ifstream in("good.restart", std::ios::binary);
    std::vector<char> image((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    ASSERT_GT(image.size(), 0);

    // corrupt the stored length of the group name "all": the length int
    // precedes the string. must trigger a clean error, not a crash.

    const char pattern[] = {4, 0, 0, 0, 'a', 'l', 'l', '\0'};
    auto pos = std::search(image.begin(), image.end(), pattern, pattern + sizeof(pattern));
    if (pos != image.end()) {
        auto patched  = image;
        const int bad = -1;
        memcpy(&patched[pos - image.begin()], &bad, sizeof(int));
        std::ofstream out("corrupt.restart", std::ios::binary);
        out.write(patched.data(), patched.size());
        out.close();
        TEST_FAILURE(".*ERROR: Invalid group name length in restart file.*",
                     command("read_restart corrupt.restart"););
        BEGIN_HIDE_OUTPUT();
        command("clear");
        END_HIDE_OUTPUT();
        delete_file("corrupt.restart");
    }

    // truncated restart files must give a clean error, not a crash

    for (auto fraction : {0.25, 0.5, 0.9}) {
        std::ofstream out("truncated.restart", std::ios::binary);
        out.write(image.data(), (std::streamsize)(image.size() * fraction));
        out.close();
        TEST_FAILURE(".*ERROR.*", command("read_restart truncated.restart"););
        BEGIN_HIDE_OUTPUT();
        command("clear");
        END_HIDE_OUTPUT();
    }
    delete_file("truncated.restart");
    delete_file("good.restart");
}

TEST_F(FileOperationsTest, write_data)
{
    BEGIN_HIDE_OUTPUT();
    command("echo none");
    END_HIDE_OUTPUT();
    TEST_FAILURE(".*ERROR: Write_data command before simulation box is defined.*",
                 command("write_data test.data"););

    BEGIN_HIDE_OUTPUT();
    command("region box block -2 2 -2 2 -2 2");
    command("create_box 2 box");
    command("create_atoms 1 single 0.5 0.0 0.0");
    command("pair_style zero 1.0");
    command("pair_coeff * *");
    command("mass * 1.0");
    command("reset_timestep 333");
    command("write_data noinit.data noinit");
    command("write_data nocoeff.data nocoeff");
    command("run 0 post no");
    command("write_data test.data");
    command("write_data step*.data pair ij");
    command("fix q all property/atom q");
    command("set type 1 charge -0.5");
    command("write_data charge.data");
    command("write_data nofix.data nofix");
    END_HIDE_OUTPUT();

    ASSERT_FILE_EXISTS("noinit.data");
    ASSERT_EQ(count_lines("noinit.data"), 26);
    ASSERT_FILE_EXISTS("test.data");
    ASSERT_EQ(count_lines("test.data"), 26);
    ASSERT_FILE_EXISTS("step333.data");
    ASSERT_EQ(count_lines("step333.data"), 27);
    ASSERT_FILE_EXISTS("nocoeff.data");
    ASSERT_EQ(count_lines("nocoeff.data"), 21);
    ASSERT_FILE_EXISTS("nofix.data");
    ASSERT_EQ(count_lines("nofix.data"), 26);
    ASSERT_FILE_EXISTS("charge.data");
    ASSERT_EQ(count_lines("charge.data"), 30);

    TEST_FAILURE(".*ERROR: Illegal write_data command: missing argument.*", command("write_data"););
    TEST_FAILURE(".*ERROR: Unknown write_data keyword: xxxx.*",
                 command("write_data test.data xxxx"););
    TEST_FAILURE(".*ERROR: Illegal write_data pair command: missing argument.*",
                 command("write_data test.data pair"););
    TEST_FAILURE(".*ERROR: Unknown write_data pair option: xx.*",
                 command("write_data test.data pair xx"););
    TEST_FAILURE(".*ERROR: Illegal write_data types command: missing argument.*",
                 command("write_data test.data types"););
    TEST_FAILURE(".*ERROR: Unknown write_data types option: xx.*",
                 command("write_data test.data types xx"););
    TEST_FAILURE(".*ERROR on proc 0: Cannot open data file some_crazy_dir/test.data:"
                 " No such file or directory.*",
                 command("write_data some_crazy_dir/test.data"););

    BEGIN_HIDE_OUTPUT();
    command("clear");
    END_HIDE_OUTPUT();
    ASSERT_EQ(lmp->domain->box_exist, 0);
    ASSERT_EQ(lmp->atom->natoms, 0);
    ASSERT_EQ(lmp->update->ntimestep, 0);
    ASSERT_EQ(lmp->domain->triclinic, 0);

    TEST_FAILURE(".*ERROR on proc 0: Cannot open file noexist.data: No such file or directory.*",
                 command("read_data noexist.data"););
    TEST_FAILURE(".*ERROR: Unknown read_data keyword xxx.*",
                 command("read_data noexist.data xxx"););

    BEGIN_HIDE_OUTPUT();
    command("pair_style zero 1.0");
    command("read_data step333.data");
    command("change_box all triclinic");
    command("write_data triclinic.data");
    END_HIDE_OUTPUT();
    ASSERT_EQ(lmp->atom->natoms, 1);
    ASSERT_EQ(lmp->update->ntimestep, 0);
    ASSERT_EQ(lmp->domain->triclinic, 1);
    BEGIN_HIDE_OUTPUT();
    command("clear");
    END_HIDE_OUTPUT();
    ASSERT_EQ(lmp->atom->natoms, 0);
    ASSERT_EQ(lmp->domain->triclinic, 0);
    BEGIN_HIDE_OUTPUT();
    command("pair_style zero 1.0");
    command("read_data triclinic.data");
    END_HIDE_OUTPUT();
    ASSERT_EQ(lmp->atom->natoms, 1);
    ASSERT_EQ(lmp->domain->triclinic, 1);

    // clean up
    delete_file("charge.data");
    delete_file("nocoeff.data");
    delete_file("noinit.data");
    delete_file("nofix.data");
    delete_file("test.data");
    delete_file("step333.data");
    delete_file("triclinic.data");
}

#define GETIDX(i) lmp->atom->map(i)
TEST_F(FileOperationsTest, read_data_fix)
{
    ASSERT_EQ(lmp->restart_ver, -1);
    BEGIN_HIDE_OUTPUT();
    command("echo none");
    command("atom_modify map array");
    command("fix MoleculeIDs all property/atom mol");
    command("region box block -2 2 -2 2 -2 2");
    command("create_box 1 box");
    command("create_atoms 1 single 1.0 0.0 0.0");
    command("create_atoms 1 single 0.0 1.0 0.0");
    command("create_atoms 1 single 1.0 0.0 1.0");
    command("create_atoms 1 single 0.0 1.0 1.0");
    command("mass 1 1.0");
    command("set atom 1*2 mol 1");
    command("set atom 3*4 mol 2");
    command("write_data test_mol_id.data");
    lmp->atom->molecule[0] = 5;
    lmp->atom->molecule[1] = 6;
    lmp->atom->molecule[2] = 5;
    lmp->atom->molecule[3] = 6;
    lmp->atom->tag[0]      = 9;
    lmp->atom->tag[1]      = 6;
    lmp->atom->tag[2]      = 7;
    lmp->atom->tag[3]      = 8;
    lmp->atom->map_init(1);
    lmp->atom->map_set();
    command("write_data test_mol_id_merge.data");
    command("clear");
    END_HIDE_OUTPUT();
    TEST_FAILURE(".*ERROR: Cannot use read_data add before simulation box is defined.*",
                 command("read_data test_mol_id.data add append"););

    BEGIN_HIDE_OUTPUT();
    command("atom_modify map array");
    command("fix MoleculeIDs all property/atom mol");
    command("read_data test_mol_id.data fix MoleculeIDs NULL Molecules");
    command("read_data test_mol_id_merge.data add merge fix MoleculeIDs NULL Molecules");
    END_HIDE_OUTPUT();

    EXPECT_EQ(lmp->atom->natoms, 8);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(1)], 1);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(2)], 1);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(3)], 2);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(4)], 2);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(6)], 6);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(7)], 5);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(8)], 6);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(9)], 5);
    EXPECT_EQ(lmp->atom->tag[GETIDX(1)], 1);
    EXPECT_EQ(lmp->atom->tag[GETIDX(2)], 2);
    EXPECT_EQ(lmp->atom->tag[GETIDX(3)], 3);
    EXPECT_EQ(lmp->atom->tag[GETIDX(4)], 4);
    EXPECT_EQ(lmp->atom->tag[GETIDX(6)], 6);
    EXPECT_EQ(lmp->atom->tag[GETIDX(7)], 7);
    EXPECT_EQ(lmp->atom->tag[GETIDX(8)], 8);
    EXPECT_EQ(lmp->atom->tag[GETIDX(9)], 9);

    BEGIN_HIDE_OUTPUT();
    command("clear");
    command("atom_modify map array");
    command("fix MoleculeIDs all property/atom mol");
    command("read_data test_mol_id.data fix MoleculeIDs NULL Molecules");
    command("read_data test_mol_id.data add append fix MoleculeIDs NULL Molecules");
    END_HIDE_OUTPUT();
    EXPECT_EQ(lmp->atom->natoms, 8);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(1)], 1);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(2)], 1);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(3)], 2);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(4)], 2);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(5)], 1);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(6)], 1);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(7)], 2);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(8)], 2);
    EXPECT_EQ(lmp->atom->tag[GETIDX(1)], 1);
    EXPECT_EQ(lmp->atom->tag[GETIDX(2)], 2);
    EXPECT_EQ(lmp->atom->tag[GETIDX(3)], 3);
    EXPECT_EQ(lmp->atom->tag[GETIDX(4)], 4);
    EXPECT_EQ(lmp->atom->tag[GETIDX(5)], 5);
    EXPECT_EQ(lmp->atom->tag[GETIDX(6)], 6);
    EXPECT_EQ(lmp->atom->tag[GETIDX(7)], 7);
    EXPECT_EQ(lmp->atom->tag[GETIDX(8)], 8);

    BEGIN_HIDE_OUTPUT();
    command("clear");
    command("atom_modify map array");
    command("fix MoleculeIDs all property/atom mol");
    command("read_data test_mol_id.data fix MoleculeIDs NULL Molecules");
    command("read_data test_mol_id.data add 6 4 fix MoleculeIDs NULL Molecules");
    END_HIDE_OUTPUT();
    EXPECT_EQ(lmp->atom->natoms, 8);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(1)], 1);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(2)], 1);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(3)], 2);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(4)], 2);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(7)], 1);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(8)], 1);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(9)], 2);
    EXPECT_EQ(lmp->atom->molecule[GETIDX(10)], 2);
    EXPECT_EQ(lmp->atom->tag[GETIDX(1)], 1);
    EXPECT_EQ(lmp->atom->tag[GETIDX(2)], 2);
    EXPECT_EQ(lmp->atom->tag[GETIDX(3)], 3);
    EXPECT_EQ(lmp->atom->tag[GETIDX(4)], 4);
    EXPECT_EQ(lmp->atom->tag[GETIDX(7)], 7);
    EXPECT_EQ(lmp->atom->tag[GETIDX(8)], 8);
    EXPECT_EQ(lmp->atom->tag[GETIDX(9)], 9);
    EXPECT_EQ(lmp->atom->tag[GETIDX(10)], 10);

    // clean up
    delete_file("test_mol_id_merge.data");
    delete_file("test_mol_id.data");
}

// temporarily replace the PATH environment variable
class ReplacePath {
public:
    explicit ReplacePath(const std::string &newpath)
    {
        const char *ptr = getenv("PATH");
        had_path        = (ptr != nullptr);
        if (had_path) oldpath = ptr;
        platform::putenv("PATH=" + newpath);
    }
    ~ReplacePath()
    {
        if (had_path)
            platform::putenv("PATH=" + oldpath);
        else
            platform::unsetenv("PATH");
    }

private:
    std::string oldpath;
    bool had_path;
};

TEST_F(FileOperationsTest, missing_programs)
{
    BEGIN_HIDE_OUTPUT();
    command("region box block -2 2 -2 2 -2 2");
    command("create_box 1 box");
    command("create_atoms 1 single 0.5 0.0 0.0");
    command("mass * 1.0");
    command("variable gzip equal is_available(feature,gzip)");
    command("variable ffmpeg equal is_available(feature,ffmpeg)");
    END_HIDE_OUTPUT();

    // hide all external programs by only searching an empty folder
    const std::string emptydir = "missing_programs_test_dir";
    platform::mkdir(emptydir);
    {
        ReplacePath newpath(emptydir);
        EXPECT_EQ(get_variable_value("gzip"), 0.0);
        EXPECT_EQ(get_variable_value("ffmpeg"), 0.0);
        TEST_FAILURE(".*ERROR on proc 0: Cannot open data file test.data.gz: Program 'gzip' "
                     "required for '.gz' files was not found.*",
                     command("write_data test.data.gz"););
        // read_data checks first whether the file exists
        FILE *fp = fopen("test.data.gz", "w");
        ASSERT_NE(fp, nullptr);
        fputs("not a compressed file\n", fp);
        fclose(fp);
        TEST_FAILURE(".*ERROR on proc 0: Cannot open compressed file test.data.gz: Program 'gzip' "
                     "required for '.gz' files was not found.*",
                     command("read_data test.data.gz add append"););
        delete_file("test.data.gz");
        if (Info::has_package("GRAPHICS")) {
            TEST_FAILURE(".*ERROR: Dump movie requires the 'ffmpeg' program, but it was not found.*",
                         command("dump 1 all movie 1 test.mp4 type type"););
        }
    }
    platform::rmdir(emptydir);

    // with the original PATH compressed files must work if gzip can be found
    if (!platform::find_exe_path("gzip").empty()) {
        EXPECT_EQ(get_variable_value("gzip"), 1.0);
        BEGIN_HIDE_OUTPUT();
        command("write_data test.data.gz");
        command("clear");
        command("read_data test.data.gz");
        END_HIDE_OUTPUT();
        EXPECT_EQ(lmp->atom->natoms, 1);
        delete_file("test.data.gz");
    }
}

// names of files that are handed to external programs must be used as given.
// the marker file is created if a shell executes a part of a file name
TEST_F(FileOperationsTest, special_names)
{
    const std::string marker = "special_names_marker";
    const std::string name   = "special $(touch special_names_marker) & 'name' $HOME";
    platform::unlink(marker);

    BEGIN_HIDE_OUTPUT();
    command("region box block -2 2 -2 2 -2 2");
    command("create_box 1 box");
    command("create_atoms 1 single 0.5 0.0 0.0");
    command("mass * 1.0");
    END_HIDE_OUTPUT();

    if (!platform::find_exe_path("gzip").empty()) {
        platform::unlink(name + ".gz");
        BEGIN_HIDE_OUTPUT();
        command("write_data \"" + name + ".gz\"");
        END_HIDE_OUTPUT();
        EXPECT_TRUE(platform::file_is_readable(name + ".gz"));
        BEGIN_HIDE_OUTPUT();
        command("clear");
        command("read_data \"" + name + ".gz\"");
        END_HIDE_OUTPUT();
        EXPECT_EQ(lmp->atom->natoms, 1);
        EXPECT_FALSE(platform::file_is_readable(marker));
        platform::unlink(marker);
        platform::unlink(name + ".gz");
    }

    if (Info::has_package("GRAPHICS") && !platform::find_exe_path("ffmpeg").empty()) {
        for (const auto &movie : {name + ".gif", std::string("-special.gif")}) {
            platform::unlink(movie);
            BEGIN_HIDE_OUTPUT();
            command("pair_style zero 1.0");
            command("pair_coeff * *");
            command("dump movie all movie 1 \"" + movie + "\" type type size 64 64");
            command("run 2 post no");
            command("undump movie");
            END_HIDE_OUTPUT();
            EXPECT_TRUE(platform::file_is_readable(movie)) << movie;
            EXPECT_FALSE(platform::file_is_readable(marker)) << movie;
            platform::unlink(marker);
            platform::unlink(movie);
        }
    }
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    ::testing::InitGoogleMock(&argc, argv);

    // handle arguments passed via environment variable
    if (const char *var = getenv("TEST_ARGS")) {
        std::vector<std::string> env = split_words(var);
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
