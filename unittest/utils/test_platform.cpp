
#include "platform.h"
#include "utils.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <string>

using namespace LAMMPS_NS;
using testing::EndsWith;
using testing::Eq;
using testing::HasSubstr;
using testing::IsEmpty;
using testing::StartsWith;
using testing::StrEq;

TEST(Platform, clock)
{
    const double wt_start = platform::walltime();
    const double ct_start = platform::cputime();

    // spend some time computing pi
    constexpr double known_pi = 3.141592653589793238462643;
    constexpr int n           = 100000000;
    constexpr double h        = 1.0 / (double)n;
    double my_pi              = 0.0, x;
    for (int i = 0; i < n; ++i) {
        x = h * ((double)i + 0.5);
        my_pi += 4.0 / (1.0 + x * x);
    }
    my_pi *= h;
    const double wt_used = platform::walltime() - wt_start;
    const double ct_used = platform::cputime() - ct_start;

    ASSERT_NEAR(my_pi, known_pi, 1e-12);
    ASSERT_GT(wt_used, 1e-4);
    // windows sometimes incorrectly reports used CPU time as 0.0
    if (ct_used != 0.0) ASSERT_GT(ct_used, 1e-4);
}

TEST(Platform, putenv_unsetenv)
{
    const char *var = getenv("UNITTEST_VAR1");
    ASSERT_EQ(var, nullptr);
    int rv = platform::putenv("UNITTEST_VAR1");
    var    = getenv("UNITTEST_VAR1");
    ASSERT_EQ(rv, 0);
    ASSERT_NE(var, nullptr);
    // we cannot set environment variables without a value on windows with _putenv()
#if defined(_WIN32)
    ASSERT_THAT(var, StrEq("1"));
#else
    ASSERT_THAT(var, StrEq(""));
#endif

    rv  = platform::putenv("UNITTEST_VAR1=one");
    var = getenv("UNITTEST_VAR1");
    ASSERT_EQ(rv, 0);
    ASSERT_NE(var, nullptr);
    ASSERT_THAT(var, StrEq("one"));

    rv  = platform::putenv("UNITTEST_VAR1=one=two");
    var = getenv("UNITTEST_VAR1");
    ASSERT_EQ(rv, 0);
    ASSERT_NE(var, nullptr);
    ASSERT_THAT(var, StrEq("one=two"));

    ASSERT_EQ(platform::putenv(""), -1);

    ASSERT_EQ(platform::unsetenv(""), -1);
    ASSERT_EQ(platform::unsetenv("UNITTEST_VAR3=two"), -1);
    var = getenv("UNITTEST_VAR1");
    ASSERT_NE(var, nullptr);
    ASSERT_EQ(platform::unsetenv("UNITTEST_VAR1"), 0);
    var = getenv("UNITTEST_VAR1");
    ASSERT_EQ(var, nullptr);
}

TEST(Platform, list_pathenv)
{
    auto dirs = platform::list_pathenv("PATH");
    ASSERT_GT(dirs.size(), 1);
}

TEST(Platform, find_cmd_path)
{
#if defined(_WIN32)
    ASSERT_THAT(platform::find_exe_path("notepad"), EndsWith("\\notepad.exe"));
    ASSERT_THAT(platform::find_exe_path("cmd"), EndsWith("\\cmd.exe"));
    ASSERT_THAT(platform::find_exe_path("some_bogus_command"), IsEmpty());
#else
    ASSERT_THAT(platform::find_exe_path("ls"), EndsWith("bin/ls"));
    ASSERT_THAT(platform::find_exe_path("sh"), EndsWith("bin/sh"));
    ASSERT_THAT(platform::find_exe_path("some_bogus_command"), IsEmpty());
#endif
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

TEST(Platform, find_cmd_path_skip_dir)
{
    // a directory with the name of the command in the first folder must be skipped
    const std::string dir1 = platform::path_join("find_cmd_path_test", "dir1");
    const std::string dir2 = platform::path_join("find_cmd_path_test", "dir2");
#if defined(_WIN32)
    const std::string cmd     = "some_test_cmd.bat";
    const std::string pathvar = dir1 + ";" + dir2;
#else
    const std::string cmd     = "some_test_cmd";
    const std::string pathvar = dir1 + ":" + dir2;
#endif
    platform::mkdir(platform::path_join(dir1, cmd));
    platform::mkdir(dir2);
    const std::string exe = platform::path_join(dir2, cmd);
    FILE *fp              = fopen(exe.c_str(), "w");
    ASSERT_NE(fp, nullptr);
    fputs("exit 0\n", fp);
    fclose(fp);
#if !defined(_WIN32)
    chmod(exe.c_str(), 0755);
#endif
    {
        ReplacePath newpath(pathvar);
        EXPECT_THAT(platform::find_exe_path("some_test_cmd"), StrEq(exe));
    }
    platform::rmdir("find_cmd_path_test");
}

#if defined(TEST_SHARED_LOAD)
#define stringify(s) mkstring(s)
#define mkstring(s) #s
TEST(Platform, sharedload)
{
    const std::vector<std::string> objs = {stringify(TEST_SHARED_OBJ), stringify(TEST_SHARED_LIB)};
    const int *intvar;
    const double *doublevar;
    void *handle;
    int (*intfunc)(int);
    double (*doublefunc)(double, int);

    for (const auto &obj : objs) {
        handle = platform::dlopen(obj);
        EXPECT_NE(handle, nullptr);
        intvar = (int *)platform::dlsym(handle, "some_int_val");
        EXPECT_NE(intvar, nullptr);
        EXPECT_EQ(*intvar, 12345);
        doublevar = (double *)platform::dlsym(handle, "some_double_val");
        EXPECT_NE(doublevar, nullptr);
        EXPECT_DOUBLE_EQ(*doublevar, 6.78e-9);
        intfunc = (int (*)(int))platform::dlsym(handle, "some_int_function");
        EXPECT_NE(intfunc, nullptr);
        EXPECT_EQ((*intfunc)(12), 144);
        doublefunc = (double (*)(double, int))platform::dlsym(handle, "some_double_function");
        EXPECT_NE(doublefunc, nullptr);
        EXPECT_DOUBLE_EQ((*doublefunc)(0.5, 6), 3.0);
        EXPECT_EQ(platform::dlsym(handle, "some_nonexisting_symbol"), nullptr);
        EXPECT_EQ(platform::dlclose(handle), 0);
    }
}
#undef stringify
#undef mkstring
#endif

TEST(Platform, guesspath)
{
    char buf[256];
    FILE *fp = fopen("test_guesspath.txt", "w");
#if defined(__linux__) || defined(__APPLE__) || defined(_WIN32)
    const char *path = platform::guesspath(fp, buf, sizeof(buf));
    ASSERT_THAT(path, EndsWith("test_guesspath.txt"));
#else
    const char *path = platform::guesspath(fp, buf, sizeof(buf));
    ASSERT_THAT(path, EndsWith("(unknown)"));
#endif
    fclose(fp);
    platform::unlink("test_guesspath.txt");
}

TEST(Platform, unlink)
{
    const char test[] = "12345678901234567890";
    platform::unlink("unlink.dat");
    ASSERT_EQ(platform::unlink("dummy.dat"), -1);
    FILE *fp = fopen("unlink.dat", "w");
    fwrite(test, sizeof(test), 1, fp);
    fclose(fp);
    ASSERT_EQ(platform::unlink("unlink.dat"), 0);
    ASSERT_EQ(platform::unlink("unlink.dat"), -1);
    fp = fopen("unlink.dat", "r");
    ASSERT_EQ(fp, nullptr);

    platform::mkdir("unlink.dir");
    ASSERT_EQ(platform::unlink("unlink.dir"), -1);
    platform::rmdir("unlink.dir");
}

TEST(Platform, fseek_ftell)
{
    const char test[] = "12345678901234567890";
    platform::unlink("seek_tell.dat");
    FILE *fp = fopen("seek_tell.dat", "w");
    fwrite(test, sizeof(test), 1, fp);
    fflush(fp);
    ASSERT_EQ(platform::ftell(fp), sizeof(test));
    fclose(fp);
    fp = fopen("seek_tell.dat", "r+");
    ASSERT_EQ(fgetc(fp), '1');
    ASSERT_EQ(fgetc(fp), '2');
    ASSERT_EQ(platform::ftell(fp), 2);
    ASSERT_EQ(platform::fseek(fp, 15), 0);
    ASSERT_EQ(fgetc(fp), '6');
    fflush(fp);
    ASSERT_EQ(platform::fseek(fp, platform::END_OF_FILE), 0);
    ASSERT_EQ(platform::ftell(fp), 21);
    ASSERT_EQ(platform::fseek(fp, 20), 0);
    ASSERT_EQ(fgetc(fp), 0);
    ASSERT_EQ(platform::ftell(fp), 21);
    fclose(fp);
    platform::unlink("seek_tell.dat");
}

TEST(Platform, ftruncate)
{
    platform::unlink("truncate.dat");
    FILE *fp = fopen("truncate.dat", "w");
    fputs("header one\n", fp);
    fputs("header two\n", fp);
    fflush(fp);
    bigint filepos = platform::ftell(fp);
    fputs("line one\n", fp);
    fputs("line two\n", fp);
    fputs("line three\n", fp);
    fflush(fp);
    ASSERT_EQ(platform::ftruncate(fp, filepos), 0);
    fputs("line four\n", fp);
    ASSERT_GT(platform::ftell(fp), filepos);
    fputs("line five\n", fp);
    fflush(fp);
    fclose(fp);

    // check file
    fp = fopen("truncate.dat", "r");
    char buf[128];
    char *ptr = fgets(buf, 127, fp);
    ASSERT_THAT(ptr, StartsWith("header one"));
    ptr = fgets(buf, 127, fp);
    ASSERT_THAT(ptr, StartsWith("header two"));
    ptr = fgets(buf, 127, fp);
    ASSERT_THAT(ptr, StartsWith("line four"));
    ptr = fgets(buf, 127, fp);
    ASSERT_THAT(ptr, StartsWith("line five"));
    ptr = fgets(buf, 127, fp);
    ASSERT_EQ(ptr, nullptr);
    fclose(fp);
    platform::unlink("truncate.dat");
}

TEST(Platform, path_basename)
{
#if defined(_WIN32)
    ASSERT_THAT(platform::path_basename("c:\\parent\\folder\\filename"), Eq("filename"));
    ASSERT_THAT(platform::path_basename("folder\\"), Eq(""));
    ASSERT_THAT(platform::path_basename("c:/parent/folder/filename"), Eq("filename"));
#else
    ASSERT_THAT(platform::path_basename("/parent/folder/filename"), Eq("filename"));
    ASSERT_THAT(platform::path_basename("/parent/folder/"), Eq(""));
#endif
}

TEST(Platform, path_dirname)
{
#if defined(_WIN32)
    ASSERT_THAT(platform::path_dirname("c:/parent/folder/filename"), Eq("c:/parent/folder"));
    ASSERT_THAT(platform::path_dirname("c:\\parent\\folder\\filename"), Eq("c:\\parent\\folder"));
    ASSERT_THAT(platform::path_dirname("c:filename"), Eq("."));
#else
    ASSERT_THAT(platform::path_dirname("/parent/folder/filename"), Eq("/parent/folder"));
#endif
    ASSERT_THAT(platform::path_dirname("filename"), Eq("."));
}

TEST(Platform, path_join)
{
#if defined(_WIN32)
    ASSERT_THAT(platform::path_join("c:\\folder", "filename"), Eq("c:\\folder\\filename"));
    ASSERT_THAT(platform::path_join("c:\\folder\\", "filename"), Eq("c:\\folder\\filename"));
    ASSERT_THAT(platform::path_join("c:\\folder", "\\filename"), Eq("c:\\folder\\filename"));
    ASSERT_THAT(platform::path_join("c:\\folder\\", "\\filename"), Eq("c:\\folder\\filename"));
    ASSERT_THAT(platform::path_join("c:\\folder", "/filename"), Eq("c:\\folder\\filename"));
    ASSERT_THAT(platform::path_join("c:\\folder\\\\", "\\filename"), Eq("c:\\folder\\filename"));
    ASSERT_THAT(platform::path_join("c:\\folder\\", "\\\\filename"), Eq("c:\\folder\\filename"));
    ASSERT_THAT(platform::path_join("c:\\folder/\\", "/\\filename"), Eq("c:\\folder\\filename"));
    ASSERT_THAT(platform::path_join("c:\\folder\\/", "\\/filename"), Eq("c:\\folder\\filename"));
    ASSERT_THAT(platform::path_join("c:\\folder", ""), Eq("c:\\folder"));
    ASSERT_THAT(platform::path_join("c:\\", "filename"), Eq("c:\\filename"));
    ASSERT_THAT(platform::path_join("\\", "filename"), Eq("\\filename"));
    ASSERT_THAT(platform::path_join("/", "/filename"), Eq("\\filename"));
    ASSERT_THAT(platform::path_join("", "\\/filename"), Eq("\\/filename"));
#else
    ASSERT_THAT(platform::path_join("/parent/folder", "filename"), Eq("/parent/folder/filename"));
    ASSERT_THAT(platform::path_join("/parent/folder/", "filename"), Eq("/parent/folder/filename"));
    ASSERT_THAT(platform::path_join("/parent/folder", "/filename"), Eq("/parent/folder/filename"));
    ASSERT_THAT(platform::path_join("/parent/folder/", "/filename"), Eq("/parent/folder/filename"));
    ASSERT_THAT(platform::path_join("/parent/folder//", "filename"), Eq("/parent/folder/filename"));
    ASSERT_THAT(platform::path_join("/parent/folder", "//filename"), Eq("/parent/folder/filename"));
    ASSERT_THAT(platform::path_join("/parent/folder///", "/filename"),
                Eq("/parent/folder/filename"));
    ASSERT_THAT(platform::path_join("/parent/folder/", "///filename"),
                Eq("/parent/folder/filename"));
    ASSERT_THAT(platform::path_join("/parent/folder/", ""), Eq("/parent/folder/"));
    ASSERT_THAT(platform::path_join("/", "filename"), Eq("/filename"));
    ASSERT_THAT(platform::path_join("/", "/filename"), Eq("/filename"));
    ASSERT_THAT(platform::path_join("//", "folder/filename"), Eq("/folder/filename"));
    ASSERT_THAT(platform::path_join("/", "/"), Eq("/"));
    ASSERT_THAT(platform::path_join("", "\\/filename"), Eq("\\/filename"));
#endif
}

TEST(Platform, is_console)
{
    platform::unlink("file_is_no_console.txt");
    FILE *fp = fopen("file_is_no_console.txt", "w");
    fputs("some text\n", fp);
    EXPECT_FALSE(platform::is_console(fp));
    fclose(fp);
    platform::unlink("file_is_no_console.txt");
}

TEST(Platform, is_superuser)
{
    const bool flag = platform::is_superuser();
    // the result must not change between calls
    EXPECT_EQ(flag, platform::is_superuser());
#if !defined(_WIN32)
    // compare with the user ID that is reported by the "id" command, if available
    if (!platform::find_exe_path("id").empty()) {
        FILE *fp = platform::popen("id -u", "r");
        ASSERT_NE(fp, nullptr);
        char buf[32]    = {'\0'};
        const char *ptr = fgets(buf, 32, fp);
        platform::pclose(fp);
        ASSERT_NE(ptr, nullptr);
        EXPECT_EQ(flag, (std::string(buf) == "0\n"));
    }
#endif
}

// create empty file
static void touch(const std::string &name)
{
    FILE *fp = fopen(name.c_str(), "w");
    ASSERT_NE(fp, nullptr) << name;
    fclose(fp);
}

TEST(Platform, glob)
{
    platform::rmdir("glob_test");
    platform::mkdir("glob_test/run1");
    platform::mkdir("glob_test/run2/sub");
    for (const auto *name :
         {"a.txt", "b.txt", "c.dat", "ab.txt", "Z.txt", ".hidden.txt", "x[1].txt", "x1.txt",
          "a b.txt", "run.log", "run1/log.1", "run1/log.10", "run2/log.1", "run2/sub/log.1"})
        touch(std::string("glob_test/") + name);

    auto match = [](const std::string &pattern) {
        std::string names;
        for (const auto &name : platform::glob("glob_test/" + pattern)) {
            EXPECT_THAT(name, StartsWith("glob_test/"));
            names += name.substr(10) + "|";
        }
        return names;
    };

    EXPECT_EQ(match("a.txt"), "a.txt|");
    EXPECT_EQ(match("none.txt"), "");
    EXPECT_EQ(match("*.dat"), "c.dat|");
    EXPECT_EQ(match("*.none"), "");
    EXPECT_EQ(match("*.txt"), "Z.txt|a b.txt|a.txt|ab.txt|b.txt|x1.txt|x[1].txt|");
    EXPECT_EQ(match("a*"), "a b.txt|a.txt|ab.txt|");
    EXPECT_EQ(match("a*.txt"), "a b.txt|a.txt|ab.txt|");
    EXPECT_EQ(match("a**b*.*t"), "a b.txt|ab.txt|");
    EXPECT_EQ(match("?.txt"), "Z.txt|a.txt|b.txt|");
    EXPECT_EQ(match("??.txt"), "ab.txt|x1.txt|");
    EXPECT_EQ(match("[ab].txt"), "a.txt|b.txt|");
    EXPECT_EQ(match("[a-c].*"), "a.txt|b.txt|c.dat|");
    EXPECT_EQ(match("[!a-z].txt"), "Z.txt|");
    EXPECT_EQ(match("z*.txt"), "");
    EXPECT_EQ(match("[^b-z].txt"), "Z.txt|a.txt|");
    EXPECT_EQ(match("[a-].txt"), "a.txt|");
    EXPECT_EQ(match("x[[]1].txt"), "x[1].txt|");
    EXPECT_EQ(match("x[[]1[]].txt"), "x[1].txt|");
    EXPECT_EQ(match("[a.txt"), "");
    EXPECT_EQ(match("x[1*"), "x[1].txt|");
    EXPECT_EQ(match("*.txt*"), match("*.txt"));

    // names of existing files are used as given
    EXPECT_EQ(match("x[1].txt"), "x[1].txt|");

    // hidden files
    EXPECT_EQ(match(".*"), ".hidden.txt|");
    EXPECT_EQ(match("?hidden.txt"), "");
    EXPECT_EQ(match("[.]hidden.txt"), "");

    // folders
    EXPECT_EQ(match("run*"), "run.log|run1|run2|");
    EXPECT_EQ(match("run*/"), "run1/|run2/|");
    EXPECT_EQ(match("run*/log.1"), "run1/log.1|run2/log.1|");
    EXPECT_EQ(match("run?/log.*"), "run1/log.1|run1/log.10|run2/log.1|");
    EXPECT_EQ(match("*/*/log.1"), "run2/sub/log.1|");
    EXPECT_EQ(match("run1//log.?"), "run1//log.1|");
    EXPECT_EQ(match("none/*"), "");
    EXPECT_EQ(match("a.txt/*"), "");

    // without folder and with absolute path
    EXPECT_THAT(platform::glob(""), IsEmpty());
    platform::chdir("glob_test");
    const std::vector<std::string> expected = {"run1/log.1", "run1/log.10"};
    EXPECT_EQ(platform::glob("*1/log*"), expected);
    EXPECT_EQ(platform::glob("./*.dat"), std::vector<std::string>{"./c.dat"});
    const auto cwd = std::filesystem::current_path().string();
    EXPECT_EQ(platform::glob(cwd + "/*.dat"), std::vector<std::string>{cwd + "/c.dat"});
    platform::chdir("..");
    platform::rmdir("glob_test");
}

TEST(Platform, move)
{
    platform::rmdir("move_test");
    platform::mkdir("move_test/folder");
    platform::mkdir("move_test/source/sub");
    touch("move_test/one");
    touch("move_test/source/sub/file");

    // rename
    EXPECT_EQ(platform::move("move_test/one", "move_test/two"), 0);
    EXPECT_FALSE(std::filesystem::exists("move_test/one"));
    EXPECT_TRUE(std::filesystem::exists("move_test/two"));

    // replace existing file
    FILE *fp = fopen("move_test/three", "w");
    ASSERT_NE(fp, nullptr);
    fputs("some text\n", fp);
    fclose(fp);
    EXPECT_EQ(platform::move("move_test/three", "move_test/two"), 0);
    EXPECT_FALSE(std::filesystem::exists("move_test/three"));
    EXPECT_GT(std::filesystem::file_size("move_test/two"), 0);

    // move to existing folder
    EXPECT_EQ(platform::move("move_test/two", "move_test/folder"), 0);
    EXPECT_FALSE(std::filesystem::exists("move_test/two"));
    EXPECT_TRUE(std::filesystem::exists("move_test/folder/two"));
    EXPECT_EQ(platform::move("move_test/folder/two", "move_test/"), 0);
    EXPECT_TRUE(std::filesystem::exists("move_test/two"));

    // move folder
    EXPECT_EQ(platform::move("move_test/source/", "move_test/folder/"), 0);
    EXPECT_FALSE(std::filesystem::exists("move_test/source"));
    EXPECT_TRUE(std::filesystem::exists("move_test/folder/source/sub/file"));

    // failures
    errno = 0;
    EXPECT_EQ(platform::move("move_test/none", "move_test/folder"), -1);
    EXPECT_EQ(errno, ENOENT);
    EXPECT_EQ(platform::move("", "move_test/folder"), -1);
    EXPECT_EQ(platform::move("move_test/two", "move_test/none/two"), -1);
    EXPECT_EQ(platform::move("move_test/folder", "move_test/folder"), -1);
    EXPECT_TRUE(std::filesystem::exists("move_test/two"));
    EXPECT_TRUE(std::filesystem::exists("move_test/folder/source/sub/file"));
    platform::rmdir("move_test");
}

TEST(Platform, path_and_directory)
{
    platform::unlink("path_is_directory");
    platform::rmdir("path_is_directory");
    platform::unlink("path_is_file");
    platform::mkdir("path_is_directory");
    FILE *fp = fopen("path_is_file", "w");
    fputs("some text\n", fp);
    fclose(fp);

    ASSERT_TRUE(std::filesystem::is_directory("path_is_directory"));
    ASSERT_FALSE(std::filesystem::is_directory("path_is_file"));
    ASSERT_FALSE(std::filesystem::is_directory("path_does_not_exist"));
    platform::unlink("path_is_file");

#if defined(_WIN32)
    fp = fopen("path_is_directory\\path_is_file", "w");
#else
    fp = fopen("path_is_directory/path_is_file", "w");
#endif
    fputs("some text\n", fp);
    fclose(fp);
#if defined(_WIN32)
    platform::mkdir("path_is_directory\\path_is_directory");
    fp = fopen("path_is_directory\\path_is_other_file", "w");
#else
    platform::mkdir("path_is_directory/path_is_directory");
    fp = fopen("path_is_directory/path_is_other_file", "w");
#endif
    fputs("some text\n", fp);
    fclose(fp);
    auto dirs = platform::list_directory("path_is_directory");
    ASSERT_EQ(dirs.size(), 3);
    platform::rmdir("path_is_directory");
    ASSERT_FALSE(std::filesystem::is_directory("path_is_directory"));

#if defined(_WIN32)
    ASSERT_EQ(platform::mkdir("path_is_directory\\path_is_directory"), 0);
    ASSERT_TRUE(std::filesystem::is_directory("path_is_directory\\path_is_directory"));
#else
    ASSERT_EQ(platform::mkdir("path_is_directory/path_is_directory"), 0);
    ASSERT_TRUE(std::filesystem::is_directory("path_is_directory/path_is_directory"));
#endif
    platform::rmdir("path_is_directory");
}

TEST(Platform, get_change_directory)
{
    platform::unlink("working_directory");
    platform::rmdir("working_directory");

    auto cwd = std::filesystem::current_path().string();
    ASSERT_GT(cwd.size(), 0);

    platform::mkdir("working_directory");
    ASSERT_EQ(platform::chdir("working_directory"), 0);
    ASSERT_THAT(std::filesystem::current_path().string(), EndsWith("working_directory"));

    ASSERT_EQ(platform::chdir(".."), 0);
    ASSERT_THAT(std::filesystem::current_path().string(), StrEq(cwd));
    platform::rmdir("working_directory");
}

TEST(Platform, file_is_readable)
{
    platform::unlink("file_is_readable.txt");
    FILE *fp = fopen("file_is_readable.txt", "w");
    fputs("some text\n", fp);
    fclose(fp);

    ASSERT_TRUE(platform::file_is_readable("file_is_readable.txt"));
    ASSERT_FALSE(platform::file_is_readable("file_does_not_exist.txt"));
    platform::unlink("file_is_readable.txt");

    // windows does not have permission flags
#if !defined(_WIN32)
    platform::unlink("file_is_not_readable.txt");
    fp = fopen("file_is_not_readable.txt", "w");
    fputs("some text\n", fp);
    fclose(fp);
    chmod("file_is_not_readable.txt", 0);
    ASSERT_FALSE(platform::file_is_readable("file_is_not_readable.txt"));
    platform::unlink("file_is_not_readable.txt");
#endif
}

TEST(Platform, file_is_executable)
{
    platform::unlink("file_is_executable.txt");
    FILE *fp = fopen("file_is_executable.txt", "w");
    fputs("some text\n", fp);
    fclose(fp);
    platform::mkdir("dir_is_not_executable");

    ASSERT_FALSE(platform::file_is_executable("file_does_not_exist.txt"));
    ASSERT_FALSE(platform::file_is_executable("dir_is_not_executable"));
    ASSERT_FALSE(platform::file_is_executable("file_is_executable.txt"));

    // windows does not have permission flags and uses the file name extension instead
#if defined(_WIN32)
    platform::unlink("file_is_executable.bat");
    fp = fopen("file_is_executable.bat", "w");
    fputs("exit\n", fp);
    fclose(fp);
    ASSERT_TRUE(platform::file_is_executable("file_is_executable.bat"));
    platform::unlink("file_is_executable.bat");
#else
    chmod("file_is_executable.txt", 0755);
    ASSERT_TRUE(platform::file_is_executable("file_is_executable.txt"));
#endif
    platform::unlink("file_is_executable.txt");
    platform::rmdir("dir_is_not_executable");
}

TEST(Platform, file_write_time)
{
    platform::unlink("file_is_not_modified.txt");
    platform::unlink("file_is_modified.txt");
    FILE *fp = fopen("file_is_not_modified.txt", "w");
    fputs("some text\n", fp);
    fclose(fp);
    fp = fopen("file_is_modified.txt", "w");
    fputs("some text\n", fp);
    fclose(fp);

    auto ref_not_modified = platform::file_write_time("file_is_not_modified.txt");
    auto ref_modified = platform::file_write_time("file_is_modified.txt");

    platform::usleep(1000000);
    fp = fopen("file_is_modified.txt", "w");
    fputs("some text\n", fp);
    fclose(fp);

    EXPECT_EQ(ref_not_modified, platform::file_write_time("file_is_not_modified.txt"));
    EXPECT_NE(ref_modified, platform::file_write_time("file_is_modified.txt"));

    platform::unlink("file_is_not_modified.txt");
    platform::unlink("file_is_modified.txt");
}

TEST(Platform, has_compress_extension)
{
    ASSERT_FALSE(platform::has_compress_extension("dummy"));
    ASSERT_FALSE(platform::has_compress_extension("dum.my"));
    ASSERT_TRUE(platform::has_compress_extension("dummy.gz"));
    ASSERT_TRUE(platform::has_compress_extension("dummy.bz2"));
    ASSERT_TRUE(platform::has_compress_extension("dummy.zst"));
    ASSERT_TRUE(platform::has_compress_extension("dummy.xz"));
    ASSERT_TRUE(platform::has_compress_extension("dummy.lzma"));
    ASSERT_TRUE(platform::has_compress_extension("dummy.lz4"));
}

TEST(Platform, compress_read_write)
{
    const std::vector<std::string> test_files = {"zip_test.zip", "zip_test.gz",  "zip_test.bz2",
                                                 "zip_test.zst", "zip_test.xz",  "zip_test.lzma",
                                                 "zip_test.lz4", "zip_test.unk", "zip test.gz"};
    for (const auto &file : test_files) {
        platform::unlink(file);
        FILE *fp = platform::compressed_write(file);
        if (!fp) {
            platform::unlink(file);
            continue;
        }

        clearerr(fp);
        fputs("line one\n", fp);
        fputs("line two\n", fp);
        ASSERT_EQ(ferror(fp), 0);
        fflush(fp);
        platform::pclose(fp);

        fp = platform::compressed_read(file);
        ASSERT_NE(fp, nullptr);
        char buf[128];
        char *ptr = fgets(buf, 128, fp);
        EXPECT_THAT(ptr, StartsWith("line one"));
        ptr = fgets(buf, 128, fp);
        EXPECT_THAT(ptr, StartsWith("line two"));
        ASSERT_EQ(ferror(fp), 0);
        platform::pclose(fp);
        platform::unlink(file);
    }
}

// the marker file is created if a shell executes a part of a file name
TEST(Platform, compress_special_names)
{
    const std::string marker            = "quote_test_marker";
    std::vector<std::string> test_files = {"quote $(touch quote_test_marker) test.gz",
                                           "quote`touch quote_test_marker`test.gz",
                                           "quote_$HOME_${HOME}_5$.gz",
                                           "quote 'a' & 'b' (1); #2 ~!.gz",
                                           "quote_5%.gz",
                                           "quote%HOME.gz",
                                           "-rf.gz",
                                           "@quote_test.gz",
                                           "quote test $(touch quote_test_marker).bz2",
                                           "quote test $(touch quote_test_marker).zst",
                                           "quote test $(touch quote_test_marker).xz",
                                           "quote test $(touch quote_test_marker).lzma",
                                           "quote test $(touch quote_test_marker).lz4",
                                           "quote test $(touch quote_test_marker).br",
                                           "quote test $(touch quote_test_marker).7z",
                                           "-quote_test.7z",
                                           "@quote_test.7z"};
#if !defined(_WIN32)
    // names that are not possible or not supported on Windows
    test_files.insert(test_files.end(),
                      {"quote\";touch quote_test_marker;\".gz",
                       "quote';touch quote_test_marker;'.gz",
                       "quote\\\";touch quote_test_marker;\\\".gz", "quote%HOME%\\.gz",
                       "quote\ntouch quote_test_marker\n.gz", "quote_m\xc3\xbcller.gz"});
#endif

    platform::unlink(marker);
    for (const auto &file : test_files) {
        platform::unlink(file);
        FILE *fp = platform::compressed_write(file);
        // skip when compression program is not available
        if (!fp) {
            EXPECT_THAT(platform::compressed_open_error(file), HasSubstr("was not found")) << file;
            continue;
        }
        fputs("line one\n", fp);
        EXPECT_EQ(platform::pclose(fp), 0) << file;
        EXPECT_TRUE(std::filesystem::exists(file)) << file;

        fp = platform::compressed_read(file);
        ASSERT_NE(fp, nullptr) << file;
        char buf[128] = "";
        EXPECT_NE(fgets(buf, 128, fp), nullptr) << file;
        EXPECT_THAT(buf, StartsWith("line one")) << file;
        EXPECT_EQ(platform::pclose(fp), 0) << file;

        EXPECT_FALSE(platform::file_is_readable(marker)) << file;
        platform::unlink(marker);
        EXPECT_EQ(platform::unlink(file), 0) << file;
    }
}

TEST(Platform, quote_filename)
{
#if defined(_WIN32)
    EXPECT_THAT(platform::quote_filename("some file.gz"), StrEq("\"some file.gz\""));
    EXPECT_THAT(platform::quote_filename("it's.gz"), StrEq("\"it's.gz\""));
    EXPECT_THAT(platform::quote_filename("-file.gz"), StrEq("\"./-file.gz\""));
    EXPECT_THAT(platform::quote_filename("some\"file.gz"), IsEmpty());
    EXPECT_THAT(platform::quote_filename("%PATH%.gz"), IsEmpty());
    EXPECT_THAT(platform::quote_filename("5%.gz"), StrEq("\"5%.gz\""));
    EXPECT_THAT(platform::quote_filename("some\nfile.gz"), IsEmpty());
    if (!platform::find_exe_path("gzip").empty()) {
        EXPECT_EQ(platform::compressed_write("%PATH%.gz"), nullptr);
        EXPECT_THAT(platform::compressed_open_error("%PATH%.gz"), HasSubstr("percent sign"));
    }
#else
    EXPECT_THAT(platform::quote_filename("some file.gz"), StrEq("'some file.gz'"));
    EXPECT_THAT(platform::quote_filename("it's.gz"), StrEq("'it'\\''s.gz'"));
    EXPECT_THAT(platform::quote_filename("-file.gz"), StrEq("'./-file.gz'"));
    EXPECT_THAT(platform::quote_filename("@file.7z"), StrEq("'./@file.7z'"));
    EXPECT_THAT(platform::quote_filename("/some/-file.gz"), StrEq("'/some/-file.gz'"));
    EXPECT_THAT(platform::quote_filename("$(id) `id` \"%x%\"\n"), StrEq("'$(id) `id` \"%x%\"\n'"));
#endif
}

TEST(Platform, compressed_open_error)
{
    // a missing compression program is reported by name
    platform::mkdir("compressed_open_error_test");
    {
        ReplacePath newpath("compressed_open_error_test");
        EXPECT_THAT(platform::compressed_open_error("some_file.gz"), HasSubstr("'gzip'"));
        EXPECT_THAT(platform::compressed_open_error("some_file.bz2"), HasSubstr("'bzip2'"));
        EXPECT_THAT(platform::compressed_open_error("some_file.lzma"), HasSubstr("'xz'"));
    }
    platform::rmdir("compressed_open_error_test");

    // otherwise the system error is reported
    errno = EACCES;
    EXPECT_THAT(platform::compressed_open_error("some_file.txt"), StrEq(strerror(EACCES)));
    if (!platform::find_exe_path("gzip").empty()) {
        errno = ENOENT;
        EXPECT_THAT(platform::compressed_open_error("some_file.gz"), StrEq(strerror(ENOENT)));
    }
}
