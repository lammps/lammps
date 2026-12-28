/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */
/** \file platform.cpp
 * This file provides abstractions for a variety of platform specific
 * functionality in a namespace "platform".  This is a companion to
 * the "utils" namespace with convenience and utility functions. */

#include "platform.h"

#include "fmt/format.h"
#include "safe_pointers.h"
#include "text_file_reader.h"
#include "utils.h"

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstring>
#include <deque>
#include <exception>
#include <filesystem>
#include <mpi.h>
#include <thread>
#include <utility>

////////////////////////////////////////////////////////////////////////
// include system headers and tweak system settings
#if defined(_WIN32)

#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif

// do not define min() and max() as macros
#ifndef NOMINMAX
#define NOMINMAX
#endif

#if defined(_WIN32_WINNT)
#undef _WIN32_WINNT
#endif

// target Windows version is windows 7 and later
#define _WIN32_WINNT _WIN32_WINNT_WIN7
#define PSAPI_VERSION 2

#include <direct.h>
#include <io.h>    // for _get_osfhandle()
#include <sys/stat.h>
#include <windows.h>

#else    // not Windows  ///////////////////////////////////////////////

#include <dirent.h>
#include <dlfcn.h>
#include <sys/ioctl.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <sys/types.h>
#include <sys/utsname.h>
#include <termios.h>
#include <unistd.h>
#endif

#if defined(__APPLE__)
#include <fcntl.h>
#include <sys/syslimits.h>
#endif

// for disk_free()
#if defined(__linux__) || defined(__APPLE__) || defined(__FreeBSD__) || defined(__DragonFly__) || \
    defined(__OpenBSD__) || defined(__NetBSD__)
#include <sys/statvfs.h>
#endif

////////////////////////////////////////////////////////////////////////

/* ------------------------------------------------------------------ */
namespace {
/// Struct for listing on-the-fly compression/decompression commands
struct compress_info {
  /// identifier for the different compression algorithms
  enum styles { NONE, GZIP, BZIP2, ZSTD, XZ, LZMA, LZ4, BROTLI, SEVENZIP };
  const std::string extension;          ///< filename extension for the current algorithm
  const std::string command;            ///< command to perform compression or decompression
  const std::string compressflags;      ///< flags to append to compress from stdin to stdout
  const std::string uncompressflags;    ///< flags to decompress file to stdout
  const int style;                      ///< compression style flag
};

// clang-format off
const std::vector<compress_info> compress_styles = {
    {"",     "",      "",       "",        compress_info::NONE},
    {"gz",   "gzip",  " > ",    " -cdf ",  compress_info::GZIP},
    {"bz2",  "bzip2", " > ",    " -cdf ",  compress_info::BZIP2},
    {"zst",  "zstd",  " -q > ", " -cdf ",  compress_info::ZSTD},
    {"xz",   "xz",    " > ",    " -cdf ",  compress_info::XZ},
    {"lzma", "xz", " --format=lzma > ", " --format=lzma -cdf ", compress_info::LZMA},
    {"lz4",  "lz4",   " > ",    " -cdf ",  compress_info::LZ4},
    {"br",   "brotli", " > ",   " -cdf ",  compress_info::BROTLI},
    {"7z",   "7z", " a -bb0 -si ",   " x -so ",  compress_info::SEVENZIP},
};
// clang-format on

/* ------------------------------------------------------------------ */

const compress_info &find_compress_type(const std::string &file)
{
  std::size_t dot = file.find_last_of('.');
  if (dot != std::string::npos) {
    const std::string ext = file.substr(dot + 1);
    for (const auto &i : compress_styles) {
      if (i.extension == ext) return i;
    }
  }
  return compress_styles[0];
}

/* ------------------------------------------------------------------ */

// set reference time stamp during executable/library init.
// should provide better resolution than using epoch, if the system clock supports it.
auto initial_time = std::chrono::steady_clock::now();

// same for file time stamps where we use the current working directory as reference
auto initial_file_time = std::filesystem::last_write_time(".");
}    // namespace
using namespace LAMMPS_NS;

// get CPU time

// clang-format off
// clang compilers are optimizing this function too aggressively returning always 0
#if defined(__clang__)
[[clang::optnone]]
#elif defined(_MSC_VER)
#pragma optimize("",off)
#endif
double platform::cputime()
// clang-format on
{
  double rv = 0.0;

#ifdef _WIN32

  // from MSD docs.
  FILETIME ct, et, kt, ut;
  union {
    FILETIME ft;
    uint64_t ui;
  } cpu;
  if (GetProcessTimes(GetCurrentProcess(), &ct, &et, &kt, &ut)) {
    cpu.ft = ut;
    rv = cpu.ui * 0.0000001;
  }

#else /* ! _WIN32 */

  struct rusage ru;
  if (getrusage(RUSAGE_SELF, &ru) == 0) {
    rv = (double) ru.ru_utime.tv_sec;
    rv += (double) ru.ru_utime.tv_usec * 0.000001;
  }

#endif

  return rv;
}
#if defined(__clang__)
#elif defined(_MSC_VER)
#pragma optimize("", on)
#endif

/* ----------------------------------------------------------------------
   get wall time
------------------------------------------------------------------------ */
double platform::walltime()
{
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - initial_time).count();
}

/* ----------------------------------------------------------------------
   sleep with microsecond resolution
------------------------------------------------------------------------ */
void platform::usleep(int usec)
{
  return std::this_thread::sleep_for(std::chrono::microseconds(usec));
}

/* ----------------------------------------------------------------------
   get Operating system and version info
------------------------------------------------------------------------- */

std::string platform::os_info()
{
  std::string buf;

#if defined(_WIN32)

  // Get Windows Edition name from registry
  char value[1024];
  DWORD value_length = 1024;
  const char *subkey = "SOFTWARE\\Microsoft\\Windows NT\\CurrentVersion";
  const char *entry = "CurrentBuild";
  RegGetValue(HKEY_LOCAL_MACHINE, subkey, entry, RRF_RT_REG_SZ, nullptr, &value,
              (LPDWORD) &value_length);
  // enforce zero termination
  value[1023] = '\0';
  auto build = std::string(value);

  if (build == "6002") {
    buf = "Windows Vista";
  } else if (build == "6003") {
    buf = "Windows Server 2008";
  } else if (build == "7601") {
    buf = "Windows 7";
  } else if (build == "9200") {
    buf = "Windows 8";
  } else if (build == "9600") {
    buf = "Windows 8.1";
  } else if (build == "10240") {
    buf = "Windows 10 1507";
  } else if (build == "10586") {
    buf = "Windows 10 1511";
  } else if (build == "14393") {
    buf = "Windows 10 1607";
  } else if (build == "15063") {
    buf = "Windows 10 1703";
  } else if (build == "16299") {
    buf = "Windows 10 1709";
  } else if (build == "17134") {
    buf = "Windows 10 1803";
  } else if (build == "17763") {
    buf = "Windows 10 1809";
  } else if (build == "18362") {
    buf = "Windows 10 1903";
  } else if (build == "18363") {
    buf = "Windows 10 1909";
  } else if (build == "19041") {
    buf = "Windows 10 2004";
  } else if (build == "19042") {
    buf = "Windows 10 20H2";
  } else if (build == "19043") {
    buf = "Windows 10 21H1";
  } else if (build == "19044") {
    buf = "Windows 10 21H2";
  } else if (build == "19045") {
    buf = "Windows 10 22H2";
  } else if (build == "20348") {
    buf = "Windows Server 2022";
  } else if (build == "22000") {
    buf = "Windows 11 21H2";
  } else if (build == "22621") {
    buf = "Windows 11 22H2";
  } else if (build == "22631") {
    buf = "Windows 11 23H2";
  } else if (build == "25398") {
    buf = "Windows Server 23H2";
  } else if (build == "26100") {
    buf = "Windows 11 24H2";
  } else if (build == "26200") {
    buf = "Windows 11 25H2";
  } else if (build == "28000") {
    buf = "Windows 11 26H1";
  } else if (build == "26300") {
    buf = "Windows 11 26H2";
  } else {
    buf = "Windows Build " + build;
  }
  DWORD fullversion, majorv, minorv, buildv = 0;
  fullversion = GetVersion();
  majorv = (DWORD) (LOBYTE(LOWORD(fullversion)));
  minorv = (DWORD) (HIBYTE(LOWORD(fullversion)));
  if (fullversion < 0x80000000) buildv = (DWORD) (HIWORD(fullversion));

  buf += ", Windows ABI " + std::to_string(majorv) + "." + std::to_string(minorv) + " (" +
      std::to_string(buildv) + ") on ";

  SYSTEM_INFO si;
  GetSystemInfo(&si);

  switch (si.wProcessorArchitecture) {
    case PROCESSOR_ARCHITECTURE_AMD64:
      buf += "x86_64";
      break;
    case PROCESSOR_ARCHITECTURE_ARM:
      buf += "arm";
      break;
    case PROCESSOR_ARCHITECTURE_IA64:
      buf += "ia64";
      break;
    case PROCESSOR_ARCHITECTURE_INTEL:
      buf += "i386";
      break;
    default:
      buf += "(unknown)";
  }
#else
  struct utsname ut;
  uname(&ut);

  // try to get OS distribution name, if available
  buf = ut.sysname;

  if (platform::file_is_readable("/etc/os-release")) {
    try {
      TextFileReader reader("/etc/os-release", "");
      while (true) {
        auto words = reader.next_values(0, "=");
        if ((words.count() > 1) && (words.next_string() == "PRETTY_NAME")) {
          buf += " " + utils::trim(words.next_string());
          break;
        }
      }
    } catch (std::exception &e) {
      ;    // EOF but keyword not found
    }
  }

  buf += std::string(" ") + ut.release + " " + ut.machine;
#endif
  return buf;
}

/* ----------------------------------------------------------------------
   identify C++ standard version
------------------------------------------------------------------------- */

std::string platform::cxx_standard()
{
#if __cplusplus > 202302L
  return "newer than C++23";
#elif __cplusplus == 202302L
  return "C++23";
#elif __cplusplus == 202002L
  return "C++20";
#elif __cplusplus == 201703L
  return "C++17";
#elif __cplusplus == 201402L
  return "C++14";
#elif __cplusplus == 201103L
  return "C++11";
#elif __cplusplus == 199711L
  return "C++98";
#else
  return "unknown";
#endif
}

/* ----------------------------------------------------------------------
   identify compiler and its version
------------------------------------------------------------------------- */

std::string platform::compiler_info()
{
  std::string buf = "(Unknown)";
#if defined(__INTEL_LLVM_COMPILER)
  // __INTEL_LLVM_COMPILER is VVVVRP before version 2021.2.0 and VVVVRRPP since
#if __INTEL_LLVM_COMPILER < 1000000L
  constexpr int major = __INTEL_LLVM_COMPILER / 100;
  constexpr int minor = (__INTEL_LLVM_COMPILER / 10) % 10;
  constexpr int patch = __INTEL_LLVM_COMPILER % 10;
#else
  constexpr int major = __INTEL_LLVM_COMPILER / 10000;
  constexpr int minor = (__INTEL_LLVM_COMPILER / 100) % 100;
  constexpr int patch = __INTEL_LLVM_COMPILER % 100;
#endif
  buf = fmt::format("Intel LLVM C++ {}.{}.{} / {}", major, minor, patch, __VERSION__);
#elif defined(__ibmxl__)
  buf = fmt::format("IBM XL C/C++ (Clang) {}.{}.{}", __ibmxl_version__, __ibmxl_release__,
                    __ibmxl_modification__);
#elif defined(__clang__)
  buf = fmt::format("Clang C++ {}", __VERSION__);
#elif defined(__PGI)
  buf = fmt::format("PGI C++ {}.{}", __PGIC__, __PGIC_MINOR__);
#elif defined(__MINGW64__)
  buf = fmt::format("MinGW-w64 64bit {}.{} / GNU C++ {}", __MINGW64_VERSION_MAJOR,
                    __MINGW64_VERSION_MINOR, __VERSION__);
#elif defined(__MINGW32__)
  buf = fmt::format("MinGW-w64 32bit {}.{} / GNU C++ {}", __MINGW32_MAJOR_VERSION,
                    __MINGW32_MINOR_VERSION, __VERSION__);
#elif defined(__GNUC__)
  buf = fmt::format("GNU C++ {}", __VERSION__);
#elif defined(_MSC_VER) && (_MSC_VER >= 1920) && (_MSC_VER < 1930)
  constexpr int major = _MSC_VER / 100;
  constexpr int minor = _MSC_VER - major * 100;
  constexpr int patch = minor - 20;
  buf = fmt::format("Microsoft Visual Studio 2019 Version 16.{}, C/C++ {}.{}", patch, major - 5,
                    minor);
#elif defined(_MSC_VER) && (_MSC_VER >= 1930) && (_MSC_VER < 2000)
  constexpr int major = _MSC_VER / 100;
  constexpr int minor = _MSC_VER - major * 100;
  constexpr int patch = minor - 30;
  buf = fmt::format("Microsoft Visual Studio 2022 Version 17.{}, C/C++ {}.{}", patch, major - 5,
                    minor);
#else
  buf = "(Unknown)";
#endif
  return buf;
}

/* ----------------------------------------------------------------------
   detect OpenMP standard
------------------------------------------------------------------------- */

std::string platform::openmp_standard()
{

#if !defined(_OPENMP)
  return "OpenMP not enabled";
#else

  // Supported OpenMP version corresponds to the release date of the
  // specifications as posted at https://www.openmp.org/specifications/

#if _OPENMP > 202411
  return "OpenMP newer than version 6.0";
#elif _OPENMP == 202411
  return "OpenMP 6.0";
#elif _OPENMP == 202311
  return "OpenMP 6.0 preview 2";
#elif _OPENMP == 202211
  return "OpenMP 6.0 preview 1";
#elif _OPENMP == 202111
  return "OpenMP 5.2";
#elif _OPENMP == 202011
  return "OpenMP 5.1";
#elif _OPENMP == 201811
  return "OpenMP 5.0";
#elif _OPENMP == 201611
  return "OpenMP 5.0 preview 1";
#elif _OPENMP == 201511
  return "OpenMP 4.5";
#elif _OPENMP == 201307
  return "OpenMP 4.0";
#elif _OPENMP == 201107
  return "OpenMP 3.1";
#elif _OPENMP == 200805
  return "OpenMP 3.0";
#elif _OPENMP == 200505
  return "OpenMP 2.5";
#elif _OPENMP == 200203
  return "OpenMP 2.0";
#else
  return "unknown OpenMP version";
#endif

#endif
}

/* ----------------------------------------------------------------------
   identify MPI vendor from defines in the mpi.h file.
------------------------------------------------------------------------- */

std::string platform::mpi_vendor()
{
#if defined(MPI_STUBS)
  return "MPI STUBS";
#elif defined(OPEN_MPI)
  return "Open MPI";
#elif defined(MPICH_NAME)
  return "MPICH";
#elif defined(I_MPI_VERSION)
  return "Intel MPI";
#elif defined(PLATFORM_MPI)
  return "Platform MPI";
#elif defined(HP_MPI)
  return "HP MPI";
#elif defined(MSMPI_VER)
  // Get Microsoft MPI version from registry
  char value[1024];
  DWORD value_length = 1024;
  const char *subkey = "SOFTWARE\\Microsoft\\MPI";
  const char *entry = "Version";
  auto rv = RegGetValueA(HKEY_LOCAL_MACHINE, subkey, entry, RRF_RT_REG_SZ, nullptr, &value,
                         (LPDWORD) &value_length);
  std::string buf = "Microsoft MPI";
  if (rv == ERROR_SUCCESS) buf += std::string(" v") + value;
  return buf;
#else
  return "Unknown MPI implementation";
#endif
}

/* ----------------------------------------------------------------------
   detect MPI version info
------------------------------------------------------------------------- */

std::string platform::mpi_info(int &major, int &minor)
{
#if (defined(MPI_VERSION) && (MPI_VERSION > 2)) || defined(MPI_STUBS)
  int len = 0;
  static char version[MPI_MAX_LIBRARY_VERSION_STRING];
  MPI_Get_library_version(version, &len);
  if (len > 80) {
    char *ptr = strchr(version + 80, '\n');
    if (ptr) *ptr = '\0';
  }
#else
  constexpr int MAX_VERSION_STRING = 32;
  static char version[MAX_VERSION_STRING];
  strncpy(version, mpi_vendor().c_str(), MAX_VERSION_STRING);
#endif

#if defined(MPI_VERSION)
  MPI_Get_version(&major, &minor);
#else
  major = 1;
  minor = 0;
#endif
  return {version};
}

/* ----------------------------------------------------------------------
   collect available compression tool info
------------------------------------------------------------------------- */

std::string platform::compress_info()
{
  std::string buf = "Available compression formats:\n\n";
  bool none_found = true;
  for (const auto &cmpi : compress_styles) {
    if (cmpi.style == ::compress_info::NONE) continue;
    if (!find_exe_path(cmpi.command).empty()) {
      none_found = false;
      buf += fmt::format("Extension: .{:6} Command: {}\n", cmpi.extension, cmpi.command);
    }
  }
  if (none_found) buf += "None\n";
  return buf;
}

/* ----------------------------------------------------------------------
   check if process has superuser (root) or administrator privileges
------------------------------------------------------------------------- */

bool platform::is_superuser()
{
#if defined(_WIN32)
  // a process started with "Run as administrator" has an elevated access token
  bool elevated = false;
  HANDLE token = nullptr;
  if (OpenProcessToken(GetCurrentProcess(), TOKEN_QUERY, &token)) {
    TOKEN_ELEVATION elevation;
    DWORD size = sizeof(elevation);
    if (GetTokenInformation(token, TokenElevation, &elevation, sizeof(elevation), &size))
      elevated = (elevation.TokenIsElevated != 0);
    CloseHandle(token);
  }
  return elevated;
#else
  return (geteuid() == 0);
#endif
}

/* ----------------------------------------------------------------------
   set environment variable
------------------------------------------------------------------------- */

int platform::putenv(const std::string &vardef)
{
  if (vardef.empty()) return -1;

  auto found = vardef.find_first_of('=');
#ifdef _WIN32
  // must assign a value to variable with _putenv_s()
  if (found == std::string::npos)
    return _putenv_s(vardef.c_str(), "1");
  else
    return _putenv_s(vardef.substr(0, found).c_str(), vardef.substr(found + 1).c_str());
#else
  if (found == std::string::npos)
    return setenv(vardef.c_str(), "", 1);
  else
    return setenv(vardef.substr(0, found).c_str(), vardef.substr(found + 1).c_str(), 1);
#endif
  return -1;
}

/* ----------------------------------------------------------------------
   unset environment variable
------------------------------------------------------------------------- */

int platform::unsetenv(const std::string &variable)
{
  if (variable.empty()) return -1;
#ifdef _WIN32
  // emulate POSIX semantics by returning -1 on trying to unset non-existing variable
  const char *ptr = getenv(variable.c_str());
  if (!ptr) return -1;
  // empty _putenv_s() definition deletes variable
  return _putenv_s(variable.c_str(), "");
#else
  return ::unsetenv(variable.c_str());
#endif
}

/* ----------------------------------------------------------------------
   split a "path" environment variable into a list
------------------------------------------------------------------------- */

std::vector<std::string> platform::list_pathenv(const std::string &var)
{
  std::vector<std::string> dirs;
  const char *ptr = getenv(var.c_str());
  if (ptr == nullptr) return dirs;

  std::string pathvar = ptr;
  std::size_t first = 0, next;
  while (true) {
    next = pathvar.find_first_of(pathvarsep, first);
    if (next == std::string::npos) {
      dirs.push_back(pathvar.substr(first));
      break;
    } else {
      dirs.push_back(pathvar.substr(first, next - first));
      first = next + 1;
    }
  }
  return dirs;
}

/* ----------------------------------------------------------------------
   find the full path name of an executable
------------------------------------------------------------------------- */

std::string platform::find_exe_path(const std::string &cmd)
{
  if (cmd.empty()) return "";
  auto pathdirs = list_pathenv("PATH");
#ifdef _WIN32
  // windows always looks in "." and does it first
  pathdirs.insert(pathdirs.begin(), ".");
#endif
  for (const auto &dir : pathdirs) {
    std::string exe = path_join(dir, cmd);
#ifdef _WIN32
    const char *extensions[] = {".exe", ".com", ".bat", nullptr};
    for (auto ext = extensions; *ext != nullptr; ++ext) {
      auto exe_path = exe + *ext;
      if (file_is_executable(exe_path)) return exe_path;
    }
#else
    if (file_is_executable(exe)) return exe;
#endif
  }
  return "";
}

/* ----------------------------------------------------------------------
   wrapper functions for loading shared objects and libraries
------------------------------------------------------------------------- */

#ifdef _WIN32

// open a shared object file
void *platform::dlopen(const std::string &fname)
{
  return (void *) LoadLibrary(fname.c_str());
}

// return dynamic linker error string

std::string platform::dlerror()
{
  return "";
}

// close a shared object
int platform::dlclose(void *handle)
{
  /* FreeLibrary returns nonzero on success unlike dlclose() */
  return (FreeLibrary((HINSTANCE) handle) == 0);
}

// resolve a symbol in shared object
void *platform::dlsym(void *handle, const std::string &symbol)
{
  return (void *) GetProcAddress((HINSTANCE) handle, symbol.c_str());
}

#else

// open a shared object file
void *platform::dlopen(const std::string &fname)
{
  return ::dlopen(fname.c_str(), RTLD_NOW | RTLD_GLOBAL);
}

// return dynamic linker error string

std::string platform::dlerror()
{
  const char *errmesg = ::dlerror();
  if (errmesg)
    return {errmesg};
  else
    return {""};
}

// close a shared object
int platform::dlclose(void *handle)
{
  return ::dlclose(handle);
}

// resolve a symbol in shared object
void *platform::dlsym(void *handle, const std::string &symbol)
{
  return ::dlsym(handle, symbol.c_str());
}
#endif

/* ---------------------------------------------------------------------- */

/** On Linux the folder /proc/self/fd holds symbolic links to the actual
 * pathnames associated with each open file descriptor of the current process.
 * On MacOS the same kind of information can be obtained using ``fcntl(fd,F_GETPATH,buf)``.
 * On Windows we use ``GetFinalPathNameByHandleA()`` which is available with
 * Windows Vista and later. If the buffer is too small (< 16 bytes) a null pointer is returned.
 *
 * This function is used to provide a filename with error messages in functions
 * where the filename is not passed as an argument, but the FILE * pointer.  */

const char *platform::guesspath(FILE *fp, char *buf, int len)
{
  // no point in guessing a path with a short buffer or NULL pointer as buffer
  if ((buf == nullptr) || (len < 16)) return nullptr;

  // zero buffer and reserve last character in buffer for terminating '\0'
  memset(buf, 0, len);
  len--;

#if defined(__linux__)

  int fd = fileno(fp);
  // get pathname from /proc or copy (unknown)
  if (readlink((std::string("/proc/self/fd/") + std::to_string(fd)).c_str(), buf, len) <= 0)
    strncpy(buf, "(unknown)", len);

#elif defined(__APPLE__)

  int fd = fileno(fp);
  char filepath[PATH_MAX];
  if (fcntl(fd, F_GETPATH, filepath) != -1)
    strncpy(buf, filepath, len);
  else
    strncpy(buf, "(unknown)", len);

#elif defined(_WIN32)

  char filepath[MAX_PATH];
  HANDLE h = (HANDLE) _get_osfhandle(_fileno(fp));
  if (GetFinalPathNameByHandleA(h, filepath, MAX_PATH, FILE_NAME_NORMALIZED) > 0)
    strncpy(buf, filepath, len);
  else
    strncpy(buf, "(unknown)", len);

#else    // unsupported OS

  strncpy(buf, "(unknown)", len);

#endif

  return buf;
}

/* ----------------------------------------------------------------------
   detect terminal, e.g. for using a pager automatically
------------------------------------------------------------------------- */

bool platform::is_console(FILE *fp)
{
  if (!fp) return false;
#if defined(_WIN32)
  return (_isatty(_fileno(fp)) == 1);
#else
  return (isatty(fileno(fp)) == 1);
#endif
}

/* ----------------------------------------------------------------------
   query the width (number of columns) of the terminal, if any
------------------------------------------------------------------------- */

int platform::terminal_width(FILE *fp)
{
  if (!is_console(fp)) return 0;
#if defined(_WIN32)
  CONSOLE_SCREEN_BUFFER_INFO csbi;
  HANDLE handle = (HANDLE) _get_osfhandle(_fileno(fp));
  if ((handle != INVALID_HANDLE_VALUE) && GetConsoleScreenBufferInfo(handle, &csbi))
    return csbi.srWindow.Right - csbi.srWindow.Left + 1;
  return 0;
#else
  struct winsize ws;
  if ((ioctl(fileno(fp), TIOCGWINSZ, &ws) == 0) && (ws.ws_col > 0)) return ws.ws_col;
  return 0;
#endif
}

/* ----------------------------------------------------------------------
   get directory listing in string vector
------------------------------------------------------------------------- */

std::vector<std::string> platform::list_directory(const std::string &dir)
{
  std::vector<std::string> files;
  // return empty list for non-directories
  if (!std::filesystem::is_directory(dir)) return files;

  for (const auto &dir_entry : std::filesystem::directory_iterator{dir}) {
    files.push_back(dir_entry.path().filename().string());
  }
  return files;
}

/* ----------------------------------------------------------------------
   match a character with a set like "[a-z_]" or "[!0-9]" at position pos of pattern.
   pos is moved to the end of the set.  without a closing bracket the '[' has no special meaning
------------------------------------------------------------------------- */

static bool match_set(unsigned char c, const std::string &pattern, std::size_t &pos)
{
  std::size_t idx = pos + 1;
  const bool invert = (idx < pattern.size()) && ((pattern[idx] == '!') || (pattern[idx] == '^'));
  if (invert) ++idx;

  // a closing bracket in the first position is part of the set
  const auto end = pattern.find(']', idx + 1);
  if (end == std::string::npos) return c == pattern[pos++];

  bool found = false;
  while (idx < end) {
    const unsigned char first = pattern[idx];
    if ((idx + 2 < end) && (pattern[idx + 1] == '-')) idx += 2;
    const unsigned char last = pattern[idx++];
    if ((first <= c) && (c <= last)) found = true;
  }
  pos = end + 1;
  return found != invert;
}

/* ----------------------------------------------------------------------
   match a file or folder name with a pattern containing wildcards
------------------------------------------------------------------------- */

static bool match_name(const std::string &name, const std::string &pattern)
{
  // names starting with a dot must be matched explicitly
  if ((name[0] == '.') && (pattern[0] != '.')) return false;

  std::size_t n = 0, p = 0;
  std::size_t star = std::string::npos, mark = 0;
  while (n < name.size()) {
    bool match = false;
    std::size_t next = p;
    if (p < pattern.size()) {
      if (pattern[p] == '*') {
        star = p++;
        mark = n;
        continue;
      }
      if (pattern[p] == '[')
        match = match_set(name[n], pattern, next);
      else
        match = (pattern[next++] == '?') || (pattern[p] == name[n]);
    }
    if (match) {
      ++n;
      p = next;
    } else if (star != std::string::npos) {
      // go back to the last '*' and let it match one more character
      n = ++mark;
      p = star + 1;
    } else {
      return false;
    }
  }
  return pattern.find_first_not_of('*', p) == std::string::npos;
}

/* ----------------------------------------------------------------------
   get sorted list of files and folders matching a pattern with wildcards
------------------------------------------------------------------------- */

std::vector<std::string> platform::glob(const std::string &pattern)
{
  std::error_code ec;
  auto path_exists = [&ec](const std::string &path) {
    // do not follow symbolic links, so that links with a missing target are found, too
    return std::filesystem::exists(std::filesystem::symlink_status(path, ec));
  };
  if (path_exists(pattern)) return {pattern};

  // process pattern one folder level at a time
  std::vector<std::string> matches = {""};
  std::size_t start = 0;
  while (start < pattern.size()) {
    const auto end = std::min(pattern.find_first_of(filepathsep, start), pattern.size());
    const auto next = std::min(pattern.find_first_not_of(filepathsep, end), pattern.size());
    const auto name = pattern.substr(start, end - start);
    const auto separator = pattern.substr(end, next - end);

    std::vector<std::string> found;
    for (const auto &path : matches) {
      if (name.find_first_of("*?[") == std::string::npos) {
        found.emplace_back(path).append(name).append(separator);
      } else {
        // folders that cannot be read have no matches
        std::filesystem::directory_iterator entry(path.empty() ? "." : path, ec), last;
        while (!ec && (entry != last)) {
          const auto candidate = entry->path().filename().string();
          // only a folder can be followed by a separator
          std::error_code no_folder;
          if (match_name(candidate, name) && (separator.empty() || entry->is_directory(no_folder)))
            found.emplace_back(path).append(candidate).append(separator);
          entry.increment(ec);
        }
      }
    }
    matches = std::move(found);
    start = next;
  }

  // names without wildcards were added without checking if they exist
  matches.erase(std::remove_if(matches.begin(), matches.end(),
                               [&](const std::string &path) {
                                 return !path_exists(path);
                               }),
                matches.end());
  std::sort(matches.begin(), matches.end());
  return matches;
}

/* ----------------------------------------------------------------------
   Change current directory
------------------------------------------------------------------------- */

int platform::chdir(const std::string &path)
{
  std::error_code ec;
  std::filesystem::current_path(path, ec);
  return (ec.value() == 0) ? 0 : -1;
}

/* ----------------------------------------------------------------------
   Create a directory. Create entire path if necessary.
------------------------------------------------------------------------- */

int platform::mkdir(const std::string &path)
{
  std::error_code ec;
  std::filesystem::create_directories(path, ec);
  return (ec.value() == 0) ? 0 : -1;
}

/* ----------------------------------------------------------------------
   Delete a directory and its contents recursively
------------------------------------------------------------------------- */

int platform::rmdir(const std::string &path)
{
  return static_cast<int>(std::filesystem::remove_all(path));
}

/* ----------------------------------------------------------------------
   Delete a file
------------------------------------------------------------------------- */

// Linux sets errno to EISDIR when trying to unlink a directory while POSIX says to use EPERM.
// So we fall back on EPERM if EISDIR is not available on the OS.
#if !defined(EISDIR)
#define EISDIR EPERM
#endif

int platform::unlink(const std::string &path)
{
  // set errno so utils::getsyserror() produces a meaningful error message.
  if (std::filesystem::is_directory(path)) {
    errno = EISDIR;
    return -1;
  }
  std::error_code ec;
  bool deleted = std::filesystem::remove(path, ec);
  return (deleted && (ec.value() == 0)) ? 0 : -1;
}

/* ----------------------------------------------------------------------
   Rename a file or folder or move it into an existing folder
------------------------------------------------------------------------- */

int platform::move(const std::string &from, const std::string &to)
{
  // remove trailing separators, so that there always is a file or folder name
  const auto end = from.find_last_not_of(filepathsep);
  const std::filesystem::path source = from.substr(0, (end == std::string::npos) ? 1 : end + 1);

  std::error_code ec;
  std::filesystem::path target = to;
  if (std::filesystem::is_directory(target, ec)) target /= source.filename();
  std::filesystem::rename(source, target, ec);

  // a file on a different file system or drive must be copied and then deleted
  std::error_code ec2;
  if ((ec == std::errc::cross_device_link) && !std::filesystem::is_directory(source, ec2) &&
      !std::filesystem::is_directory(target, ec2)) {
    std::filesystem::copy(source, target,
                          std::filesystem::copy_options::overwrite_existing |
                              std::filesystem::copy_options::copy_symlinks, ec);
    if (!ec) std::filesystem::remove(source, ec);
  }

  // set errno so utils::getsyserror() produces a meaningful error message.
  if (ec) errno = ec.default_error_condition().value();
  return ec ? -1 : 0;
}

/* ----------------------------------------------------------------------
   Get current file stream position
------------------------------------------------------------------------- */

bigint platform::ftell(FILE *fp)
{
#if defined(_WIN32)
  return (bigint)::_ftelli64(fp);
#else
  return (bigint)::ftell(fp);
#endif
}

/* ----------------------------------------------------------------------
   Set current file stream position
------------------------------------------------------------------------- */

int platform::fseek(FILE *fp, bigint pos)
{
#if defined(_WIN32)
  if (pos == platform::END_OF_FILE)
    return ::_fseeki64(fp, 0, SEEK_END);
  else
    return ::_fseeki64(fp, (__int64) pos, SEEK_SET);
#else
  if (pos == platform::END_OF_FILE)
    return ::fseek(fp, 0, SEEK_END);
  else
    return ::fseek(fp, (long) pos, SEEK_SET);
#endif
}

/* ----------------------------------------------------------------------
   Truncate opened file to given length
------------------------------------------------------------------------- */

int platform::ftruncate(FILE *fp, bigint length)
{
#if defined(_WIN32)
  HANDLE h = (HANDLE) _get_osfhandle(_fileno(fp));
  LARGE_INTEGER li_start, li_length;
  li_start.QuadPart = (int64_t) 0;
  li_length.QuadPart = (int64_t) length;
  if (SetFilePointerEx(h, li_start, NULL, FILE_CURRENT) &&
      SetFilePointerEx(h, li_length, NULL, FILE_BEGIN) && SetEndOfFile(h)) {
    return 0;
  } else {
    return 1;
  }
#else
  (void) platform::fseek(fp, length);
  return ::ftruncate(fileno(fp), (off_t) length);
#endif
}

/* ----------------------------------------------------------------------
   open pipe
------------------------------------------------------------------------- */

FILE *platform::popen(const std::string &cmd, const std::string &mode)
{
  FILE *fp = nullptr;
#if defined(_WIN32)
  if (mode == "r")
    fp = ::_popen(cmd.c_str(), "rb");
  else if (mode == "w")
    fp = ::_popen(cmd.c_str(), "wb");
#else
  if (mode == "r")
    fp = ::popen(cmd.c_str(), "r");
  else if (mode == "w")
    fp = ::popen(cmd.c_str(), "w");
#endif
  return fp;
}

/* ----------------------------------------------------------------------
   close pipe
------------------------------------------------------------------------- */

int platform::pclose(FILE *fp)
{
#if defined(_WIN32)
  return ::_pclose(fp);
#else
  return ::pclose(fp);
#endif
}

/* ----------------------------------------------------------------------
   quote file name for use in a command line that is run with popen()
------------------------------------------------------------------------- */

std::string platform::quote_filename(const std::string &file)
{
  // programs interpret names starting with '-' as options and 7z those starting with '@' as lists
  const bool special = !file.empty() && ((file[0] == '-') || (file[0] == '@'));
  const std::string name = special ? "./" + file : file;

#if defined(_WIN32)
  // cmd.exe expands %NAME% even inside of quotes and offers no way to include a quote.
  // a single percent sign is not changed
  int numpercent = 0;
  for (const auto &c : name) {
    if ((c == '"') || (static_cast<unsigned char>(c) < ' ')) return "";
    if (c == '%') ++numpercent;
  }
  if (numpercent > 1) return "";
  return "\"" + name + "\"";
#else
  // inside of single quotes only the single quote itself has a special meaning
  std::string quoted = "'";
  for (const auto &c : name) {
    if (c == '\'')
      quoted += "'\\''";
    else
      quoted += c;
  }
  return quoted + "'";
#endif
}

/* ----------------------------------------------------------------------
   strip off leading part of path, return just the filename
------------------------------------------------------------------------- */

std::string platform::path_basename(const std::string &path)
{
  return std::filesystem::path(path).filename().string();
}

/* ----------------------------------------------------------------------
   Return only the leading part of a path, return just the directory
------------------------------------------------------------------------- */

std::string platform::path_dirname(const std::string &path)
{
  auto dir = std::filesystem::path(path).parent_path().string();
#if defined(WIN32)
  if ((dir == "") || utils::strmatch(dir, "^[a-zA-Z]:$")) return {"."};
#else
  if (dir.empty()) return {"."};
#endif
  else
    return dir;
}

/* ----------------------------------------------------------------------
   join two paths.
   if one of the two is an empty string just return the other unmodified
   if the first string ends in the separator or the second begins with one, trim them
------------------------------------------------------------------------- */

std::string platform::path_join(const std::string &a, const std::string &b)
{
  if (a.empty()) return b;
  if (b.empty()) return a;

  // remove trailing separator(s) in first part. nothing is left if it is the root folder
  const auto last = a.find_last_not_of(platform::filepathsep);
  std::string joined = (last == std::string::npos) ? "" : a.substr(0, last + 1);

  // skip over leading separator(s) in second part
  std::size_t skip = 0;
  while (b.find_first_of(platform::filepathsep, skip) == skip) ++skip;

  // combine and return
  joined += platform::filepathsep[0] + b.substr(skip);
  return joined;
}

/* ----------------------------------------------------------------------
   try to open file for reading to prove if it exists and is accessible
------------------------------------------------------------------------- */

bool platform::file_is_readable(const std::string &path)
{
  SafeFilePtr fp = fopen(path.c_str(), "r");
  if (fp) return true;
  return false;
}

/* ----------------------------------------------------------------------
   try to open file for writing to prove if it can be written to
------------------------------------------------------------------------- */

bool platform::file_is_writable(const std::string &path)
{
  // if the file exists, try to append and don't delete

  SafeFilePtr fp;
  if (file_is_readable(path)) {
    fp = fopen(path.c_str(), "a");
    if (fp) return true;
  } else {
    fp = fopen(path.c_str(), "w");
    if (fp) {
      fp = nullptr;
      unlink(path);
      return true;
    }
  }
  return false;
}

/* ----------------------------------------------------------------------
   check if path is a regular file that can be executed
------------------------------------------------------------------------- */

bool platform::file_is_executable(const std::string &path)
{
  std::error_code ec;
  if (!std::filesystem::is_regular_file(path, ec)) return false;
#if defined(_WIN32)
  // Windows has no execute permission, so check for known file name extensions
  const auto ext = utils::lowercase(std::filesystem::path(path).extension().string());
  return (ext == ".exe") || (ext == ".com") || (ext == ".bat") || (ext == ".cmd");
#else
  return access(path.c_str(), X_OK) == 0;
#endif
}

/* ----------------------------------------------------------------------
   read first line of file to see if it is a redirect file of a git checkout
   on a file system without symlinks
------------------------------------------------------------------------- */

std::string platform::file_redirect(const std::string &path)
{
#if defined(_WIN32)
  // read the first (and only) line and see if it is a valid path.  As for a symbolic link,
  // a relative path is relative to the folder of the redirect file; it is also tried
  // relative to the current working directory, where both are the same for files in it.
  SafeFilePtr fp = fopen(path.c_str(), "r");
  if (fp) {
    char buffer[1024];
    if (fgets(buffer, 1024, fp)) {
      auto target = utils::trim(buffer);
      if (!target.empty()) {
        if (!std::filesystem::path(target).is_absolute()) {
          auto relative = platform::path_join(platform::path_dirname(path), target);
          if (platform::file_is_readable(relative)) return relative;
        }
        if (platform::file_is_readable(target)) return target;
      }
    }
  }
#endif
  return path;
}

/* ----------------------------------------------------------------------
   get file modification time since initial time stamp
------------------------------------------------------------------------- */
double platform::file_write_time(const std::string &path)
{
  auto timediff = std::filesystem::last_write_time(path) - initial_file_time;
  return std::chrono::duration<double>(timediff).count();
}

/* ----------------------------------------------------------------------
   determine available disk space, if supported. Return -1 if not.
------------------------------------------------------------------------- */

double platform::disk_free(const std::string &path)
{
  double bytes_free = -1.0;

#if defined(__linux__) || defined(__APPLE__) || defined(__FreeBSD__) || defined(__DragonFly__) || \
    defined(__OpenBSD__) || defined(__NetBSD__)
  struct statvfs fs;

  if (!path.empty()) {
    int rv = statvfs(path.c_str(), &fs);
    if (rv == 0) {
#if defined(__linux__)
      bytes_free = fs.f_bavail * fs.f_bsize;
#elif defined(__APPLE__) || defined(__FreeBSD__) || defined(__DragonFly__) || \
    defined(__OpenBSD__) || defined(__NetBSD__)
      bytes_free = fs.f_bavail * fs.f_frsize;
#endif
    }
  }
#elif defined(_WIN32)
  uint64_t is_free = 0;
  if (GetDiskFreeSpaceEx(path.c_str(), (PULARGE_INTEGER) &is_free, nullptr, nullptr))
    bytes_free = is_free;
#endif
  return bytes_free;
}

/* ----------------------------------------------------------------------
   check if filename has a known compression extension
------------------------------------------------------------------------- */

bool platform::has_compress_extension(const std::string &file)
{
  return find_compress_type(file).style != ::compress_info::NONE;
}

/* ----------------------------------------------------------------------
   open pipe to read a compressed file
------------------------------------------------------------------------- */

FILE *platform::compressed_read(const std::string &file)
{
  FILE *fp = nullptr;

  const auto &compress = find_compress_type(file);
  if (compress.style == ::compress_info::NONE) return nullptr;

  // make certain the file exists and is readable

  std::error_code ec;
  if (!std::filesystem::exists(file, ec)) {
    errno = ENOENT;
    return nullptr;
  }
  if (!file_is_readable(file)) {
    errno = EPERM;
    return nullptr;
  }

  const auto quoted = quote_filename(file);
  if (quoted.empty()) {
    errno = EINVAL;
    return nullptr;
  }

  if (!find_exe_path(compress.command).empty())
    fp = popen(compress.command + compress.uncompressflags + quoted, "r");
  return fp;
}

/* ----------------------------------------------------------------------
   open pipe to write a compressed file
------------------------------------------------------------------------- */

FILE *platform::compressed_write(const std::string &file)
{
  FILE *fp = nullptr;

  const auto &compress = find_compress_type(file);
  if (compress.style == ::compress_info::NONE) return nullptr;

  const auto quoted = quote_filename(file);
  if (quoted.empty()) {
    errno = EINVAL;
    return nullptr;
  }
  if (!file_is_writable(file)) return nullptr;

  if (!find_exe_path(compress.command).empty()) {
    // explicitly delete existing files for compatibility with commands that cannot write to stdout
    // and thus we don't use redirection to a file, but provide the file name as argument directly.
    // this can result in failure or inclusion of the same filename multiple times with out deleting
    if (file_is_readable(file)) unlink(file);
    fp = popen(compress.command + compress.compressflags + quoted, "w");
  }
  return fp;
}

/* ----------------------------------------------------------------------
   explain why opening a pipe to a compressed file failed
------------------------------------------------------------------------- */

std::string platform::compressed_open_error(const std::string &file)
{
  // get system error first, since searching for the program may change errno
  auto syserror = utils::getsyserror();
  const auto &compress = find_compress_type(file);
  if ((compress.style != ::compress_info::NONE) && find_exe_path(compress.command).empty())
    return fmt::format("Program '{}' required for '.{}' files was not found in any folder listed "
                       "in the PATH environment variable",
                       compress.command, compress.extension);
  if ((compress.style != ::compress_info::NONE) && quote_filename(file).empty())
    return "Names of compressed files must not contain double quotes, control characters, or more "
           "than one percent sign on Windows";
  return syserror;
}

/* ---------------------------------------------------------------------- */
