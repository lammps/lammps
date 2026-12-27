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

/* ----------------------------------------------------------------------
   Contributing authors:  Axel Kohlmeyer (Temple U),
------------------------------------------------------------------------- */

#include "geturl.h"

#include "comm.h"
#include "error.h"
#include "safe_pointers.h"

#include <cstring>

#if defined(LAMMPS_CURL)
#include <curl/curl.h>
#endif

using namespace LAMMPS_NS;

/* ---------------------------------------------------------------------- */

void GetURL::command(int narg, char **arg)
{
#if !defined(LAMMPS_CURL)
  (void) narg;
  (void) arg;
  error->all(FLERR, "LAMMPS has not been compiled with libcurl support");
#else
  if (narg < 1) utils::missing_cmd_args(FLERR, "geturl", error);
  int verify = 1;
  int overwrite = 1;
  int verbose = 0;
  int timeout = 300;

  // process arguments

  std::string url = arg[0];

  // sanity check

  if (url.find("://") == std::string::npos)
    error->all(FLERR, Error::ARGZERO, "URL '{}' is not a supported URL", url);

  std::string output;
  int iarg = 1;
  while (iarg < narg) {
    if (strcmp(arg[iarg], "output") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "geturl output", error);
      output = arg[iarg + 1];
      ++iarg;
    } else if (strcmp(arg[iarg], "overwrite") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "geturl overwrite", error);
      overwrite = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      ++iarg;
    } else if (strcmp(arg[iarg], "timeout") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "geturl timeout", error);
      timeout = utils::inumeric(FLERR, arg[iarg + 1], false, lmp);
      if (timeout < 0) error->all(FLERR, iarg + 1, "Invalid timeout {} for geturl", timeout);
      ++iarg;
    } else if (strcmp(arg[iarg], "verify") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "geturl verify", error);
      verify = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      ++iarg;
    } else if (strcmp(arg[iarg], "verbose") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "geturl verbose", error);
      verbose = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      ++iarg;
    } else {
      error->all(FLERR, iarg, "Unknown geturl keyword: {}", arg[iarg]);
    }
    ++iarg;
  }

  // try to determine output file name from URL if not explicitly given
  if (output.empty()) {
    // a trailing forward slash represents an index page
    if (url.back() == '/') {
      output = "index.html";
    } else {
      auto pos = url.find_last_of('/');
      // no forward slash except for the '://' at the beginning is a bare domain URL
      if (pos < 8) {
        output = "index.html";
      } else {
        output = url.substr(pos + 1);
      }
    }
  }

  if (output.empty())
    error->all(FLERR, Error::ARGZERO,
               "Cannot determine output file name from URL '{}' and 'output' is not used", url);

  // only download files from rank 0

  if (comm->me != 0) return;

  if (!overwrite && platform::file_is_readable(output)) return;

  // open output file for writing

  SafeFilePtr out = fopen(output.c_str(), "wb");
  if (!out)
    error->one(FLERR, "Cannot open output file {} for writing: {}", output, utils::getsyserror());

  // initialize curl and perform download

  CURL *curl;
  curl_global_init(CURL_GLOBAL_DEFAULT);
  curl = curl_easy_init();
  if (curl) {
    (void) curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    (void) curl_easy_setopt(curl, CURLOPT_WRITEDATA, (void *) out);
    (void) curl_easy_setopt(curl, CURLOPT_FILETIME, 1L);
    (void) curl_easy_setopt(curl, CURLOPT_FAILONERROR, 1L);
    (void) curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 30L);
    (void) curl_easy_setopt(curl, CURLOPT_TIMEOUT, timeout);

    if (verbose && screen) {
      (void) curl_easy_setopt(curl, CURLOPT_VERBOSE, 1L);
      (void) curl_easy_setopt(curl, CURLOPT_STDERR, (void *) screen);
    }
    if (!verify) {
      (void) curl_easy_setopt(curl, CURLOPT_SSL_VERIFYPEER, 0L);
      (void) curl_easy_setopt(curl, CURLOPT_SSL_VERIFYHOST, 0L);
    }
    auto res = curl_easy_perform(curl);
    if (res != CURLE_OK) {
      long response = 0L;
      curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &response);
      error->one(FLERR, Error::NOLASTLINE, "Download of {} failed with: {} {}", output,
                 curl_easy_strerror(res), response);
    }
    curl_easy_cleanup(curl);
  }
  curl_global_cleanup();
#endif
}
