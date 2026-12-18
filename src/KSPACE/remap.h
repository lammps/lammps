/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#include <mpi.h>

#include "lmpfftsettings.h"

// details of how to do a 3d remap

struct remap_plan_3d {
  remap_plan_3d(int, int);
  ~remap_plan_3d();

  remap_plan_3d() = delete;
  remap_plan_3d(const remap_plan_3d &) = delete;
  remap_plan_3d(remap_plan_3d &&) = delete;
  remap_plan_3d &operator=(const remap_plan_3d &) = delete;
  remap_plan_3d &operator=(remap_plan_3d &&) = delete;

  FFT_SCALAR *sendbuf;    // buffer for MPI sends
  FFT_SCALAR *scratch;    // scratch buffer for MPI recvs
  void (*pack)(FFT_SCALAR *, FFT_SCALAR *, struct pack_plan_3d *);
  // which pack function to use
  void (*unpack)(FFT_SCALAR *, FFT_SCALAR *, struct pack_plan_3d *);
  // which unpack function to use
  int *send_offset;                   // extraction loc for each send
  int *send_size;                     // size of each send message
  int *send_proc;                     // proc to send each message to
  int *send_bufloc;                   // if usenonblocking, offset in send buf for each isend
  MPI_Request *isend_reqs;            // MPI request for each posted isend
  struct pack_plan_3d *packplan;      // pack plan for each send message
  int *recv_offset;                   // insertion loc for each recv
  int *recv_size;                     // size of each recv message
  int *recv_proc;                     // proc to recv each message from
  int *recv_bufloc;                   // offset in scratch buf for each recv
  MPI_Request *request;               // MPI request for each posted recv
  struct pack_plan_3d *unpackplan;    // unpack plan for each recv message
  int nrecv;                          // # of recvs from other procs
  int nsend;                          // # of sends to other procs
  int self;                           // whether I send/recv with myself
  int memory;                         // user provides scratch space or not
  int permute;                        // permutation of the indices on output (0, 1, or 2)
  MPI_Comm comm;                      // group of procs performing remap
  int usecollective;                  // use collective or point-to-point MPI
  int usenonblocking;                 // if using point-to-point MPI, use MPI_Isend
  int commringlen;                    // length of commringlist
  int *commringlist;                  // ranks on communication ring of this plan
  int *sendcnts;                      // # of elements in send buffer for each rank
  int *rcvcnts;                       // # of elements in recv buffer for each rank
  int *sdispls;                       // extraction location in send buffer for each rank
  int *rdispls;                       // extraction location in recv buffer for each rank
  int selfcommringloc;                // self rank's index in commringlist
  int selfnsendloc;                   // self rank's index in send lists
  int selfnrecvloc;                   // self rank's index in recv lists
};

// collision between 2 regions

struct extent_3d {
  int ilo, ihi, isize;
  int jlo, jhi, jsize;
  int klo, khi, ksize;
};

// function prototypes

void remap_3d(FFT_SCALAR *, FFT_SCALAR *, FFT_SCALAR *, remap_plan_3d *);
remap_plan_3d *remap_3d_create_plan(MPI_Comm, int, int, int, int, int, int, int, int, int,
                                           int, int, int, int, int, int, int, int, int);
void remap_3d_destroy_plan(remap_plan_3d *);
int remap_3d_collide(extent_3d *, extent_3d *, extent_3d *);
