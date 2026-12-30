.. raw:: latex

    \clearpage

Optional build settings
=======================

LAMMPS can be built with several optional settings.  Each subsection
explains how to do this for building both with CMake and make.

.. contents::
   :local:
   :depth: 1

----------

++17 standard compliance
C++17 standard compliance when building all of LAMMPS
-----------------------------------------------------

.. versionchanged:: 10Sep2025

A C++17 standard compatible compiler is currently the minimum
requirement for compiling LAMMPS.  LAMMPS version 22 July 2025 is the
last version compatible with the C++11 standard for the core code and
most packages. Most currently used C++ compilers are compatible with
C++17, but some older ones may need extra flags to enable C++17
compliance.

.. code-block:: make

   CCFLAGS = -g -O3 -std=c++17

Individual packages may require compliance with a later C++ standard
like C++20.  These requirements will be documented with the
:doc:`individual packages <Packages_details>`.

----------

.. _fft:

FFT library
-----------

When the KSPACE package is included in a LAMMPS build, the
:doc:`kspace_style pppm or esp <kspace_style>` commands and their
variants perform 3d FFTs which require use of an FFT library to compute
1d FFTs.  The `KISS FFT library
<https://github.com/mborgerding/kissfft>`_ is included with LAMMPS, but
other libraries can be faster.  LAMMPS can use them if they are
available on your system.

.. versionadded:: 7Feb2024

Alternatively, LAMMPS can use the `heFFTe
<https://icl-utk-edu.github.io/heffte/>`_ library for the MPI
communication algorithms, which comes with many optimizations for
special cases, e.g. leveraging available 2D and 3D FFTs in the back end
libraries and better pipelining for packing and communication.

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D FFT=value              # FFTW3 or MKL or NVPL or KISS,
                                   # default is FFTW3 if found, else KISS
         -D FFT_KOKKOS=value       # FFTW3 or MKL or NVPL or KISS or CUFFT
                                   # or HIPFFT or MKL_GPU, default is KISS
         -D FFT_SINGLE=value       # on or off (default), off = double precision
         -D FFT_PACK=value         # array (default) or pointer or memcpy
         -D FFT_USE_HEFFTE=value   # on or off (default), on links to heFFTe
         -D FFT_KISS_THREADS=value # on or off (default), on = use OpenMP threads
                                   # with KISS FFT
         -D FFT_KISS_SIMD=value    # on or off (default), on = compute several
                                   # 1d FFTs at once with vector instructions
                                   # with KISS FFT

      .. note::

         When the Kokkos variant of a package is compiled and selected at run time,
         the FFT library selected by the ``FFT_KOKKOS`` variable applies. Otherwise,
         the FFT library selected by the FFT variable applies.
         The same FFT settings apply to both. ``FFT_KOKKOS`` must be compatible with the
         Kokkos back end - for example, when using the CUDA back end of Kokkos,
         you must use either ``CUFFT`` or ``KISS``.

      Usually these settings are all that is needed.  If FFTW3 is
      selected, then CMake will try to detect, if threaded FFTW
      libraries are available and enable them by default.  This setting
      is independent of whether OpenMP threads are enabled and a package
      like KOKKOS or OPENMP is used.  If CMake cannot detect the FFT
      library, you can set these variables to assist:

      .. code-block:: bash

         -D FFTW3_INCLUDE_DIR=path   # path to FFTW3 include files
         -D FFTW3_LIBRARY=path       # path to FFTW3 libraries
         -D FFTW3_OMP_LIBRARY=path   # path to FFTW3 OpenMP wrapper libraries
         -D FFT_FFTW_THREADS=on      # enable using OpenMP threaded FFTW3 libraries
         -D MKL_INCLUDE_DIR=path     # ditto for Intel MKL library
         -D FFT_MKL_THREADS=on       # enable using threaded FFTs with MKL libraries
         -D MKL_LIBRARY=path         # path to MKL libraries
         -D FFT_HEFFTE_BACKEND=value # FFTW or MKL or empty/undefined for the stock
                                     # heFFTe back end
         -D Heffte_ROOT=path         # path to an existing heFFTe installation
         -D nvpl_fft_INCLUDE_DIR=path # path to NVPL FFT include files
         -D nvpl_fft_LIBRARY_DIR=path # path to NVPL FFT libraries

      .. note::

         heFFTe comes with a builtin (= stock) back end for FFTs, i.e. a
         default internal FFT implementation; however, this stock back
         end is intended for testing purposes only and is not optimized
         for production runs.


   .. tab:: Traditional make

      To change the FFT library to be used and its options, you have to edit
      your machine Makefile. Below are examples how the makefile variables
      could be changed.

      .. code-block:: make

         FFT_INC = -DFFT_<NAME>        # where <NAME> is KISS (default), FFTW3,
                                       # FFTW (same as FFTW3), NVPL, or MKL
         FFT_INC = -DFFT_KOKKOS_<NAME> # where <NAME> is KISS (default), FFTW3,
                                       # FFTW (same as FFTW3), NVPL, MKL, CUFFT,
                                       # HIPFFT, or MKL_GPU
         FFT_INC = -DFFT_SINGLE       # do not specify for double precision
         FFT_INC = -DFFT_FFTW_THREADS # enable using threaded FFTW3 libraries
         FFT_INC = -DFFT_MKL_THREADS  # enable using threaded FFTs with MKL libraries
         FFT_INC = -DFFT_KISS_THREADS # enable using OpenMP threads with KISS FFT
         FFT_INC = -DFFT_KISS_SIMD    # enable vector instructions with KISS FFT
         FFT_INC = -DFFT_PACK_ARRAY   # or -DFFT_PACK_POINTER or -DFFT_PACK_MEMCPY
                                      # default is FFT_PACK_ARRAY if not specified

      .. code-block:: make

         FFT_INC =  -I/usr/local/include
         FFT_PATH = -L/usr/local/lib

         # hipFFT either precision
         FFT_LIB =  -lhipfft

         # cuFFT either precision
         FFT_LIB =  -lcufft

         # MKL_GPU either precision
         FFT_LIB = -lmkl_sycl_dft -lmkl_intel_ilp64 -lmkl_tbb_thread -lmkl_core -ltbb

         # FFTW3 double precision
         FFT_LIB =  -lfftw3

         # FFTW3 double precision with threads (needs -DFFT_FFTW_THREADS)
         FFT_LIB =  -lfftw3 -lfftw3_omp

         # FFTW3 single precision
         FFT_LIB =  -lfftw3 -lfftw3f

         # serial MKL with Intel compiler
         FFT_LIB =  -lmkl_intel_lp64 -lmkl_sequential -lmkl_core

         # serial MKL with GNU compiler
         FFT_LIB =  -lmkl_gf_lp64 -lmkl_sequential -lmkl_core

         # threaded MKL with Intel compiler
         FFT_LIB =  -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core

         # threaded MKL with GNU compiler
         FFT_LIB =  -lmkl_gf_lp64 -lmkl_gnu_thread -lmkl_core

         # MKL with automatic runtime selection of interface libs
         FFT_LIB =  -lmkl_rt

         # threaded NVPL FFT
         FFT_LIB =  -lnvpl_fftw


      As with CMake, you do not need to set paths in ``FFT_INC`` or
      ``FFT_PATH``, if the compiler can find the FFT header and library
      files in its default search path.  You must specify ``FFT_LIB``
      with the appropriate FFT libraries to include in the link.

      Traditional make can also link to heFFTe using an existing installation

      .. code-block:: make

         include <path-to-heffte-installation>/share/heffte/HeffteMakefile.in
         FFT_INC = -DFFT_HEFFTE -DFFT_HEFFTE_FFTW $(heffte_include)
         FFT_PATH =
         FFT_LIB = $(heffte_link) $(heffte_libs)

      The heFFTe install path will contain ``HeffteMakefile.in``.
      which will define the ``heffte_`` include variables needed to link to heFFTe from
      an external project using traditional make.
      The ``-DFFT_HEFFTE`` is required to switch to using heFFTe, while the optional ``-DFFT_HEFFTE_FFTW``
      selects the desired heFFTe back end, e.g., ``-DFFT_HEFFTE_FFTW`` or ``-DFFT_HEFFTE_MKL``,
      omitting the variable will default to the `stock` back end.
      The heFFTe `stock` back end is intended to be used for testing and debugging,
      but is not performance optimized for large scale production runs.

The `KISS FFT library <https://github.com/mborgerding/kissfft>`_ is
included in the LAMMPS distribution.  It is portable across all
platforms.  Depending on the size of the FFTs and the number of
processors used, the other libraries listed here can be faster.

.. versionadded:: 30Dec2026

Two optional settings can make KISS FFT faster.  With the
``FFT_KISS_THREADS`` setting, the 1d FFTs and the rearrangement of the
data between them are distributed across OpenMP threads.  This requires that LAMMPS is compiled with OpenMP support, and
the number of threads is set with the ``OMP_NUM_THREADS`` environment
variable or the :doc:`package omp <package>` command, as for the OPENMP
package.  With the ``FFT_KISS_SIMD`` setting, several 1d FFTs are
computed at the same time with vector (SIMD) instructions of the CPU.
This requires a GCC, Clang, or Intel oneAPI compiler.  How many 1d FFTs
are computed at once depends on the vector instructions the compiler is
allowed to use.  For x86_64 CPUs these are SSE2 instructions by
default, which process two double precision numbers at once.  The
``gcc-opt.cmake`` and ``clang-opt.cmake`` presets (see :doc:`Compiler
optimization <Speed_compiler>`) enable the AVX2 instructions, which
process four double precision numbers at once.  With single precision
FFTs (see below), these instructions process twice as many numbers, so
four (SSE2) or eight (AVX2) 1d FFTs are computed at once.  The two
settings do not apply to the KOKKOS package: with KISS FFT, it always
distributes the 1d FFTs across the threads of its back end (or computes
them on the GPU).

However, note that long-range Coulombics are only a portion of the
per-timestep CPU cost, FFTs are only a portion of long-range Coulombics,
and 1d FFTs are only a portion of the FFT cost (parallel communication
can be costly).  A breakdown of these timings is printed to the screen
at the end of a run when using the :doc:`kspace_style pppm
<kspace_style>` command. The :doc:`Screen and logfile output
<Run_output>` page gives more details.  A more detailed (and time
consuming) report of the FFT performance is generated with the
:doc:`kspace_modify fftbench yes <kspace_modify>` command.

FFTW is a fast, portable FFT library that should also work on any
platform and can be faster than the KISS FFT library.  You can download
it from `www.fftw.org <https://www.fftw.org>`_.  LAMMPS requires version
3.X; the legacy version 2.1.X is no longer supported.

Building FFTW for your box should be as simple as ``./configure; make;
make install``.  The install command typically requires root privileges
(e.g. invoke it via sudo), unless you specify a local directory with
the ``--prefix`` option of configure.  Type ``./configure --help`` to see
various options.

The Intel MKL math library is part of the Intel compiler suite.  It
can be used with the Intel or GNU compiler (see the ``FFT_LIB`` setting
above).

The NVIDIA Performance Libraries (NVPL) FFT library is optimized for NVIDIA
Grace Armv9.0 architecture. You can download it from https://docs.nvidia.com/nvpl/

The cuFFT and hipFFT FFT libraries are packaged with NVIDIA's CUDA and
AMD's HIP installations, respectively. These FFT libraries require the
Kokkos acceleration package to be enabled and the Kokkos back end to be
GPU-resident (i.e., HIP or CUDA). Similarly, GPU offload of FFTs on
Intel GPUs with oneMKL currently requires the Kokkos acceleration
package to be enabled with the SYCL back end.

Performing 3d FFTs in parallel can be time-consuming due to data access
and required communication.  This cost can be reduced by performing
single-precision FFTs instead of double precision.  Single precision
means the real and imaginary parts of a complex datum are 4-byte floats.
Double precision means they are 8-byte doubles.  Note that Fourier
transform and related PPPM operations are somewhat less sensitive to
floating point truncation errors, and thus the resulting error is
generally less than the difference in precision. Using the
``-DFFT_SINGLE`` setting trades off a little accuracy for reduced memory
use and parallel communication costs for transposing 3d FFT data.

When using ``-DFFT_SINGLE`` with FFTW3, you may need to ensure that
the FFTW3 installation includes support for single-precision.

When compiling FFTW3 from source, you can do the following, which should
produce the additional libraries ``libfftw3f.a`` and ``libfftw3f.so``\ .

.. code-block:: bash

   make clean
   ./configure --enable-single; make; make install

Performing 3d FFTs requires communication to transpose the 3d FFT
grid.  The data packing/unpacking for this can be done in one of 3
modes (ARRAY, POINTER, MEMCPY) as set by the ``FFT_PACK`` syntax above.
Depending on the machine, the size of the FFT grid, the number of
processors used, one option may be slightly faster.  The default is
ARRAY mode.

When using ``-DFFT_HEFFTE`` CMake will first look for an existing
install with hints provided by ``-DHeffte_ROOT``, as recommended by the
CMake standard and note that the name is case sensitive. If CMake cannot
find a heFFTe installation with the correct back end (e.g., FFTW or
MKL), it will attempt to download and build the library automatically.
In this case, LAMMPS CMake will also accept all heFFTe specific
variables listed in the `heFFTe documentation
<https://icl-utk-edu.github.io/heffte/md_doxygen_installation.html>`_
and those variables will be passed into the heFFTe build.

----------

.. raw:: latex

    \clearpage

.. _size:

Size of LAMMPS integer types and size limits
--------------------------------------------

LAMMPS uses a few custom integer data types, which can be defined as
either 4-byte (= 32-bit) or 8-byte (= 64-bit) integers at compile time.
This has an impact on the size of a system that can be simulated, or how
large counters can become before "rolling over".  The default setting of
"smallbig" is almost always adequate.

.. tabs::

   .. tab:: CMake build

      With CMake the choice of integer types is made via setting a
      variable during configuration.

      .. code-block:: bash

         -D LAMMPS_SIZES=value   # smallbig (default) or bigbig

      If the variable is not set explicitly, "smallbig" is used.

   .. tab:: Traditional build

      If you want a setting different from the default, you need to edit the
      ``LMP_INC`` variable setting your machine Makefile.

      .. code-block:: make

         LMP_INC = -DLAMMPS_SMALLBIG    # or -DLAMMPS_BIGBIG

      The default setting is ``-DLAMMPS_SMALLBIG`` if nothing is specified

LAMMPS system size restrictions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 27 36 37
   :align: center

   * -
     - smallbig
     - bigbig
   * - Total atom count
     - :math:`2^{63}` atoms (= :math:`9.223 \cdot 10^{18}`)
     - :math:`2^{63}` atoms (= :math:`9.223 \cdot 10^{18}`)
   * - Total timesteps
     - :math:`2^{63}` steps (= :math:`9.223 \cdot 10^{18}`)
     - :math:`2^{63}` steps (= :math:`9.223 \cdot 10^{18}`)
   * - Atom ID values
     - :math:`1 \le i \le 2^{31} (= 2.147 \cdot 10^9)`
     - :math:`1 \le i \le 2^{63} (= 9.223 \cdot 10^{18})`
   * - Image flag values
     - :math:`-512 \le i \le 511`
     - :math:`- 1\,048\,576 \le i \le 1\,048\,575`

The "bigbig" setting increases the size of image flags and atom IDs over
the default "smallbig" setting.

These are limits for the core of the LAMMPS code, specific features or
some styles may impose additional limits.  Also, there are limitations
when using the library interface where some functions with known issues
have been replaced by dummy calls printing a corresponding error message
rather than crashing randomly or corrupting data.

Atom IDs are not required for atomic systems which do not store bond
topology information, though IDs are enabled by default.  The
:doc:`atom_modify id no <atom_modify>` command will turn them off.  Atom
IDs are required for molecular systems with bond topology (bonds,
angles, dihedrals, etc).  Similarly, some force or compute or fix styles
require atom IDs.  Thus, if you model a molecular system or use one of
those styles with more than 2 billion atoms, you need the "bigbig"
setting.

Regardless of the total system size limits, the maximum number of atoms
per MPI rank (local + ghost atoms) is limited to 2 billion for atomic
systems and 500 million for systems with bonds (the additional
restriction is due to using the 2 upper bits of the local atom index
in neighbor lists for storing special bonds info).

Image flags store 3 values per atom in a single integer, which count the
number of times an atom has moved through the periodic box in each
dimension.  See the :doc:`dump <dump>` manual page for a discussion.  If
an atom moves through the periodic box more than this limit, the value
will "roll over", e.g. from 511 to -512, which can cause diagnostics
like the mean-squared displacement, as calculated by the :doc:`compute
msd <compute_msd>` command, to be faulty.

Also note that the GPU package requires its lib/gpu library to be
compiled with the same size setting, or the link will fail.  The CMake
build does this automatically.

----------

.. _gzip:

Read or write compressed files
-----------------------------------------

.. versionchanged:: 11Feb2026

   Added support for ``brotli`` and ``7-zip``

.. versionchanged:: 13Nov2026

Support for compressed files no longer needs to be enabled at compile
time; the CMake option ``WITH_GZIP`` and the define ``-DLAMMPS_GZIP``
were removed.

Large files can be read or written with compression by ``gzip`` or
similar tools by several LAMMPS commands, including :doc:`read_data
<read_data>`, :doc:`write_data <write_data>`, :doc:`rerun <rerun>`,
:doc:`dump <dump>`, and :doc:`write_dump <write_dump>`.  Supported
compression tools and algorithms are currently ``gzip``, ``bzip2``,
``zstd``, ``xz``, ``lz4``, ``lzma`` (via xz), ``brotli``, and ``7-zip
(via 7z)``.  LAMMPS checks at runtime, which compression commands are
available and adjusts the check for supported suffixes accordingly.  The
list of available compression formats and suffixes is shown when running
LAMMPS with the :doc:`-help or -h command_line flag <Run_options>`.

.. versionchanged:: 30Dec2026

The names of compressed files may contain blanks and other special
characters, for example "$", and are used exactly as given.  On Windows,
the names must not contain double quotes, control characters, or more
than one percent sign.

This feature requires that your operating system fully supports the
"popen()" function in the standard runtime library and that a ``gzip``
or other executable can be found by LAMMPS in the standard search path
during a run.

.. note::

   On clusters with high-speed networks, using the "fork()" library call
   (required by "popen()") can interfere with the fast communication
   library and lead to simulations using compressed output or input to
   hang or crash. For selected operations, compressed file I/O is also
   available using a compression library instead, which is what the
   :ref:`COMPRESS package <PKG-COMPRESS>` provides.

--------------------------------------------------

.. _libcurl:

Support for downloading files from the input
--------------------------------------------

.. versionadded:: 29Aug2024

The :doc:`geturl command <geturl>` command uses the `the libcurl library
<https://curl.se/libcurl/>`_ to download files.  This requires that
LAMMPS is compiled accordingly which needs the following settings:

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D WITH_CURL=value      # on or off
                                 # default = yes if CMake finds CURL development files, else no

      Usually these settings are all that is needed.  If CMake cannot
      find the graphics header, library, executable files, you can set
      these variables:

      .. code-block:: bash

         -D CURL_INCLUDE_DIR=path    # path to folder which contains curl.h header file
         -D CURL_LIBRARY=path        # path to libcurls.a (.so) file

   .. tab:: Traditional make

      .. code-block:: make

         LMP_INC = -DLAMMPS_CURL  <other LMP_INC settings>

         CURL_INC = -I/usr/local/include   # path to curl folder with curl.h
         CURL_PATH = -L/usr/lib            # paths to libcurl.a(.so) if make cannot find it
         CURL_LIB = -lcurl                 # library names

      As with CMake, you do not need to set ``CURL_INC`` or ``CURL_PATH``,
      if make can find the libcurl header and library files in their
      default system locations.  You must specify ``CURL_LIB`` with a
      paths or linker flags to link to libcurl.

----------

Prevent download of large potential files
-----------------------------------------

.. versionadded:: 8Feb2023

LAMMPS bundles a selection of potential files in the ``potentials``
folder as examples of how those kinds of potential files look like and
for use with the provided input examples in the ``examples`` tree.  To
keep the size of the distributed LAMMPS source package small, very large
potential files (> 5 MBytes) are not bundled, but only downloaded on
demand when the :doc:`corresponding package <Packages>` is
installed.  This automatic download can be prevented when :doc:`building
LAMMPS with CMake <Build_cmake>` by adding the setting `-D
DOWNLOAD_POTENTIALS=off` when configuring.

----------

Memory allocation alignment
---------------------------

This setting enables the use of the ``posix_memalign()`` call instead of
``malloc()`` when LAMMPS allocates large chunks of memory.  Vector
instructions on CPUs may become more efficient, if dynamically allocated
memory is aligned on larger-than-default byte boundaries.  On most
current operating systems, the ``malloc()`` implementation returns
pointers that are aligned to 16-byte boundaries. Using SSE vector
instructions efficiently, however, requires memory blocks being aligned
on 64-byte boundaries.

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D LAMMPS_MEMALIGN=value            # 0, 8, 16, 32, 64 (default)

      Use a ``LAMMPS_MEMALIGN`` value of 0 to disable using
      ``posix_memalign()`` and revert to using the ``malloc()`` C-library
      function instead.  When compiling LAMMPS for Windows systems,
      ``malloc()`` will always be used and this setting is ignored.

   .. tab:: Traditional make

      .. code-block:: make

         LMP_INC = -DLAMMPS_MEMALIGN=value   # 8, 16, 32, 64

      Do not set ``-DLAMMPS_MEMALIGN``, if you want to have memory
      allocated with the ``malloc()`` function call
      instead. ``-DLAMMPS_MEMALIGN`` **cannot** be used on Windows, as
      Windows different function calls with different semantics for
      allocating aligned memory, that are not compatible with how LAMMPS
      manages its dynamical memory.

----------

Workaround for long long integers
---------------------------------

If your system or MPI version does not recognize "long long" data
types, the following setting will be needed.  It converts "long long"
to a "long" data type, which should be the desired 8-byte integer on
those systems:

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D LAMMPS_LONGLONG_TO_LONG=value     # on or off (default)

   .. tab:: Traditional make

      .. code-block:: make

         LMP_INC = -DLAMMPS_LONGLONG_TO_LONG  <other LMP_INC settings>

----------

.. _exceptions:

Exception handling when using LAMMPS as a library
Exception handling when using LAMMPS as a library to capture errors
-------------------------------------------------------------------

LAMMPS errors do not kill the calling code, but throw an exception.  In
the C-library interface, the call stack is unwound and control returns
to the caller, e.g. to Python or a code that is coupled to LAMMPS. The
error status can then be queried.  When using C++ directly, the calling
code **must be** set up to **catch** exceptions thrown from within
LAMMPS.  This is particularly necessary when running in parallel, since
a ``LAMMPSAbortException`` may only be thrown on a single MPI rank and
thus can lead to the calculation stalling.

.. note::

   When LAMMPS is running in parallel, it is not always possible to
   cleanly recover from an exception since not all parallel ranks may
   throw an exception and thus other MPI ranks may get stuck waiting for
   messages from the ones with errors.
