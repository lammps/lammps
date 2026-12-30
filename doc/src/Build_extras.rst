Packages with extra build options
=================================

When building with some packages, additional steps may be required,
in addition to

.. list-table::
   :align: center
   :header-rows: 1
   :widths: 50 50
   :width: 80%

   * - CMake build
     - Traditional make
   * - .. code-block:: bash

          cmake -S cmake -B build -D PKG_NAME=on

     - .. code-block:: bash

          make yes-name

as described on the :doc:`Build_package <Build_package>` page.

For a CMake build there may be additional optional or required
variables to set.

.. versionchanged:: 10Sep2025

The traditional build system with GNU make no longer supports packages
that require extra steps in the ``lammps/lib`` directory.

This is the list of packages that may require additional steps.

.. this list must be kept in sync with its counterpart in Build_package.rst
.. table_from_list::
   :columns: 6

   * :ref:`ADIOS <adios>`
   * :ref:`APIP <apip>`
   * :ref:`COLVARS <colvar>`
   * :ref:`COMPRESS <compress>`
   * :ref:`ELECTRODE <electrode>`
   * :ref:`GRAPHICS <graphics>`
   * :ref:`GPU <gpu>`
   * :ref:`H5MD <h5md>`
   * :ref:`INTEL <intel>`
   * :ref:`KIM <kim>`
   * :ref:`KOKKOS <kokkos>`
   * :ref:`LEPTON <lepton>`
   * :ref:`MACHDYN <machdyn>`
   * :ref:`MBX <mbx>`
   * :ref:`MDI <mdi>`
   * :ref:`MISC <misc>`
   * :ref:`ML-HDNNP <ml-hdnnp>`
   * :ref:`ML-IAP <mliap>`
   * :ref:`ML-PACE <ml-pace>`
   * :ref:`ML-POD <ml-pod>`
   * :ref:`ML-QUIP <ml-quip>`
   * :ref:`ML-RUNNER <ml-runner>`
   * :ref:`MOLFILE <molfile>`
   * :ref:`NETCDF <netcdf>`
   * :ref:`OPENMP <openmp>`
   * :ref:`OPT <opt>`
   * :ref:`PLUMED <plumed>`
   * :ref:`PYTHON <python>`
   * :ref:`QMMM <qmmm>`
   * :ref:`QMMM-XTB <qmmm-xtb>`
   * :ref:`RHEO <rheo>`
   * :ref:`SCAFACOS <scafacos>`
   * :ref:`VORONOI <voronoi>`

----------

.. _compress:

COMPRESS package
----------------

To build with this package you must have the `zlib compression library
<https://zlib.net>`_ available on your system to build dump styles with
a ``/gz`` suffix.  There are also styles using the
`Zstandard <https://facebook.github.io/zstd/>`_ library which have a
'/zstd' suffix.  The zstd library version must be at least 1.4.  Older
versions use an incompatible API and thus LAMMPS will fail to compile.

.. tabs::

   .. tab:: CMake build

      If CMake cannot find the zlib library or include files, you can set
      these variables:

      .. code-block:: bash

         -D ZLIB_INCLUDE_DIR=path    # path to zlib.h header file
         -D ZLIB_LIBRARY=path        # path to libz.a (.so) file

      Support for Zstandard compression is auto-detected and for that
      CMake depends on the `pkg-config
      <https://www.freedesktop.org/wiki/Software/pkg-config/>`_ tool to
      identify the necessary flags to compile with this library, so the
      corresponding ``libzstandard.pc`` file must be in a folder where
      ``pkg-config`` can find it, which may require adding it to the
      ``PKG_CONFIG_PATH`` environment variable.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The COMPRESS package no longer supports the traditional make build.
      You need to build LAMMPS with CMake.

----------

.. _fenix_build:

FENIX package
-------------

.. versionadded:: 2Sep2026

To build with this package you must have the `Fenix library
<https://github.com/sandialabs/fenix>`_ available on your system. The Fenix
library must be newer than version 1 (currently meaning built from the default
"develop" branch). Older versions use an incompatible API and this LAMMPS will
fail to compile.

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D WITH_FENIX=value # enables FENIX package
                             # value = on or off (default)

      If CMake cannot find the Fenix library or include files, you can set the
      following:

      .. code-block:: bash

         -D FENIX_ROOT=/path/to/fenix/install

   .. tab:: Traditional make

      The Fenix package does not support the traditional make build. You need to
      build LAMMPS with CMake.

----------

.. _graphics:

GRAPHICS package
----------------

.. versionadded:: 11Feb2026

   *dump image*\ , *dump_movie* and supporting classes were moved to form
   the new GRAPHICS package together with several *fix graphics/...* styles.

The :doc:`dump image <dump_image>` command has options to output JPEG or
PNG image files in addition to the default PPM format, and the :doc:`fix
graphics/labels <fix_graphics_labels>` can read images in JPEG or PNG
format in addition to PPM format files.  Using these additional options
requires the following settings:

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D WITH_JPEG=value    # on or off
                               # default = yes if CMake finds JPEG development files, else no
         -D WITH_PNG=value     # on or off
                               # default = yes if CMake finds PNG and ZLIB development files,
                               # else no

      Usually these settings are all that is needed.  If CMake cannot
      find the graphics header and library files, you can set these
      variables:

      .. code-block:: bash

         -D JPEG_INCLUDE_DIR=path    # path to jpeglib.h header file
         -D JPEG_LIBRARY=path        # path to libjpeg.a (.so) file
         -D PNG_INCLUDE_DIR=path     # path to png.h header file
         -D PNG_LIBRARY=path         # path to libpng.a (.so) file
         -D ZLIB_INCLUDE_DIR=path    # path to zlib.h header file
         -D ZLIB_LIBRARY=path        # path to libz.a (.so) file

   .. tab:: Traditional make

      .. code-block:: make

         LMP_INC = -DLAMMPS_JPEG -DLAMMPS_PNG <other LMP_INC settings>

         JPG_INC = -I/usr/local/include   # path to jpeglib.h, png.h, zlib.h headers
                                          # if make cannot find them
         JPG_PATH = -L/usr/lib            # paths to libjpeg.a, libpng.a, libz.a (.so)
                                          # files if make cannot find them
         JPG_LIB = -ljpeg -lpng -lz       # library names

      As with CMake, you do not need to set ``JPG_INC`` or ``JPG_PATH``,
      if make can find the graphics header and library files in their
      default system locations.  You must specify ``JPG_LIB`` with a
      list of graphics libraries to include in the link.

.. versionchanged:: 13Nov2026

The :doc:`dump movie <dump_image>` command outputs movie files in a
variety of movie formats by sending images through a pipe to the
``ffmpeg`` program.  This no longer requires any settings when compiling
LAMMPS, and the CMake option ``WITH_FFMPEG`` and the define
``-DLAMMPS_FFMPEG`` were removed.  Instead, you must make certain that
the ffmpeg executable (or ffmpeg.exe on Windows) is in a directory where
LAMMPS can find it at runtime; that is a directory listed in your
``PATH`` environment variable.  Using ``ffmpeg`` to output movie files
also requires that your machine supports the "popen" function in the
standard runtime library.

.. note::

   On some clusters with high-speed networks, using the fork()
   library call (required by popen()) can interfere with the fast
   communication library and lead to simulations using ffmpeg to hang or
   crash.

----------

.. _gpu:

GPU package
---------------------

To build with this package, you must choose options for precision and
which GPU hardware to build for. The GPU package currently supports
three different types of back ends: OpenCL, CUDA and HIP.

CMake build
^^^^^^^^^^^

.. code-block:: bash

   -D GPU_API=value             # value = opencl (default) or cuda or hip
   -D GPU_PREC=value            # precision setting
                                # value = double or mixed (default) or single
   -D GPU_ARCH=value            # GPU hardware choice for all GPU_API back ends (see below)
                                # value = all-major (default), all, or a list of numbers
                                # (e.g. "70;80;90") for cuda and hip/nvidia, one or more
                                # gfx<XXX> names (e.g. "gfx90a;gfx942") for hip/amd, or
                                # spirv for hip/spirv (default). The default for hip/amd
                                # is to detect the architecture(s) of the installed GPUs
   -D GPU_DEBUG=value           # enable debug code in the GPU package library,
                                # mostly useful for developers
                                # value = on or off (default)
   -D ROCM_PATH=value           # value = path to the ROCm installation for GPU_API=hip
                                # (default: /opt/rocm or the ROCM_PATH environment variable)
   -D HIP_PLATFORM=value        # value = amd (default), nvidia, or spirv for GPU_API=hip
   -D HIP_ARCH=value            # deprecated, use GPU_ARCH instead (still accepted,
                                # but prints a deprecation warning)
   -D CUDA_MPS_SUPPORT=value    # enables some tweaks required to run with active
                                # nvidia-cuda-mps daemon
                                # value = on or off (default)
   -D USE_STATIC_OPENCL_LOADER=value  # downloads/includes OpenCL ICD loader library,
                                      # no local OpenCL headers/libs needed
                                      # value = on (default) or off

Two preset files in the ``cmake/presets`` folder can simplify the
configuration.  The ``gpu-cuda.cmake`` preset enables the GPU package
with the CUDA back end and mixed precision.  The ``gpu-packages.cmake``
preset enables all packages that contain styles with GPU package
support.  It does not enable the GPU package itself, so it needs to be
combined with ``gpu-cuda.cmake`` or explicit settings, for example:

.. code-block:: bash

   cmake -S cmake -B build -C cmake/presets/gcc.cmake \
         -C cmake/presets/gpu-cuda.cmake -C cmake/presets/gpu-packages.cmake

   cmake -S cmake -B build -C cmake/presets/gcc.cmake \
         -D PKG_GPU=on -D GPU_API=opencl -C cmake/presets/gpu-packages.cmake

The GPU package supports 3 precision modes: single, double, and mixed, with
the latter being the default.  In the double precision mode, atom positions,
forces and energies are stored, computed and accumulated in double precision.
In the mixed precision mode, forces and energies are accumulated in double precision
while atom coordinates are stored and arithmetic operations are performed
in single precision. In the single precision mode, all are stored, executed
and accumulated in single precision.

To specify the precision mode (output to the screen before LAMMPS runs for
verification), set ``GPU_PREC`` to one of ``single``, ``double``, or ``mixed``.

Some accelerators or OpenCL implementations only support single precision.
This mode should be used with care and appropriate validation as the errors
can scale with system size in this implementation. This can be useful for
accelerating test runs when setting up a simulation for production runs on
another machine. In the case where only single precision is supported, either
LAMMPS must be compiled with ``-DFFT_SINGLE`` to use PPPM with GPU acceleration
or GPU acceleration should be disabled for PPPM (e.g. suffix off or ``pair/only``
as described in the LAMMPS documentation).

.. versionchanged:: 4Jul2026

``GPU_ARCH`` is the canonical architecture setting for all ``GPU_API``
back ends.  The back end specific ``HIP_ARCH`` (for ``GPU_API=hip``)
variable is still accepted for backward compatibility, but its use is
deprecated and prints a warning.

.. versionchanged:: 13Nov2026

For ``GPU_API=cuda`` or ``GPU_API=hip`` with ``HIP_PLATFORM=nvidia``, the
supported ``GPU_ARCH`` setting for different GPU hardware are as follows:

* ``all-major`` for including support for all major architectures supported by the CUDA toolkit (default)
* ``all`` for including support all GPU architectures supported by the CUDA toolkit
* a single number or a list of numbers of individual GPU architectures, e.g. ``60;70;75;80;90``.

Settings in the format of earlier LAMMPS versions, e.g. ``sm_75``, are
still accepted (also in the CMake cache of an existing build folder),
but they are deprecated and converted to the new format with a warning.

When compiling for CUDA or HIP with CUDA, version 12.0 or later of the
CUDA toolkit is required and a GPU architecture of Pascal (60) or later,
which must *also* be supported by the CUDA toolkit (e.g. the Pascal (60)
and Volta (70) architectures are only supported by CUDA up to version
12.8); the Blackwell (100;103;120) architecture requires at least CUDA
version 12.8.  A detailed list of Nvidia GPU architectures and
compatible CUDA toolkits can be found in `Wikipedia's CUDA article
<https://en.wikipedia.org/wiki/CUDA#GPUs_supported>`_.

When compiling for OpenCL, OpenCL version 1.2 or later is required and
the GPU must be supported by the GPU driver and OpenCL runtime bundled
with the driver.

.. versionchanged:: 13Nov2026

Building with ``GPU_API=cuda`` uses the native CUDA support in CMake
(available since version 3.27) and the host compiler used by ``nvcc`` is
now selected with ``-D CMAKE_CUDA_HOST_COMPILER=/path/to/compiler``, the
same way as for the other packages using CUDA.  This setting is required
when the default C++ compiler is newer than what the CUDA toolkit
supports (for example, CUDA 12.x does not support GCC 15 and the build
fails with errors in the C++ standard library headers), since the
"unsupported compiler" check of ``nvcc`` is bypassed but the compiler
may still be incompatible.  When ``GPU_ARCH`` is a list of architecture
numbers, the CMake conventions apply: ``70`` includes both the compiled
machine code and the intermediate PTX code for the architecture,
``70-real`` only the machine code.

Please note that the GPU library accesses the CUDA driver library
directly, so it needs to be linked with the CUDA driver library
(``libcuda.so``) that ships with the Nvidia driver.  If you are
compiling LAMMPS on the head node of a GPU cluster, this library may not
be installed, so you may need to copy it over from one of the compute
nodes (best into this directory).  Recent versions of the CUDA toolkit
starting from CUDA 9 provide a dummy ``libcuda.so`` library (typically
under ``$(CUDA_HOME)/lib64/stubs``), that can be used for linking.  If
you are compiling LAMMPS with the ``-D BUILD_SHARED_LIBS=ON`` setting,
you may get to see ``ld: warning: libcuda.so.1, needed by
liblammps.so.0, not found``.  This may be worked around by also setting:
``-DCMAKE_EXE_LINKER_FLAGS=-Wl,--unresolved-symbols=ignore-in-shared-libs``.

To support the CUDA multi-process server (MPS) you can set the define
``-DCUDA_MPS_SUPPORT``.

If you are compiling for OpenCL, the default setting is to download,
build, and link with a static OpenCL ICD loader library and standard
OpenCL headers.  This way no local OpenCL development headers or library
needs to be present and only OpenCL compatible drivers need to be
installed to use OpenCL.  If this is not desired, you can set
``USE_STATIC_OPENCL_LOADER`` to ``off``.

If ``GERYON_NUMA_FISSION`` is defined at build time (``-D GPU_DEBUG=off``),
LAMMPS will consider separate NUMA nodes on GPUs or accelerators as
separate devices.  For example, a 2-socket CPU would appear as two separate
devices for OpenCL (and LAMMPS would require two MPI processes to use both
sockets with the GPU library - each with its own device ID as output by
ocl_get_devices).  OpenCL version 1.2 or later is required.

.. versionchanged:: 13Nov2026

Building with ``GPU_API=hip`` requires ROCm version 6.0 or later
(tested with versions 6.4 and 7.1).  For AMD GPUs (``HIP_PLATFORM=amd``)
the build uses the native HIP support in CMake, which requires the
clang-based HIP compiler from ROCm.  CMake locates this compiler through the ROCm
installation; a different compiler can be selected with
``-D CMAKE_HIP_COMPILER=/path/to/clang++``.  The ``GPU_ARCH`` setting
can be a single GPU architecture or a semicolon-separated list of
architectures (e.g. ``gfx90a;gfx942``), in which case the GPU kernels
are compiled for all of them.  When ``GPU_ARCH`` is not set, CMake
detects the architectures of the GPUs installed in the local machine,
or uses the default architecture of the HIP compiler if no GPU is found.
It is no longer required to use ``hipcc`` as the C++ compiler for the
LAMMPS sources.  Compiling with ``HIP_PLATFORM=nvidia`` (``nvcc`` is
accepted as an alias) or ``HIP_PLATFORM=spirv`` continues to use ``hipcc``
to compile the GPU kernels; the platform and the location of the CUDA
toolkit are passed to ``hipcc`` by the build system.  ``HIP_PLATFORM=nvidia``
additionally requires the HIP header files for NVIDIA GPUs from the
`hipother project <https://github.com/ROCm/hipother>`_, which are not
included in all ROCm distributions; their version must match the
installed HIP version and support the installed CUDA toolkit.

The GPU library has some multi-thread support using OpenMP.  If LAMMPS
is built with ``-D BUILD_OMP=on`` this will also be enabled.

.. note::

   Some Clang-based tool chains - in particular ``hipcc`` from ROCm - do not
   ship the ``omp.h`` header in the compiler's own resource directory.  When
   building with ``-D BUILD_OMP=on`` and such a compiler, host code that
   includes ``<omp.h>`` would fail to compile even though the ``-fopenmp``
   flag is accepted.  CMake detects this case and adds the ``omp.h`` from a
   matching version of the system Clang installation as a fallback include
   path (using ``-idirafter`` so it does not shadow other headers).  If no
   matching ``omp.h`` can be found automatically, you may need to add the
   directory containing it yourself, for example with
   ``-D CMAKE_CXX_FLAGS=-idirafter/usr/lib/clang/<version>/include``.

The ``hip_amd.cmake`` preset in the ``cmake/presets`` folder selects
``hipcc`` as the C and C++ compiler with support for MPI and for OpenMP
using the LLVM OpenMP runtime.  It can be combined with the GPU package
settings, for example:

.. code-block:: bash

   cmake -S cmake -B build -C cmake/presets/hip_amd.cmake \
         -D PKG_GPU=on -D GPU_API=hip -D GPU_ARCH=gfx90a

For a debug build, set ``GPU_DEBUG`` to be ``on``.

.. versionadded:: 3Aug2022

Using the CHIP-SPV implementation of HIP is supported. It allows one to
run HIP code on Intel GPUs via the OpenCL or Level Zero back ends. As of
Summer 2022, the use of HIP for Intel GPUs is experimental. You should
only use this option in preparations to run on Aurora system at Argonne.

.. code-block:: bash

   # AMD GPUs: kernels for the architecture(s) of the installed GPU(s)
   cmake -S cmake -B build -D PKG_GPU=on -D GPU_API=hip
   cmake --build build

   # AMD GPUs: kernels for selected architectures, ROCm in a custom location
   cmake -S cmake -B build -D PKG_GPU=on -D GPU_API=hip -D GPU_ARCH="gfx90a;gfx942" \
         -D ROCM_PATH=/path/to/rocm
   cmake --build build

.. code-block:: bash

   # NVIDIA GPUs through HIP (not recommended, use GPU_API=cuda)
   # !!! DO NOT set CMAKE_CXX_COMPILER !!!
   cmake -S cmake -B build -D PKG_GPU=on -D GPU_API=hip -D HIP_PLATFORM=nvidia -D GPU_ARCH=70
   cmake --build build

.. code-block:: bash

   # SPIR-V target (Intel GPUs)
   cmake -S cmake -B build -D PKG_GPU=on -D GPU_API=hip -D HIP_PLATFORM=spirv \
         -D CMAKE_CXX_COMPILER=hipcc
   cmake --build build

----------

.. _kim:

KIM package
---------------------

To build with this package, the KIM API v2.0+ must be downloaded
and built on your system. See
`Obtaining KIM Models <https://openkim.org/doc/usage/obtaining-models>`_ to
learn how to install the KIM API, as well as how to install any models you
wish to use afterward.
See the list of all KIM models here: https://openkim.org/browse/models

If you would like to use the :doc:`kim query <kim_commands>`
command, you also need to have libcurl installed with the matching
development headers and the curl-config tool.

If you would like to use the :doc:`kim property <kim_commands>` command,
you need to build LAMMPS with the PYTHON package installed and linked to
Python 3.9 or later. See the :ref:`PYTHON package build info <python>`
for more details on this. After successfully building LAMMPS with
Python, you also need to install the ``kim-property`` Python package,
which can be easily done using *pip* as ``pip install kim-property``, or
from the *conda-forge* channel as ``conda install kim-property`` if
LAMMPS is built in Conda. More detailed information is available at:
`kim-property installation
<https://github.com/openkim/kim-property#installing-kim-property>`_.

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D DOWNLOAD_KIM=value           # download OpenKIM API v2 for build
                                         # value = off (default) or on
         -D LMP_DEBUG_CURL=value         # set libcurl verbose mode on/off
                                         # value = off (default) or on
         -D LMP_NO_SSL_CHECK=value       # tell libcurl to not verify the peer
                                         # value = off (default) or on
         -D KIM_EXTRA_UNITTESTS=value    # enables extra unit tests
                                         # value = off (default) or on

      If ``DOWNLOAD_KIM`` is set to ``on``, the KIM API library
      will be downloaded and built inside the CMake build directory.  Note that
      in most cases it is recommended that you do not use this option, and instead
      provide a KIM API installation yourself before building LAMMPS.  If
      the KIM library is already installed on your system (in a location
      where CMake cannot find it), you may need to set the
      ``PKG_CONFIG_PATH`` environment variable so that libkim-api can be
      found, or run the command ``source kim-api-activate``.  If CMake cannot find
      the KIM API when configuring for the first time (or after clearing the
      CMake cache), the default value of the ``DOWNLOAD_KIM`` option will be ``on``.

      Extra unit tests can only be available if they are explicitly requested
      (``KIM_EXTRA_UNITTESTS`` is set to ``on``) and the prerequisites
      are met. See :ref:`KIM Extra unit tests <kim_extra_unittests>` for
      more details on this.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The KIM package no longer supports the traditional make build.
      You need to build LAMMPS with CMake.

Debugging OpenKIM web queries in LAMMPS
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

If ``LMP_DEBUG_CURL`` is set, the libcurl verbose mode will be turned
on, and any libcurl calls within the KIM web query display a lot of
information about libcurl operations.  You hardly ever want this set in
production use, you will almost always want this when you debug or
report problems.

The libcurl library performs peer SSL certificate verification by
default.  This verification is done using a CA certificate store that
the SSL library can use to make sure the peer's server certificate is
valid.  If SSL reports an error ("certificate verify failed") during the
handshake and thus refuses further communicate with that server, you can
set ``LMP_NO_SSL_CHECK`` to override that behavior.  When LAMMPS is
compiled with ``LMP_NO_SSL_CHECK`` set, libcurl does not verify the peer
and connection attempts will succeed regardless of the names in the
certificate. This option is insecure.  As an alternative, you can
specify your own CA cert path by setting the environment variable
``CURL_CA_BUNDLE`` to the path of your choice.  A call to the KIM web
query would get this value from the environment variable.

.. _kim_extra_unittests:

KIM Extra unit tests (CMake only)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

During development, testing, or debugging, if
:doc:`unit testing <Build_development>` is enabled in LAMMPS, one can also
enable extra tests on :doc:`KIM commands <kim_commands>` by setting the
``KIM_EXTRA_UNITTESTS`` to ``on``.

Enabling the extra unit tests have some requirements,

* It requires to have internet access.
* It requires to have libcurl installed with the matching development headers
  and the curl-config tool.
* It requires to build LAMMPS with the PYTHON package installed and linked to
  Python 3.9 or later. See the :ref:`PYTHON package build info <python>` for
  more details on this.
* It requires to have ``kim-property`` Python package installed, which can be
  easily done using *pip* as ``pip install kim-property``, or from the
  *conda-forge* channel as ``conda install kim-property`` if LAMMPS is built in
  Conda. More detailed information is available at:
  `kim-property installation <https://github.com/openkim/kim-property#installing-kim-property>`_.
* It is also necessary to install the following KIM models:

  * ``EAM_Dynamo_MendelevAckland_2007v3_Zr__MO_004835508849_001``
  * ``EAM_Dynamo_ErcolessiAdams_1994_Al__MO_123629422045_006``
  * ``LennardJones612_UniversalShifted__MO_959249795837_003`` (this model is an example model automatically built with the API unless explicitly disabled)

  See `Obtaining KIM Models <https://openkim.org/doc/usage/obtaining-models>`_
  to learn how to install a pre-built binary of the OpenKIM Repository of
  Models or see
  `Installing KIM Models <https://openkim.org/doc/usage/obtaining-models/#installing_models>`_
  to learn how to install the specific KIM models.

----------

.. _kokkos:

KOKKOS package
--------------

Using the KOKKOS package requires choosing several settings.  You have
to select whether you want to compile with parallelization on the host
and whether you want to include offloading of calculations to a device
(e.g. a GPU).  The default setting is to have no host parallelization
and no device offloading.  In addition, you can select the hardware
architecture to select the instruction set.  Since most hardware is
backward compatible, you may choose settings for an older architecture
to have an executable that will run on this and newer architectures.

.. note::

   If you run Kokkos on a different GPU architecture than what LAMMPS
   was compiled with, there will be a delay during device initialization
   while the just-in-time compiler is recompiling all GPU kernels for
   the new hardware.  This is, however, only supported for GPUs of the
   **same** major hardware version and different minor hardware versions,
   e.g. 5.0 and 5.2 but not 5.2 and 6.0.  LAMMPS will abort with an
   error message indicating a mismatch, if the major version differs.

The settings discussed below have been tested with LAMMPS and are
confirmed to work.  Kokkos is an active project with ongoing improvements
and projects working on including support for additional architectures.
More information on Kokkos can be found on the
`Kokkos GitHub project <https://github.com/kokkos>`_.

Available Architecture settings
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

These are the possible choices for the Kokkos architecture ID.
They must be specified in uppercase.

.. list-table::
   :header-rows: 0
   :widths: auto

   *  - **Arch-ID**
      - **HOST or GPU**
      - **Description**
   *  - NATIVE
      - HOST
      - Local machine
   *  - AMDAVX
      - HOST
      - AMD chip
   *  - ARMV80
      - HOST
      - ARMv8.0 Compatible CPU
   *  - ARMV81
      - HOST
      - ARMv8.1 Compatible CPU
   *  - ARMV84
      - HOST
      - ARMv8.4 Compatible CPU
   *  - ARMV84_SVE
      - HOST
      - Generic ARMv8.4 with SVE support (-march=armv8.4-a+sve)
   *  - ARMV8_THUNDERX
      - HOST
      - ARMv8 Cavium ThunderX CPU
   *  - ARMV8_THUNDERX2
      - HOST
      - ARMv8 Cavium ThunderX2 CPU
   *  - A64FX
      - HOST
      - ARMv8.2 with SVE Support
   *  - ARMV9_GRACE
      - HOST
      - ARMv9 NVIDIA Grace CPU
   *  - SNB
      - HOST
      - Intel Sandy/Ivy Bridge CPUs
   *  - HSW
      - HOST
      - Intel Haswell CPUs
   *  - BDW
      - HOST
      - Intel Broadwell Xeon E-class CPUs
   *  - ICL
      - HOST
      - Intel Ice Lake Client CPUs (AVX512)
   *  - ICX
      - HOST
      - Intel Ice Lake Xeon Server CPUs (AVX512)
   *  - SKL
      - HOST
      - Intel Skylake Client CPUs
   *  - SKX
      - HOST
      - Intel Skylake Xeon Server CPUs (AVX512)
   *  - KNC
      - HOST
      - Intel Knights Corner Xeon Phi
   *  - KNL
      - HOST
      - Intel Knights Landing Xeon Phi
   *  - SPR
      - HOST
      - Intel Sapphire Rapids Xeon Server CPUs (AVX512)
   *  - POWER8
      - HOST
      - IBM POWER8 CPUs
   *  - POWER9
      - HOST
      - IBM POWER9 CPUs
   *  - ZEN
      - HOST
      - AMD Zen architecture
   *  - ZEN2
      - HOST
      - AMD Zen2 architecture
   *  - ZEN3
      - HOST
      - AMD Zen3 architecture
   *  - ZEN4
      - HOST
      - AMD Zen4 architecture
   *  - ZEN5
      - HOST
      - AMD Zen5 architecture
   *  - RISCV_SG2042
      - HOST
      - SG2042 (RISC-V) CPUs
   *  - RISCV_RVA22V
      - HOST
      - RVA22V (RISC-V) CPUs
   *  - RISCV_U74MC
      - HOST
      - U74MC (RISC-V) CPUs
   *  - MAXWELL50
      - GPU
      - NVIDIA Maxwell generation CC 5.0
   *  - MAXWELL52
      - GPU
      - NVIDIA Maxwell generation CC 5.2
   *  - MAXWELL53
      - GPU
      - NVIDIA Maxwell generation CC 5.3
   *  - PASCAL60
      - GPU
      - NVIDIA Pascal generation CC 6.0
   *  - PASCAL61
      - GPU
      - NVIDIA Pascal generation CC 6.1
   *  - VOLTA70
      - GPU
      - NVIDIA Volta generation CC 7.0
   *  - VOLTA72
      - GPU
      - NVIDIA Volta generation CC 7.2
   *  - TURING75
      - GPU
      - NVIDIA Turing generation CC 7.5
   *  - AMPERE80
      - GPU
      - NVIDIA Ampere generation CC 8.0
   *  - AMPERE86
      - GPU
      - NVIDIA Ampere generation CC 8.6
   *  - AMPERE87
      - GPU
      - NVIDIA Ampere generation CC 8.7
   *  - ADA89
      - GPU
      - NVIDIA Ada generation CC 8.9
   *  - HOPPER90
      - GPU
      - NVIDIA Hopper generation CC 9.0
   *  - BLACKWELL100
      - GPU
      - NVIDIA Blackwell generation CC 10.0
   *  - BLACKWELL103
      - GPU
      - NVIDIA Blackwell generation CC 10.3
   *  - BLACKWELL120
      - GPU
      - NVIDIA Blackwell generation CC 12.0
   *  - BLACKWELL121
      - GPU
      - NVIDIA Blackwell generation CC 12.1
   *  - AMD_GFX906
      - GPU
      - AMD GPU MI50/60
   *  - AMD_GFX908
      - GPU
      - AMD GPU MI100
   *  - AMD_GFX90A
      - GPU
      - AMD GPU MI200
   *  - AMD_GFX940
      - GPU
      - AMD GPU MI300
   *  - AMD_GFX942
      - GPU
      - AMD GPU MI300
   *  - AMD_GFX942_APU
      - GPU
      - AMD APU MI300A
   *  - AMD_GFX950
      - GPU
      - AMD GPU MI350
   *  - AMD_GFX1030
      - GPU
      - AMD GPU V620/W6800
   *  - AMD_GFX1100
      - GPU
      - AMD GPU RX7900XTX
   *  - AMD_GFX1101
      - GPU
      - AMD GPU RX7800XT/RX7700XT
   *  - AMD_GFX1103
      - GPU
      - AMD APU Phoenix
   *  - AMD_GFX1151
      - GPU
      - AMD APU Strix Halo
   *  - AMD_GFX1152
      - GPU
      - AMD GPU Radeon 860M
   *  - AMD_GFX1201
      - GPU
      - AMD GPU RX9070XT
   *  - INTEL_GEN
      - GPU
      - SPIR64-based devices, e.g. Intel GPUs, using JIT
   *  - INTEL_DG1
      - GPU
      - Intel Iris XeMAX GPU
   *  - INTEL_GEN9
      - GPU
      - Intel GPU Gen9
   *  - INTEL_GEN11
      - GPU
      - Intel GPU Gen11
   *  - INTEL_GEN12LP
      - GPU
      - Intel GPU Gen12LP
   *  - INTEL_XEHP
      - GPU
      - Intel GPU Xe-HP
   *  - INTEL_PVC
      - GPU
      - Intel GPU Ponte Vecchio
   *  - INTEL_DG2
      - GPU
      - Intel GPU DG2

This list was last updated for version 5.2.1 of the Kokkos library.

.. tabs::

   .. tab:: Basic CMake build settings:

      For multicore CPUs using OpenMP, set these 2 variables.

      .. code-block:: bash

         -D Kokkos_ARCH_HOSTARCH=on   # HOSTARCH = HOST from list above
         -D Kokkos_ENABLE_OPENMP=on
         -D BUILD_OMP=on

      Please note that enabling OpenMP for KOKKOS requires that OpenMP is
      also :ref:`enabled for the rest of LAMMPS <build_serial>`.

      For Intel KNLs using OpenMP, set these variables:

      .. code-block:: bash

         -D Kokkos_ARCH_KNL=on
         -D Kokkos_ENABLE_OPENMP=on

      For NVIDIA GPUs using CUDA, set these variables:

      .. code-block:: bash

         -D Kokkos_ARCH_HOSTARCH=on    # HOSTARCH = HOST from list above
         -D Kokkos_ARCH_GPUARCH=on     # GPUARCH = GPU from list above
         -D Kokkos_ENABLE_CUDA=on
         -D Kokkos_ENABLE_OPENMP=on

      This will also enable executing FFTs on the GPU, either via the
      internal KISSFFT library, or - by preference - with the cuFFT
      library bundled with the CUDA toolkit, depending on whether CMake
      can identify its location.

      For AMD or NVIDIA GPUs using HIP, set these variables:

      .. code-block:: bash

         -D Kokkos_ARCH_HOSTARCH=on    # HOSTARCH = HOST from list above
         -D Kokkos_ARCH_GPUARCH=on     # GPUARCH = GPU from list above
         -D Kokkos_ENABLE_HIP=on
         -D Kokkos_ENABLE_OPENMP=on

      This will enable FFTs on the GPU, either by the internal KISSFFT library
      or with the hipFFT wrapper library, which will call out to the
      platform-appropriate vendor library: rocFFT on AMD GPUs or cuFFT on
      NVIDIA GPUs.

      For Intel GPUs using SYCL, set these variables:

      .. code-block:: bash

         -D Kokkos_ARCH_HOSTARCH=on    # HOSTARCH = HOST from list above
         -D Kokkos_ARCH_GPUARCH=on     # GPUARCH = GPU from list above
         -D Kokkos_ENABLE_SYCL=on
         -D Kokkos_ENABLE_OPENMP=on
         -D FFT_KOKKOS=MKL_GPU

      This will enable FFTs on the GPU using the oneMKL library.

      To simplify compilation, seven preset files are included in the
      ``cmake/presets`` folder, ``kokkos-serial.cmake``,
      ``kokkos-openmp.cmake``, ``kokkos-cuda.cmake``,
      ``kokkos-cuda-nowrapper.cmake``, ``kokkos-hip.cmake``,
      ``kokkos-sycl-nvidia.cmake``, and ``kokkos-sycl-intel.cmake``.
      They will enable the KOKKOS package and enable some hardware
      choices.  For GPU support those preset files may need to be
      customized to match the hardware used.  For some platforms,
      e.g. CUDA, the Kokkos library will try to auto-detect a suitable
      configuration.  So to compile with CUDA device parallelization
      with some common packages enabled, you can do the following:

      .. code-block:: bash

         cmake -S cmake -B build-kokkos-cuda -C cmake/presets/basic.cmake \
               -C cmake/presets/kokkos-cuda-nowrapper.cmake
         cmake --build build-kokkos-cuda

      The ``kokkos-openmp.cmake`` preset can be combined with any of the
      others, but it is not possible to combine multiple GPU
      acceleration settings (CUDA, HIP, SYCL) into a single executable.

      The ``kokkos-packages.cmake`` preset enables all packages that
      contain styles with KOKKOS support.  It does not enable the KOKKOS
      package itself or select a back end, so it needs to be combined
      with one of the presets listed above, for example:

      .. code-block:: bash

         cmake -S cmake -B build-kokkos -C cmake/presets/gcc.cmake \
               -C cmake/presets/kokkos-openmp.cmake \
               -C cmake/presets/kokkos-packages.cmake

      The ML-IAP package also contains styles with KOKKOS support, but
      those require ``KOKKOS_PREC=double`` (the default), so the package
      is not included in the preset.  You can add ``-D PKG_ML-IAP=on``
      for double precision builds.

   .. tab:: Basic traditional make settings:

      .. versionchanged:: 11Feb2026

      The KOKKOS package no longer supports the traditional make build.
      You need to build LAMMPS with CMake.

Advanced KOKKOS compilation settings
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

There are other allowed options when building with the KOKKOS package
that can improve performance or assist in debugging or profiling. Below
are some examples that may be useful in combination with LAMMPS.  For
the full list (which keeps changing as the Kokkos package itself evolves),
please consult the Kokkos library documentation.

As alternative to using multi-threading via OpenMP
(``-DKokkos_ENABLE_OPENMP=on``) it is also possible to use Posix threads
directly (``-DKokkos_ENABLE_PTHREAD=on``).  While binding of threads to
individual or groups of CPU cores is managed in OpenMP with environment
variables, you need assistance from either the "hwloc" or "libnuma"
library for the Pthread thread parallelization option. To enable use
with CMake: ``-DKokkos_ENABLE_HWLOC=on`` or
``-DKokkos_ENABLE_LIBNUMA=on``.

The CMake option ``-DKokkos_ENABLE_LIBRT=on`` enables the use of a more
accurate timer mechanism on many Unix-like platforms for internal
profiling.

The CMake option ``-DKokkos_ENABLE_DEBUG=on`` enables printing of
run-time debugging information that can be useful. It also enables
runtime bounds checking on Kokkos data structures.  As to be expected,
enabling this option will negatively impact the performance and thus is
only recommended when developing a Kokkos-enabled style in LAMMPS.

.. versionchanged:: 2Sep2026

The CMake option ``-D Kokkos_ENABLE_IMPL_CUDA_UNIFIED_MEMORY=on`` makes
Kokkos allocate all GPU memory as CUDA managed memory, which the host can
read and write directly.  This allows a simulation to use RAM on the host
to supplement the memory on the GPU (with some performance penalty), so
that larger problems can be run than would otherwise fit on the GPU, and
it allows host code to access GPU data directly, which is useful when
developing or debugging a Kokkos-enabled style.  It requires CUDA 12.2 or
later and a GPU with support for concurrent managed access, which is any
NVIDIA GPU since the Pascal generation running under Linux.  Kokkos
classifies this as an internal option that may change in a future
release.  It replaces the option ``-D Kokkos_ENABLE_CUDA_UVM=on``, which
Kokkos no longer supports; configuring with that option now stops with
an error.

.. versionadded:: 10Sep2025

The CMake option ``-D KOKKOS_PREC=value`` sets the floating point
precision of the calculations, where ``value`` can be one of: ``double``
(FP64, default) or ``mixed`` (FP64 for accumulation of forces, energy,
and virial, FP32 otherwise) or ``single`` (FP32).  When using reduced
precision (single or mixed), the simulation and its results should be
carefully checked to ensure it is stable and that, for example, energy
is sufficiently well conserved.  Using a lower floating point precision
works best when simulating homogeneous bulk systems because those have
the best error cancellation.  Using ``mixed`` precision provides most of
the performance advantages of using single precision while performing
the steps most relevant for accuracy in double precision.

.. versionadded:: 10Sep2025

The CMake option ``-D KOKKOS_LAYOUT=value`` sets the array layout of
Kokkos views (e.g. forces, velocities, etc.) on GPUs, where ``value``
can be one of: ``legacy`` (mostly LayoutRight, default) or ``default``
(mostly LayoutLeft).  Using the default layout (LayoutLeft) can give
speedup on GPUs for some models, but a slowdown for others. LayoutRight
is always used for positions on GPUs since it has been found to be
faster, and when compiling exclusively for CPUs.

.. versionadded:: 30Sep2026

The CMake option ``-D KOKKOS_DEBUG_RNG=on`` makes those KOKKOS styles
that need random numbers (for example :doc:`fix langevin <fix_langevin>`
or :doc:`fix brownian <fix_brownian>`) use the same random number
generator as the corresponding plain styles instead of the parallel
generator of the Kokkos library.  A run on a single MPI process with the
Serial back end then follows the same trajectory as a run without the
KOKKOS package, which makes it possible to compare the two directly and
thus to validate the KOKKOS versions of those styles.  This is a
validation and debugging aid only: the substitute generator is slower
and produces the same numbers only when there is no parallelism, so this
option must not be used for production simulations.

----------

.. _lepton:

LEPTON package
--------------

To build with this package, you must build the Lepton library which is
included in the LAMMPS source distribution in the ``lib/lepton`` folder.

.. tabs::

   .. tab:: CMake build

      This is the recommended build procedure for using Lepton in
      LAMMPS. No additional settings are normally needed besides
      ``-D PKG_LEPTON=on``.

      On x86 hardware the Lepton library will also include a just-in-time
      compiler for faster execution.  This is auto detected but can
      be explicitly disabled by setting ``-D LEPTON_ENABLE_JIT=off``
      (or enabled by setting it to yes).

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The LEPTON package no longer supports the traditional make build.
      You need to build LAMMPS with CMake.

----------

.. _machdyn:

MACHDYN package
-------------------------------

To build with this package, you must download the Eigen3 library.
Eigen3 is a template library, so you do not need to build it.

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D DOWNLOAD_EIGEN3            # download Eigen3, value = off (default) or on
         -D EIGEN3_INCLUDE_DIR=path    # path to Eigen library (only needed if a
                                       # custom location)

      If ``DOWNLOAD_EIGEN3`` is set, the Eigen3 library will be
      downloaded and inside the CMake build directory.  If the Eigen3
      library is already on your system (in a location where CMake
      cannot find it), set ``EIGEN3_INCLUDE_DIR`` to the directory the
      ``Eigen3`` include file is in.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The MACHDYN package no longer supports the traditional make build.
      You need to build LAMMPS with CMake.

----------

.. _mliap:

ML-IAP package
---------------------------

Building the ML-IAP package requires including the :ref:`ML-SNAP
<PKG-ML-SNAP>` package.  There will be an error message if this
requirement is not satisfied.  Using the *mliappy* model also requires
enabling Python support, which in turn requires to include the
:ref:`PYTHON <PKG-PYTHON>` package **and** requires to have the `cython
<https://cython.org>`_ software installed and with it a working
``cythonize`` command.  This feature requires compiling LAMMPS with
Python version 3.9 or later.

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D MLIAP_ENABLE_PYTHON=value   # enable mliappy model (default is autodetect)

      Without this setting, CMake will check whether it can find a
      suitable Python version and the ``cythonize`` command and choose
      the default accordingly.  During the build procedure the provided
      .pyx file(s) will be automatically translated to C++ code and compiled.
      Please do **not** run ``cythonize`` manually in the ``src/ML-IAP`` folder,
      as that can lead to compilation errors if Python support is not enabled.
      If you did it by accident, please remove the generated .cpp and .h files.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      With the traditional make build, the ML-IAP package can only be
      built without Python support, because the :ref:`PYTHON
      <PKG-PYTHON>` package no longer supports that build system.  To
      use the *mliappy* model, you need to build LAMMPS with CMake.

----------

.. _opt:

OPT package
---------------------

.. tabs::

   .. tab:: CMake build

      No additional settings are needed besides ``-D PKG_OPT=on``

   .. tab:: Traditional make

      The compiler flag ``-restrict`` must be used to build LAMMPS with
      the OPT package when using Intel compilers.  It should be added to
      the ``CCFLAGS`` line of your ``Makefile.machine``.  See
      ``src/MAKE/OPTIONS/Makefile.opt`` for an example.

----------

.. _python:

PYTHON package
---------------------------

Building with the PYTHON package requires that the Python development
headers and library are available on your system.  They need to be from
Python version 3.9 or later.

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D Python_EXECUTABLE=path   # path to Python executable to use

      Without this setting, CMake will guess the default Python version
      on your system.  To use a different Python version, you can either
      create a virtualenv, activate it and then run cmake.  Or you can
      set the Python_EXECUTABLE variable to specify which Python
      interpreter should be used.  Note note that you will also need to
      have the development headers installed for this version,
      e.g. python3-devel.

      .. versionadded:: TBD

      .. code-block:: bash

         -D PYTHON_LIMITED_API=value          # on or off (default)
         -D PYTHON_LIMITED_API_VERSION=value  # oldest supported version (default: 3.11)

      With ``PYTHON_LIMITED_API`` enabled, the PYTHON package (and the
      Python support in the KIM and ML-IAP packages) is compiled against
      the CPython `limited API
      <https://docs.python.org/3/c-api/stable.html>`_ and linked to the
      version independent ``libpython3.so`` (``python3.dll`` on
      Windows). The resulting LAMMPS library then works with any CPython
      version equal to or newer than ``PYTHON_LIMITED_API_VERSION``
      without recompiling, which is useful for binary packages. This
      requires CPython 3.11 or later and, with ML-IAP Python support,
      Cython 3.1 or later. On platforms without a version independent
      Python library (e.g. macOS) the sources are still compiled against
      the limited API, but LAMMPS is linked to the versioned Python
      library and CMake prints a warning. When the MDI library is
      downloaded and compiled together with LAMMPS (``DOWNLOAD_MDI``), it
      is compiled without support for Python plugins, since those would
      only work with one Python version.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The PYTHON package no longer supports the traditional make build.
      You need to build LAMMPS with CMake.

----------

.. _voronoi:

VORONOI package
-----------------------------

To build with this package, you must download and build the
`Voro++ library <https://math.lbl.gov/voro++/>`_ or install a
binary package provided by your operating system.

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D DOWNLOAD_VORO=value    # download Voro++ for build
                                   # value = off (default) or on
         -D VORO_LIBRARY=path      # Voro++ library file
                                   # (only needed if at custom location)
         -D VORO_INCLUDE_DIR=path  # Voro++ include directory
                                   # (only needed if at custom location)

      If ``DOWNLOAD_VORO`` is set, the Voro++ library will be downloaded
      and built inside the CMake build directory.  If the Voro++ library
      is already on your system (in a location CMake cannot find it),
      ``VORO_LIBRARY`` is the filename (plus path) of the Voro++ library
      file, not the directory the library file is in.
      ``VORO_INCLUDE_DIR`` is the directory the Voro++ include file is
      in.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The VORONOI package no longer supports the traditional make build.
      You need to build LAMMPS with CMake.

----------

.. _adios:

ADIOS package
-----------------------------------

The ADIOS package requires the `ADIOS I/O library
<https://github.com/ornladios/ADIOS2>`_, version 2.3.1 or newer. Make
sure that you have ADIOS built either with or without MPI to match if
you build LAMMPS with or without MPI.  ADIOS compilation settings for
LAMMPS are automatically detected, if the PATH and LD_LIBRARY_PATH
environment variables have been updated for the local ADIOS installation
and the instructions below are followed for the respective build
systems.

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D ADIOS2_DIR=path        # path is where ADIOS 2.x is installed
         -D PKG_ADIOS=on

   .. tab:: Traditional make

      Turn on the ADIOS package before building LAMMPS. If the
      ADIOS 2.x software is installed in PATH, there is nothing else to
      do:

      .. code-block:: bash

         make yes-adios

      otherwise, set ADIOS2_DIR environment variable when turning on the package:

      .. code-block:: bash

         ADIOS2_DIR=path make yes-adios   # path is where ADIOS 2.x is installed

----------

.. _apip:

APIP package
-----------------------------

The APIP package depends on the library of the
:ref:`ML-PACE <ml-pace>` package.
The code for the library can be found
at: `https://github.com/ICAMS/lammps-user-pace/ <https://github.com/ICAMS/lammps-user-pace/>`_

.. tabs::

   .. tab:: CMake build

      No additional settings are needed besides ``-D PKG_APIP=on``
      and ``-D PKG_ML-PACE=on``.
      One can use a local version of the ML-PACE library instead of
      automatically downloading the library as described :ref:`here <ml-pace>`.


   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The APIP package no longer supports the traditional make
      build.  You need to build LAMMPS with CMake.

----------

.. _colvar:

COLVARS package
---------------

This package enables the use of the `Colvars <https://colvars.github.io/>`_
module included in the LAMMPS source distribution.


.. tabs::

   .. tab:: CMake build

      This is the recommended build procedure for using Colvars in
      LAMMPS. No additional settings are normally needed besides ``-D
      PKG_COLVARS=on``. The following CMake variables are available.

      .. code-block:: bash

         -D PKG_COLVARS=on           # enable the package itself
         -D COLVARS_LEPTON=on        # use the Lepton library for custom expression (on by default)
         -D COLVARS_DEBUG=off        # enable debugging message (verbose, off by default)

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The COLVARS package no longer supports the traditional make build.
      You need to build LAMMPS with CMake.

----------

.. _electrode:

ELECTRODE package
-----------------

This package depends on the KSPACE package.

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D PKG_ELECTRODE=on           # enable the package itself
         -D PKG_KSPACE=on              # the ELECTRODE package requires KSPACE
         -D USE_INTERNAL_LINALG=value  #

      Features in the ELECTRODE package are dependent on code in the
      KSPACE package so the latter one *must* be enabled.

      The ELECTRODE package also requires LAPACK (and BLAS) and CMake
      can identify their locations and pass that info to the ELECTRODE
      build script.  But on some systems this may cause problems when
      linking or the dependency is not desired.  Try enabling
      ``USE_INTERNAL_LINALG`` in those cases to use the bundled linear
      algebra library and work around the limitation.

   .. tab:: Traditional make

      The ELECTRODE package no longer supports the traditional make
      build.  You need to build LAMMPS with CMake.

----------

.. _mbx:

MBX package
-----------

.. versionadded:: 11Feb2026

This package requires the MBX library that can be downloaded and built
either before LAMMPS is built or as part of the LAMMPS compilation.  The
code for the library can be found at:
`https://github.com/paesanilab/MBX/
<https://github.com/paesanilab/MBX/>`_

Instead of including the MBX package directly into LAMMPS, it is also
possible to skip this step and build the MBX package as a plugin using
the CMake script files in the ``examples/PACKAGES/mbx/plugin`` folder and
then load this plugin at runtime with the :doc:`plugin command
<plugin>`.

.. tabs::

   .. tab:: CMake build

      .. versionchanged:: 30Mar2026

         Replaced MD5 checksums with SHA-256

      By default the MBX library will be downloaded from the git
      repository and built automatically when the MBX package is enabled
      with ``-D PKG_MBX=on``.  The location for the sources may be
      customized by setting the variable ``MBXLIB_URL`` when configuring
      with CMake (e.g. to use a local archive on machines without
      internet access).  Since CMake checks the validity of the archive
      using a SHA-256 checksum you may also need to set the
      ``MBXLIB_SHA256`` variable to the corresponding checksum
      (e.g. computed with ``sha256sum``) if you provide a different
      library version than what is downloaded automatically.
      Both settings are cached and thus retained in the build folder
      (see :ref:`this explanation <err0039>` for details).

      .. versionchanged:: 30Dec2026

      Compiling some of the MBX source files with optimization can take
      a long time.  So when cross-compiling for Windows with the MinGW
      compilers and without MPI, CMake downloads an already compiled MBX
      library instead, if one is available for the MBX version and the
      major version of the cross-compiler.  This way we can test
      building the Windows installer packages efficiently since we want to
      test the LAMMPS side of things.  Setting ``-D MBX_MINGW_FROM_SOURCE=on``
      compiles the library anyway.  The variables ``MBXMINGW_URL`` and
      ``MBXMINGW_SHA256`` work like ``MBXLIB_URL`` and ``MBXLIB_SHA256``
      for the compiled library.

   .. tab:: Traditional make

      The MBX package does not support the traditional make
      build.  You need to build LAMMPS with CMake to use it.

----------

.. _ml-pace:

ML-PACE package
-----------------------------

This package requires an external library, which is downloaded and
compiled together with LAMMPS when the package is enabled. The code for
the library can be found at: `https://github.com/ICAMS/lammps-user-pace/
<https://github.com/ICAMS/lammps-user-pace/>`_

Instead of including the ML-PACE package directly into LAMMPS, it
is also possible to skip this step and build the ML-PACE package as
a plugin using the CMake script files in the ``examples/PACKAGES/pace/plugin``
folder and then load this plugin at runtime with the :doc:`plugin command <plugin>`.

.. tabs::

   .. tab:: CMake build

      .. versionchanged:: 30Mar2026

         Replaced MD5 checksums with SHA-256

      By default the library will be downloaded from the git repository
      and built automatically when the ML-PACE package is enabled with
      ``-D PKG_ML-PACE=on``.  The location for the sources may be
      customized by setting the variable ``PACELIB_URL`` when
      configuring with CMake (e.g. to use a local archive on machines
      without internet access).    Since CMake checks the validity of the archive
      using a SHA-256 checksum you may also need to set the
      ``PACELIB_SHA256`` variable to the corresponding checksum
      (e.g. computed with ``sha256sum``) if you provide a different
      library version than what is downloaded automatically.
      Both settings are cached and thus retained in the build folder
      (see :ref:`this explanation <err0039>` for details).

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The ML-PACE package no longer supports the traditional make
      build.  You need to build LAMMPS with CMake.

----------

.. _ml-pod:

ML-POD package
-----------------------------

.. tabs::

   .. tab:: CMake build

      No additional settings are needed besides ``-D PKG_ML-POD=on``.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The ML-POD package no longer supports the traditional make
      build.  You need to build LAMMPS with CMake.

----------

.. _ml-quip:

ML-QUIP package
---------------------------------

To build with this package, you must download and build the QUIP
library.  It can be obtained from GitHub.  For support of GAP
potentials, additional files with specific licensing conditions need
to be downloaded and configured.  The automatic download will from
within CMake will download the non-commercial use version.

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D DOWNLOAD_QUIP=value       # download QUIP library for build
                                      # value = off (default) or on
         -D QUIP_LIBRARY=path         # path to libquip.a
                                      # (only needed if a custom location)
         -D USE_INTERNAL_LINALG=value # Use the internal linear algebra library
                                      # instead of LAPACK
                                      # value = off (default) or on

      CMake will try to download and build the QUIP library from GitHub,
      if it is not found on the local machine. This requires to have git
      installed. It will use the same compilers and flags as used for
      compiling LAMMPS.  Currently this is only supported for the GNU
      and the Intel compilers. Set the ``QUIP_LIBRARY`` variable if you
      want to use a previously compiled and installed QUIP library and
      CMake cannot find it.

      The QUIP library requires LAPACK (and BLAS) and CMake can identify
      their locations and pass that info to the QUIP build script. But
      on some systems this triggers a (current) limitation of CMake and
      the configuration will fail. Try enabling ``USE_INTERNAL_LINALG`` in
      those cases to use the bundled linear algebra library and work around
      the limitation.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The ML-QUIP package no longer supports the traditional make
      build.  You need to build LAMMPS with CMake.

----------

.. _plumed:

PLUMED package
-------------------------------------

.. _plumedinstall: https://www.plumed.org/doc-v2.9/user-doc/html/_installation.html

Before building LAMMPS with this package, you must first build PLUMED.
PLUMED can be built as part of the LAMMPS build or installed separately
from LAMMPS using the generic `PLUMED installation instructions <plumedinstall_>`_.
The PLUMED package has been tested to work with Plumed versions
2.4.x, to 2.9.x and will error out, when trying to run calculations
with a different version of the Plumed kernel.

PLUMED can be linked into MD codes in three different modes: static,
shared, and runtime.  With the "static" mode, all the code that PLUMED
requires is linked statically into LAMMPS. LAMMPS is then fully
independent from the PLUMED installation, but you have to rebuild/relink
it in order to update the PLUMED code inside it.  With the "shared"
linkage mode, LAMMPS is linked to a shared library that contains the
PLUMED code.  This library should preferably be installed in a globally
accessible location. When PLUMED is linked in this way the same library
can be used by multiple MD packages.  Furthermore, the PLUMED library
LAMMPS uses can be updated without the need for a recompile of LAMMPS
for as long as the shared PLUMED library is ABI-compatible.

The third linkage mode is "runtime" which allows the user to specify
which PLUMED kernel should be used at runtime by using the PLUMED_KERNEL
environment variable. This variable should point to the location of the
libplumedKernel.so dynamical shared object, which is then loaded at
runtime. This mode of linking is particularly convenient for doing
PLUMED development and comparing multiple PLUMED versions as these sorts
of comparisons can be done without recompiling the hosting MD code. All
three linkage modes are supported by LAMMPS on selected operating
systems (e.g. Linux) and using either CMake or traditional make
build. The "static" mode should be the most portable, while the
"runtime" mode support in LAMMPS makes the most assumptions about
operating system and compiler environment. If one mode does not work,
try a different one, switch to a different build system, consider a
global PLUMED installation or consider downloading PLUMED during the
LAMMPS build.

Instead of including the PLUMED package directly into LAMMPS, it
is also possible to skip this step and build the PLUMED package as
a plugin using the CMake script files in the ``examples/PACKAGES/plumed/plugin``
folder and then load this plugin at runtime with the :doc:`plugin command <plugin>`.

.. tabs::

   .. tab:: CMake build

      When the ``-D PKG_PLUMED=on`` flag is included in the cmake
      command you must ensure that `the GNU Scientific Library (GSL)
      <https://www.gnu.org/software/gsl/>` is installed in locations
      that are accessible in your environment.  There are then two
      additional variables that control the manner in which PLUMED is
      obtained and linked into LAMMPS.

      .. code-block:: bash

         -D DOWNLOAD_PLUMED=value   # download PLUMED for build
                                    # value = off (default) or on
         -D PLUMED_MODE=value       # Linkage mode for PLUMED
                                    # value = static (default), shared,
                                    #         or runtime

      If ``DOWNLOAD_PLUMED`` is set to ``on``, the PLUMED library will be
      downloaded (the version of PLUMED that will be downloaded is
      hard-coded to a vetted version of PLUMED, usually a recent stable
      release version) and built inside the CMake build directory.  If
      ``DOWNLOAD_PLUMED`` is set to "no" (the default), CMake will try
      to detect and link to an installed version of PLUMED.  For this to
      work, the PLUMED library has to be installed into a location where
      the ``pkg-config`` tool can find it or the ``PKG_CONFIG_PATH``
      environment variable has to be set up accordingly.  PLUMED should
      be installed in such a location if you compile it using the
      default make; make install commands.

      The ``PLUMED_MODE`` setting determines the linkage mode for the
      PLUMED library.  The allowed values for this flag are "static"
      (default), "shared", or "runtime".  If you want to switch the
      linkage mode, just re-run CMake with a different setting. For a
      discussion of PLUMED linkage modes, please see above.  When
      ``DOWNLOAD_PLUMED`` is enabled the static linkage mode is
      recommended.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The PLUMED package no longer supports the traditional make
      build.  You need to build LAMMPS with CMake.

----------

.. _h5md:

H5MD package
---------------------------------

To build with this package you must have the HDF5 software package
installed on your system, which should include the h5cc compiler and
the HDF5 library.

.. tabs::

   .. tab:: CMake build

      No additional settings are needed besides ``-D PKG_H5MD=on``.

      This should auto-detect the H5MD library on your system.  Several
      advanced CMake H5MD options exist if you need to specify where it
      is installed.  Use the ccmake (terminal window) or cmake-gui
      (graphical) tools to see these options and set them interactively
      from their user interfaces.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The H5MD package no longer supports the traditional make
      build.  You need to build LAMMPS with CMake.

----------

.. _ml-hdnnp:

ML-HDNNP package
----------------

To build with the ML-HDNNP package it is required to download and build the
external `n2p2 <https://github.com/CompPhysVienna/n2p2>`_ library ``v2.1.4``
(or higher). The LAMMPS build process offers an automatic download and
compilation of *n2p2* or allows you to choose the installation directory of
*n2p2* manually. Please see the boxes below for the CMake and traditional build
system for detailed information.

In case of a manual installation of *n2p2* you only need to build the *n2p2* core
library ``libnnp`` and interface library ``libnnpif``. When using GCC it should
suffice to execute ``make libnnpif`` in the *n2p2* ``src`` directory. For more
details please see the `n2p2 build documentation
<https://compphysvienna.github.io/n2p2/topics/build.html>`_.

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D DOWNLOAD_N2P2=value    # download n2p2 for build
                                   # value = off (default) or on
         -D N2P2_DIR=path          # n2p2 base directory
                                   # (only needed if a custom location)

      If ``DOWNLOAD_N2P2`` is set, the *n2p2* library will be downloaded and
      built inside the CMake build directory.  If the *n2p2* library is already
      on your system (in a location CMake cannot find it), set the ``N2P2_DIR``
      to path where *n2p2* is located. If *n2p2* is located directly in
      ``lib/hdnnp/n2p2`` it will be automatically found by CMake.

      .. admonition:: Failure to build n2p2 due to git branch names
         :class: note

         Some script code inside the *n2p2* library build processes the
         current branch name used by git and that will fail for LAMMPS
         repository branch names containing the forward slash '/'
         character, for example: ``user/update-n2p2``.  The workaround
         is to change the (local) branch name, e.g. for the given
         example with: ``git branch -m user/update-n2p2
         user_update-n2p2``

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The ML-HDNNP package no longer supports the traditional make
      build.  You need to build LAMMPS with CMake.

----------


.. _ml-runner:

ML-RUNNER package
-----------------

The ML-RUNNER package provides an interface to the
`RuNNer <https://www.theochem2.ruhr-uni-bochum.de/tc/software/runner.html.en>`_
(Ruhr University Neural Network Energy Representation) library for
high-dimensional neural network potentials (HDNNP).

**Prerequisites**

* **Fortran Compiler:** Since the RuNNer library is written in Fortran, a working Fortran compiler must be available on your system and detectable by CMake.
* **BLAS/LAPACK:** RuNNer requires BLAS and LAPACK libraries for linear algebra operations.
* **FFT Library:** RuNNer uses an FFT library for electrostatic calculations (3G/4G).
  It can use either MKL or FFTW3 and the choice is imported from the KSPACE package configuration.
  When using FFTW3 also FFTW3 threading (-DFFT_FFTW_THREADING=ON) needs to be enabled
  which is usually auto-detected.  These restrictions are needed so that LAMMPS and RuNNer
  use the same FFT library settings and link to the same library.  In both cases the
  Fortran 03 wrapper file ``fftw3.f03`` must be in the Fortran compiler include path.

**Building RuNNer**

By default, the LAMMPS build process automatically downloads and compiles the
RuNNer library as a static library. Alternatively, you can point LAMMPS to a
pre-compiled version already present on your system.

.. tabs::

   .. tab:: CMake build

      **Basic Options:**

      .. code-block:: bash

         -D PKG_ML-RUNNER=on        # enable the package itself
         -D DOWNLOAD_RUNNER=on      # on (default): clone the stable version of the official RuNNer repo.
                                    # off: Use a pre-compiled RuNNer library.
         -D RUNNER_SHARED_LIB=on     # off (default): Look for static library (.a).
                                     # on: Look for shared library (.so).

      **Manual Library Configuration (if DOWNLOAD_RUNNER=off):**

      .. code-block:: bash

         -D RUNNER_LIB_DIR=path      # Directory containing the RuNNer library.
                                     # (default: empty, search the folders in
                                     # LD_LIBRARY_PATH, LIBRARY_PATH, and the
                                     # standard system library folders)
         -D RUNNER_LIB_NAME=name     # Filename of the library (without extension).
                                     # (default: libRuNNer_mpi)

      **FFT Library Selection:**

      The build system uses the FFT selection from the KSPACE package.
      Only MKL and FFTW3 are currently supported

      .. code-block:: bash

         -D FFT=value                # FFTW3 or MKL
         -D FFT_MKL_THREADS=on       # required with MKL (default)
         -D FFT_FFTW_THREADS=on      # required with FFTW3 (default)

   .. tab:: Traditional make

      The ML-RUNNER package does not support the traditional make build system.
      You must build LAMMPS with CMake.

**Detailed Option Table**

.. list-table::
   :widths: 25 50 25
   :header-rows: 1

   * - Option
     - Description
     - Default
   * - ``DOWNLOAD_RUNNER``
     - Download and build RuNNer from source
     - ``on``
   * - ``RUNNER_LIB_DIR``
     - Path to a pre-installed RuNNer library; if empty, the folders in
       ``LD_LIBRARY_PATH`` and ``LIBRARY_PATH`` and the standard system
       library folders are searched
     - (empty)
   * - ``RUNNER_LIB_NAME``
     - Name of the RuNNer library file without extension
     - ``libRuNNer_mpi``
   * - ``RUNNER_SHARED_LIB``
     - Link against a shared RuNNer library
     - ``off``
   * - ``FFT``
     - FFT library to use (FFTW3 or MKL)
     - ``auto-detected``
   * - ``FFT_MKL_THREADS``
     - Use multi-threaded MKL FFT
     - ``on``
   * - ``FFT_FFTW_THREADS``
     - Use multi-threaded FFTW
     - ``on``

----------

.. _intel:

INTEL package
-----------------------------------

This package optimizes styles for x86 CPUs.  You should
also typically :ref:`install the OPENMP package <openmp>`, as it can be
used in tandem with the INTEL package to good effect, as explained
on the :doc:`Speed_intel` page.

You can also use the GNU or Clang compilers instead of the Intel
compilers and they will provide performance improvements over regular
styles and OPENMP styles, but less so than with the Intel compilers.
Please also note, that some compilers have
been found to apply memory alignment constraints incompletely or
incorrectly and thus can cause segmentation faults in otherwise correct
code when using features from the INTEL package.


.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D INTEL_LRT_MODE=value # value = threads, none, or c++17

      .. versionchanged:: 30Sep2026

      With the LLVM based Intel compilers (``icx`` and ``icpx``), CMake
      adds the flags ``-xHost`` and ``-qopt-zmm-usage=high`` and compiles
      the INTEL package sources with ``-fp-model=fast=2``.  The ``-xHost``
      flag is omitted when a target architecture is already selected with
      ``-x``, ``-ax``, or ``-march=`` in ``CMAKE_CXX_FLAGS`` or in the flags
      for the build type (e.g. ``CMAKE_CXX_FLAGS_RELWITHDEBINFO``), for
      example when compiling for a different CPU.  The
      main program of the LAMMPS executable is compiled with ``-ftz``, so
      that very small floating-point numbers (subnormals) are flushed to
      zero, which avoids a large slowdown of some INTEL package styles in
      mixed precision.  In addition, the INTEL package itself sets the CPU
      to flush subnormal numbers to zero while it is in use, with any
      compiler, so that this also applies when LAMMPS is used as a
      library (see the *ftz* keyword of the :doc:`package <package>`
      command).

   .. tab:: Traditional make

      Choose compiler flags in Makefile.machine via the following
      settings.  See ``src/MAKE/OPTIONS/Makefile.intel_cpu*`` files for
      examples and ``src/INTEL/README`` for additional information.

      .. code-block:: make

         OPTFLAGS =  -xHost -O2 -fp-model fast=2 -no-prec-div -qoverride-limits -qopt-zmm-usage=high
         CCFLAGS =   -g -qopenmp -DLAMMPS_MEMALIGN=64 -fno-alias -ansi-alias -restrict $(OPTFLAGS)
         LINKFLAGS = -g -qopenmp $(OPTFLAGS)
         LIB =       -ltbbmalloc

In Long-range thread mode (LRT) a modified verlet style is used, that
operates the Kspace calculation in a separate thread concurrently to
other calculations. This has to be enabled in the :doc:`package intel
<package>` command at runtime. With the setting "threads" it used the
pthreads library, while "c++17" will use the built-in thread support
of C++17 compilers. The option "none" skips compilation of this
feature. The default is to use "threads" if pthreads is available and
otherwise "none".

Best performance is achieved with Intel hardware, Intel compilers, as
well as the Intel TBB and MKL libraries. However, the code also
compiles, links, and runs with other compilers / hardware and without
TBB and MKL.

----------

.. _mdi:

MDI package
-----------

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D DOWNLOAD_MDI=value    # download MDI Library for build
                                  # value = off (default) or on

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The MDI package no longer supports the traditional make build.
      You need to build LAMMPS with CMake.

----------

.. _misc:

MISC package
------------

The :doc:`fix imd <fix_imd>` style in this package can be run either
synchronously (communication with IMD clients is done in the main
process) or asynchronously (the fix spawns a separate thread that can
communicate with IMD clients concurrently to the LAMMPS execution).

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D LAMMPS_ASYNC_IMD=value  # Run IMD server asynchronously
                                    # value = off (default) or on

   .. tab:: Traditional make

      To enable asynchronous mode the ``-DLAMMPS_ASYNC_IMD`` define
      needs to be added to the ``LMP_INC`` variable in the
      ``Makefile.machine`` you are using.  For example:

      .. code-block:: make

         LMP_INC = -DLAMMPS_ASYNC_IMD -DLAMMPS_MEMALIGN=64

----------

.. _molfile:

MOLFILE package
---------------------------------------

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D MOLFILE_INCLUDE_DIR=path   # (optional) path where VMD molfile
                                       # plugin headers are installed
         -D PKG_MOLFILE=on

      Using ``-D PKG_MOLFILE=on`` enables the package, and setting
      ``-D MOLFILE_INCLUDE_DIR`` allows to provide a custom location for
      the molfile plugin header files. These should match the ABI of the
      plugin files used, and thus one typically sets them to include
      folder of the local VMD installation in use. LAMMPS ships with a
      couple of default header files that correspond to a popular VMD
      version, usually the latest release.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The MOLFILE package no longer supports the traditional make
      build.  You need to build LAMMPS with CMake.

----------

.. _netcdf:

NETCDF package
-------------------------------------

To build with this package you must have the NetCDF library installed
on your system.

.. tabs::

   .. tab:: CMake build

      No additional settings are needed besides ``-D PKG_NETCDF=on``.

      This should auto-detect the NETCDF library if it is installed on
      your system at standard locations.  Several advanced CMake NETCDF
      options exist if you need to specify where it was installed.  Use
      the ``ccmake`` (terminal window) or ``cmake-gui`` (graphical)
      tools to see these options and set them interactively from their
      user interfaces.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The NETCDF package no longer supports the traditional make build.
      You need to build LAMMPS with CMake.

----------

.. _openmp:

OPENMP package
-------------------------------

.. tabs::

   .. tab:: CMake build

      No additional settings are required besides ``-D
      PKG_OPENMP=on``.  If CMake detects OpenMP compiler support, the
      OPENMP code will be compiled with multi-threading support
      enabled, otherwise as optimized serial code.

   .. tab:: Traditional make

      To enable multi-threading support in the OPENMP package (and
      other styles supporting OpenMP) the following compile and link
      flags must be added to your Makefile.machine file.  See
      ``src/MAKE/OPTIONS/Makefile.omp`` for an example.

      .. parsed-literal::

         CCFLAGS: -fopenmp               # for GNU and Clang Compilers
         CCFLAGS: -qopenmp -restrict     # for Intel compilers on Linux
         LINKFLAGS: -fopenmp             # for GNU and Clang Compilers
         LINKFLAGS: -qopenmp             # for Intel compilers on Linux

      For other platforms and compilers, please consult the
      documentation about OpenMP support for your compiler.

.. admonition:: Adding OpenMP support on macOS
   :class: note

   Apple offers the `Xcode package and IDE
   <https://developer.apple.com/xcode/>`_ for compiling software on
   macOS, so you have likely installed it to compile LAMMPS.  Their
   compiler is based on `Clang <https://clang.llvm.org/>`_, but while it
   is capable of processing OpenMP directives, the necessary header
   files and OpenMP runtime library are missing.  The `R developers
   <https://www.r-project.org/>`_ have figured out a way to build those
   in a compatible fashion. One can download them from
   `https://mac.r-project.org/openmp/
   <https://mac.r-project.org/openmp/>`_.  Simply adding those files as
   instructed enables the Xcode C++ compiler to compile LAMMPS with ``-D
   BUILD_OMP=on``.

----------

.. _qmmm:

QMMM package
---------------------------------

For using LAMMPS to do QM/MM simulations via the QMMM package you
need to build LAMMPS as a library.  A LAMMPS executable with :doc:`fix
qmmm <fix_qmmm>` included can be built, but will not be able to do a
QM/MM simulation on as such.  You must also build a QM code - currently
only Quantum ESPRESSO (QE) is supported - and create a new executable
which links LAMMPS and the QM code together.  Details are given in the
``lib/qmmm/README`` file.  It is also recommended to read the
instructions for :doc:`linking with LAMMPS as a library <Build_link>`
for background information.  This requires compatible Quantum Espresso
and LAMMPS versions.  The current interface and makefiles have last been
verified to work in February 2020 with Quantum Espresso versions 6.3 to
6.5.

.. tabs::

   .. tab:: CMake build

      When using CMake, building a LAMMPS library is required and it is
      recommended to build a shared library, since any libraries built
      from the sources in the *lib* folder (including the essential
      libqmmm.a) are not included in the static LAMMPS library and are
      (currently) not installed, while their code is included in the
      shared LAMMPS library.  Thus a typical command to configure
      building LAMMPS for QMMM would be:

      .. code-block:: bash

         cmake -S cmake -B build -C cmake/presets/basic.cmake \
               -D PKG_QMMM=on -D BUILD_SHARED_LIBS=on

      After completing the LAMMPS build and also configuring and
      compiling Quantum ESPRESSO with external library support (via
      "make couple"), go back to the ``lib/qmmm`` folder and follow the
      instructions on the README file to build the combined LAMMPS/QE
      QM/MM executable (pwqmmm.x) in the ``lib/qmmm`` folder.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The QMMM package no longer supports the traditional make build.
      You need to build LAMMPS with CMake.

----------

.. _qmmm-xtb:

QMMM-XTB package
----------------

The QMMM-XTB package provides in-process GFN1-xTB and GFN2-xTB QM/MM
coupling through `libxtb <https://github.com/grimme-lab/xtb>`_.  It requires
the KSPACE package, libxtb 6.7 or newer, mctc-lib, and BLAS.  The ``xtb.pc``
and ``mctc-lib.pc`` files must be available to ``pkg-config``.

The package uses libxtb's Fortran module interface because its public C API
does not expose the atom-dependent potential callback required during every
SCC iteration.  Consequently, the libxtb Fortran ``.mod`` files must be
installed and must be compatible with the Fortran compiler used to build
LAMMPS.  A normal libxtb installation may omit these private modules; rebuild
libxtb with the Meson option ``-Dinstall_modules=true`` when necessary.

.. tabs::

   .. tab:: CMake build

      If libxtb and mctc-lib are installed in nonstandard locations, add
      their ``pkgconfig`` directories to ``PKG_CONFIG_PATH``.  Then configure
      LAMMPS with both KSPACE and QMMM-XTB enabled and identify the directory
      containing the libxtb Fortran modules:

      .. code-block:: bash

         export PKG_CONFIG_PATH=/path/to/xtb/lib/pkgconfig:/path/to/mctc/lib/pkgconfig
         cmake -S cmake -B build \
           -D PKG_KSPACE=on \
           -D PKG_QMMM-XTB=on \
           -D XTB_FORTRAN_MODULE_DIR=/path/to/xtb-modules
         cmake --build build

      ``XTB_FORTRAN_MODULE_DIR`` may be omitted when the module files are in
      a directory reported by ``xtb.pc``.  Configuration stops with an error
      if compatible module files cannot be found.  CMake locates BLAS through
      its standard ``find_package(BLAS)`` mechanism.

      At runtime, the dynamic loader must be able to find libxtb and its
      dependencies.  Set ``XTBPATH`` to the directory containing
      ``param_gfn1-xtb.txt`` and ``param_gfn2-xtb.txt`` when those files are
      not installed in libxtb's default data location.

   .. tab:: Traditional make

      The QMMM-XTB package does not support the traditional make
      build.  You need to build LAMMPS with CMake to use it.

----------

.. _rheo:

RHEO package
------------

This package depends on the BPM package.

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D PKG_RHEO=on                # enable the package itself
         -D PKG_BPM=on                 # the RHEO package requires BPM
         -D USE_INTERNAL_LINALG=value  # prefer internal LAPACK if true

      Some features in the RHEO package are dependent on code in the BPM
      package so the latter one *must* be enabled as well.

      The RHEO package also requires LAPACK (and BLAS) and CMake
      can identify their locations and pass that info to the RHEO
      build script.  But on some systems this may cause problems when
      linking or the dependency is not desired.  By using the setting
      ``-D USE_INTERNAL_LINALG=on`` when running the CMake
      configuration, you will select compiling and linking the bundled
      linear algebra library and work around the limitations.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The RHEO package no longer supports the traditional make build.
      You need to build LAMMPS with CMake.

----------

.. _scafacos:

SCAFACOS package
-----------------------------------------

To build with this package, you must download and build the
`ScaFaCoS Coulomb solver library <http://www.scafacos.de/>`_

.. tabs::

   .. tab:: CMake build

      .. code-block:: bash

         -D DOWNLOAD_SCAFACOS=value    # download ScaFaCoS for build, value = off (default) or on
         -D SCAFACOS_LIBRARY=path      # ScaFaCos library file (only needed if at custom location)
         -D SCAFACOS_INCLUDE_DIR=path  # ScaFaCoS include directory (only needed if at custom location)

      If ``DOWNLOAD_SCAFACOS`` is set, the ScaFaCoS library will be
      downloaded and built inside the CMake build directory.  If the
      ScaFaCoS library is already on your system (in a location CMake
      cannot find it), ``SCAFACOS_LIBRARY`` is the filename (plus path) of
      the ScaFaCoS library file, not the directory the library file is
      in.  ``SCAFACOS_INCLUDE_DIR`` is the directory the ScaFaCoS include
      file is in.

   .. tab:: Traditional make

      .. versionchanged:: 10Sep2025

      The SCAFACOS package no longer supports the traditional make build.
      You need to build LAMMPS with CMake.
