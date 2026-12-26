
if(NOT Python_INTERPRETER)
  # backward compatibility with older LAMMPS documentation
  if(PYTHON_EXECUTABLE)
    set(Python_EXECUTABLE ${PYTHON_EXECUTABLE})
  endif()
  find_package(Python COMPONENTS Interpreter)
endif()

option(PYTHON_LIMITED_API "Build Python support against the CPython limited API / stable ABI (abi3)" OFF)
set(PYTHON_LIMITED_API_VERSION "3.11" CACHE STRING
  "Oldest Python version the stable ABI build supports (3.11 or later)")

if(NOT PYTHON_LIMITED_API)
  find_package(Python REQUIRED COMPONENTS Interpreter Development)
  target_link_libraries(lammps PRIVATE Python::Python)
else()
  # typed memoryviews in the ML-IAP Cython modules need the buffer protocol,
  # which is part of the limited API only since Python 3.11
  if(PYTHON_LIMITED_API_VERSION VERSION_LESS 3.11)
    message(FATAL_ERROR "PYTHON_LIMITED_API_VERSION must be 3.11 or later")
  endif()
  find_package(Python ${PYTHON_LIMITED_API_VERSION} REQUIRED COMPONENTS Interpreter Development)
  if(Python_INTERPRETER_ID STREQUAL "PyPy")
    message(FATAL_ERROR "PYTHON_LIMITED_API requires CPython")
  endif()

  # Py_LIMITED_API is encoded like PY_VERSION_HEX: 0xMMmm0000
  string(REPLACE "." ";" _py_sabi_ver "${PYTHON_LIMITED_API_VERSION}")
  list(GET _py_sabi_ver 0 _py_sabi_major)
  list(GET _py_sabi_ver 1 _py_sabi_minor)
  math(EXPR _py_sabi_hex "(${_py_sabi_major} << 24) | (${_py_sabi_minor} << 16)" OUTPUT_FORMAT HEXADECIMAL)
  # CYTHON_LIMITED_API makes the cythonized ML-IAP sources use the limited API, too.
  target_compile_definitions(lammps PRIVATE Py_LIMITED_API=${_py_sabi_hex} CYTHON_LIMITED_API=1)
  target_include_directories(lammps PRIVATE ${Python_INCLUDE_DIRS})

  # LAMMPS embeds the Python interpreter, so it must link to a Python library.
  # Link to the version independent library forwarding to the stable ABI
  # (libpython3.so on Linux, python3.lib / python3.dll on Windows) instead of
  # the versioned libpython3.X, so the result works with any newer Python 3.
  get_filename_component(_py_libdir "${Python_LIBRARY_RELEASE}" DIRECTORY)
  find_library(Python_SABI_EMBED_LIBRARY NAMES python3
    HINTS ${_py_libdir} ${Python_LIBRARY_DIRS} NO_DEFAULT_PATH)
  if(Python_SABI_EMBED_LIBRARY)
    message(STATUS "Linking to Python stable ABI library: ${Python_SABI_EMBED_LIBRARY}")
    target_link_libraries(lammps PRIVATE ${Python_SABI_EMBED_LIBRARY})
  else()
    # e.g. macOS has no libpython3.dylib: the sources still use only the
    # stable ABI, but the binary is tied to the Python version it links to.
    message(WARNING "No version independent Python library (python3) found next to "
      "${Python_LIBRARY_RELEASE}. Linking to it instead: the LAMMPS library will "
      "only work with Python ${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}.")
    target_link_libraries(lammps PRIVATE Python::Python)
  endif()
endif()

target_compile_definitions(lammps PRIVATE -DLMP_PYTHON)
