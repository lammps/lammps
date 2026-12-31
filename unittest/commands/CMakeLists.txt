# -*- CMake -*- file for testing LAMMPS commands

add_executable(test_simple_commands test_simple_commands.cpp)
add_library(noplugin MODULE noplugin.cpp)
set_target_properties(noplugin PROPERTIES PREFIX "" SUFFIX ".so")

# tests for the plugin command require the PLUGIN package.
# With a STATIC LAMMPS library the plugins must be built without embedding a
# full copy of LAMMPS (loading such a plugin corrupts memory and aborts at
# program exit, see the comment in examples/plugins/CMakeLists.txt), which
# requires the COMPILE_ONLY generator expression from CMake 3.27; the test
# executable must then export its symbols so the loaded plugins can resolve
# them.  Windows is not affected and keeps linking the full library.
if(PKG_PLUGIN)
    if(BUILD_SHARED_LIBS OR (CMAKE_SYSTEM_NAME STREQUAL "Windows"))
    add_subdirectory(${LAMMPS_DIR}/examples/plugins ${CMAKE_BINARY_DIR}/build-plugins)
    add_dependencies(test_simple_commands plugins noplugin)
    target_compile_definitions(test_simple_commands PRIVATE -DLMP_PLUGIN)
    if((NOT BUILD_SHARED_LIBS) AND (NOT (CMAKE_SYSTEM_NAME STREQUAL "Windows")))
      set_target_properties(test_simple_commands PROPERTIES ENABLE_EXPORTS TRUE)
    endif()
  else()
    message(WARNING "Skipping tests for the plugin command: they require setting BUILD_SHARED_LIBS=on")
  endif()
endif()

target_link_libraries(test_simple_commands PRIVATE lammps GTest::GMock)
add_test(NAME SimpleCommands COMMAND test_simple_commands)

# the geturl test downloads from the network, which takes long and varies with
# the connection, so it is a separate executable with the "slow" label
add_executable(test_geturl_command test_geturl_command.cpp)
target_link_libraries(test_geturl_command PRIVATE lammps GTest::GMock)
add_test(NAME GeturlCommand COMMAND test_geturl_command)
set_tests_properties(GeturlCommand PROPERTIES LABELS "slow")
cmake_path(SET LAMMPS_PLUGIN_BIN_DIR NORMALIZE ${CMAKE_BINARY_DIR})
if(CMAKE_CONFIG_TYPE)
  cmake_path(APPEND LAMMPS_PLUGIN_BIN_DIR ${CMAKE_CONFIG_TYPE})
endif()
set_tests_properties(SimpleCommands PROPERTIES
                     ENVIRONMENT "LAMMPS_PLUGIN_DIR=${LAMMPS_PLUGIN_BIN_DIR}")
add_kokkos_test(NAME SimpleCommands COMMAND test_simple_commands
                ENVIRONMENT "LAMMPS_PLUGIN_DIR=${LAMMPS_PLUGIN_BIN_DIR}")

add_executable(test_lattice_region test_lattice_region.cpp)
target_link_libraries(test_lattice_region PRIVATE lammps GTest::GMock)
add_test(NAME LatticeRegion COMMAND test_lattice_region)
add_kokkos_test(NAME LatticeRegion COMMAND test_lattice_region)

add_executable(test_fix_spring_chunk test_fix_spring_chunk.cpp)
target_link_libraries(test_fix_spring_chunk PRIVATE lammps GTest::GMock)
add_test(NAME FixSpringChunk COMMAND test_fix_spring_chunk)
add_kokkos_test(NAME FixSpringChunk COMMAND test_fix_spring_chunk)

# tests for the inertial spin dynamics styles of the SPIN package
if(PKG_SPIN)
  add_executable(test_tspin test_tspin.cpp)
  target_link_libraries(test_tspin PRIVATE lammps GTest::GMock)
  add_test(NAME TSpin COMMAND test_tspin)
  set_tests_properties(TSpin PROPERTIES LABELS "spin")
  add_mpi_test(NAME TSpinTemperatureMPI NUM_PROCS 4
               COMMAND $<TARGET_FILE:test_tspin>
               --gtest_filter=TSpinTest.TemperatureUsesActiveSpinsAndGroup:TSpinTest.TemperatureCountsZeroModulusAndRecountsMasses)
  if(TEST TSpinTemperatureMPI)
    set_property(TEST TSpinTemperatureMPI APPEND PROPERTY LABELS "spin")
  endif()
  add_mpi_test(NAME TSpinIntegratorCompatibilityMPI NUM_PROCS 4
               COMMAND $<TARGET_FILE:test_tspin>
               --gtest_filter=TSpinTest.MixedSpinIntegratorsAreRejected:TSpinTest.SingleSpinIntegratorKeepsDipoleLatticeForces)
  if(TEST TSpinIntegratorCompatibilityMPI)
    set_property(TEST TSpinIntegratorCompatibilityMPI APPEND PROPERTY LABELS "spin")
  endif()
endif()

add_executable(test_kspace_auto_slab test_kspace_auto_slab.cpp)
target_compile_definitions(test_kspace_auto_slab PRIVATE -DTEST_INPUT_FOLDER=${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(test_kspace_auto_slab PRIVATE lammps GTest::GMock)
add_test(NAME KSpaceAutoSlab COMMAND test_kspace_auto_slab)
add_kokkos_test(NAME KSpaceAutoSlab COMMAND test_kspace_auto_slab)

add_executable(test_kspace_group_group_slab test_kspace_group_group_slab.cpp)
target_compile_definitions(test_kspace_group_group_slab PRIVATE -DTEST_INPUT_FOLDER=${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(test_kspace_group_group_slab PRIVATE lammps GTest::GMock)
add_test(NAME KSpaceGroupGroupSlab COMMAND test_kspace_group_group_slab)
add_kokkos_test(NAME KSpaceGroupGroupSlab COMMAND test_kspace_group_group_slab)

add_executable(test_kspace_grav test_kspace_grav.cpp)
target_link_libraries(test_kspace_grav PRIVATE lammps GTest::GMock)
if(FFT_SINGLE)
  target_compile_definitions(test_kspace_grav PRIVATE -DFFT_SINGLE)
endif()
add_test(NAME KSpaceGrav COMMAND test_kspace_grav)

if(PKG_QMMM-XTB)
  add_executable(test_kspace_group_potential test_kspace_group_potential.cpp)
  target_include_directories(test_kspace_group_potential PRIVATE ${LAMMPS_SOURCE_DIR}/KSPACE
                                                                  ${LAMMPS_SOURCE_DIR}/QMMM-XTB)
  target_link_libraries(test_kspace_group_potential PRIVATE lammps GTest::GMock)
  if(FFT_SINGLE)
    target_compile_definitions(test_kspace_group_potential PRIVATE -DFFT_SINGLE)
  endif()
  add_test(NAME KSpaceGroupPotential COMMAND test_kspace_group_potential)
endif()

add_executable(test_groups test_groups.cpp)
target_link_libraries(test_groups PRIVATE lammps GTest::GMock)
add_test(NAME Groups COMMAND test_groups)
add_kokkos_test(NAME Groups COMMAND test_groups)

add_executable(test_regions test_regions.cpp)
target_link_libraries(test_regions PRIVATE lammps GTest::GMock)
add_test(NAME Regions COMMAND test_regions)
add_kokkos_test(NAME Regions COMMAND test_regions)

add_executable(test_info test_info.cpp)
target_link_libraries(test_info PRIVATE lammps GTest::GMock)
add_test(NAME InfoCommand COMMAND test_info)
add_kokkos_test(NAME InfoCommand COMMAND test_info)

add_executable(test_thermo test_thermo.cpp)
target_link_libraries(test_thermo PRIVATE lammps GTest::GMock)
add_test(NAME ThermoCommands COMMAND test_thermo)
add_kokkos_test(NAME ThermoCommands COMMAND test_thermo)

add_executable(test_delete_atoms test_delete_atoms.cpp)
target_link_libraries(test_delete_atoms PRIVATE lammps GTest::GMock)
add_test(NAME DeleteAtoms COMMAND test_delete_atoms)
add_kokkos_test(NAME DeleteAtoms COMMAND test_delete_atoms)

add_executable(test_set_property test_set_property.cpp)
target_link_libraries(test_set_property PRIVATE lammps GTest::GMock)
add_test(NAME SetProperty COMMAND test_set_property)
add_kokkos_test(NAME SetProperty COMMAND test_set_property)

if(PKG_COLLOID)
  add_executable(test_pair_lubricate_poly test_pair_lubricate_poly.cpp)
  target_link_libraries(test_pair_lubricate_poly PRIVATE lammps GTest::GMock)
  add_test(NAME PairLubricatePoly COMMAND test_pair_lubricate_poly)
  add_mpi_test(NAME PairLubricatePolyMPI NUM_PROCS 4 COMMAND $<TARGET_FILE:test_pair_lubricate_poly>)

  add_executable(test_pair_brownian_poly test_pair_brownian_poly.cpp)
  target_link_libraries(test_pair_brownian_poly PRIVATE lammps GTest::GMock)
  add_test(NAME PairBrownianPoly COMMAND test_pair_brownian_poly)
  add_mpi_test(NAME PairBrownianPolyMPI NUM_PROCS 4 COMMAND $<TARGET_FILE:test_pair_brownian_poly>)

  if(PKG_OPENMP)
    add_test(NAME PairLubricatePolyOMP COMMAND test_pair_lubricate_poly)
    add_test(NAME PairBrownianPolyOMP COMMAND test_pair_brownian_poly)
    set_tests_properties(PairLubricatePolyOMP PairBrownianPolyOMP PROPERTIES
                         ENVIRONMENT "LAMMPS_ACCELERATOR_ARGS=-sf omp -pk omp 2")
  endif()
endif()

add_executable(test_pair_ldd test_pair_ldd.cpp)
target_link_libraries(test_pair_ldd PRIVATE lammps GTest::GMock)
add_test(NAME PairLDD COMMAND test_pair_ldd)
add_kokkos_test(NAME PairLDD COMMAND test_pair_ldd)

add_executable(test_pair_body_granular test_pair_body_granular.cpp)
target_link_libraries(test_pair_body_granular PRIVATE lammps GTest::GMock)
add_test(NAME PairBodyGranular COMMAND test_pair_body_granular)

if(PKG_AMOEBA)
  add_executable(test_pair_amoeba test_pair_amoeba.cpp)
  target_compile_definitions(test_pair_amoeba PRIVATE -DTEST_INPUT_FOLDER=${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(test_pair_amoeba PRIVATE lammps GTest::GMock)
  if(FFT_SINGLE)
    target_compile_definitions(test_pair_amoeba PRIVATE -DFFT_SINGLE)
  endif()
  add_test(NAME PairAmoeba COMMAND test_pair_amoeba)
endif()

add_executable(test_labelmap test_labelmap.cpp)
target_compile_definitions(test_labelmap PRIVATE -DTEST_INPUT_FOLDER=${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(test_labelmap PRIVATE lammps GTest::GMock)
add_test(NAME Labelmap COMMAND test_labelmap)
add_kokkos_test(NAME Labelmap COMMAND test_labelmap)

if(PKG_AMOEBA)
  add_executable(test_pair_hippo test_pair_hippo.cpp)
  target_compile_definitions(test_pair_hippo PRIVATE -DTEST_INPUT_FOLDER=${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(test_pair_hippo PRIVATE lammps GTest::GMock)
  add_test(NAME PairHippo COMMAND test_pair_hippo)
endif()

add_executable(test_compute_frenkel test_compute_frenkel.cpp)
target_link_libraries(test_compute_frenkel PRIVATE lammps GTest::GMock)
add_test(NAME ComputeFrenkel COMMAND test_compute_frenkel)
add_kokkos_test(NAME ComputeFrenkel COMMAND test_compute_frenkel)
add_mpi_test(NAME ComputeFrenkelMPI NUM_PROCS 4 COMMAND $<TARGET_FILE:test_compute_frenkel>)

add_executable(test_compute_peratom_group test_compute_peratom_group.cpp)
target_link_libraries(test_compute_peratom_group PRIVATE lammps GTest::GMock)
target_compile_definitions(test_compute_peratom_group PRIVATE -DTEST_INPUT_FOLDER=${CMAKE_CURRENT_SOURCE_DIR}/../force-styles/tests)
add_test(NAME ComputePeratomGroup COMMAND test_compute_peratom_group)
add_kokkos_test(NAME ComputePeratomGroup COMMAND test_compute_peratom_group)
add_mpi_test(NAME ComputePeratomGroupMPI NUM_PROCS 4 COMMAND $<TARGET_FILE:test_compute_peratom_group>)
if(PKG_OPENMP)
  add_test(NAME ComputePeratomGroupOMP COMMAND test_compute_peratom_group)
  set_tests_properties(ComputePeratomGroupOMP PROPERTIES
                       ENVIRONMENT "LAMMPS_ACCELERATOR_ARGS=-sf omp -pk omp 2")
endif()

add_executable(test_variables test_variables.cpp)
target_link_libraries(test_variables PRIVATE lammps GTest::GMock)
add_test(NAME Variables COMMAND test_variables)
add_kokkos_test(NAME Variables COMMAND test_variables)

add_executable(test_kim_commands test_kim_commands.cpp)
if(KIM_EXTRA_UNITTESTS)
  if(CURL_FOUND)
    target_compile_definitions(test_kim_commands PRIVATE -DKIM_EXTRA_UNITTESTS)
  else()
    message(FATAL_ERROR "CURL not found. Enabling KIM extra unit tests requires to have libcurl installed.")
  endif()
endif()
target_link_libraries(test_kim_commands PRIVATE lammps GTest::GMock)
add_test(NAME KimCommands COMMAND test_kim_commands)

add_executable(test_reset_atoms test_reset_atoms.cpp)
target_compile_definitions(test_reset_atoms PRIVATE -DTEST_INPUT_FOLDER=${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(test_reset_atoms PRIVATE lammps GTest::GMock)
add_test(NAME ResetAtoms COMMAND test_reset_atoms)
add_kokkos_test(NAME ResetAtoms COMMAND test_reset_atoms)

if(PKG_MOLECULE)
  add_executable(test_compute_global test_compute_global.cpp)
  target_compile_definitions(test_compute_global PRIVATE -DTEST_INPUT_FOLDER=${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(test_compute_global PRIVATE lammps GTest::GMock)
  add_test(NAME ComputeGlobal COMMAND test_compute_global)
  add_kokkos_test(NAME ComputeGlobal COMMAND test_compute_global)

  add_executable(test_compute_chunk test_compute_chunk.cpp)
  target_compile_definitions(test_compute_chunk PRIVATE -DTEST_INPUT_FOLDER=${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(test_compute_chunk PRIVATE lammps GTest::GMock)
  add_test(NAME ComputeChunk COMMAND test_compute_chunk)
  add_kokkos_test(NAME ComputeChunk COMMAND test_compute_chunk)

  add_executable(test_fix_halt test_fix_halt.cpp)
  target_compile_definitions(test_fix_halt PRIVATE -DTEST_INPUT_FOLDER=${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(test_fix_halt PRIVATE lammps GTest::GMock)
  add_test(NAME FixHalt COMMAND test_fix_halt)
  add_kokkos_test(NAME FixHalt COMMAND test_fix_halt)
endif()

if(PKG_MC AND PKG_MOLECULE)
  add_executable(test_fix_bond_create test_fix_bond_create.cpp)
  target_link_libraries(test_fix_bond_create PRIVATE lammps GTest::GMock)
  add_test(NAME FixBondCreate COMMAND test_fix_bond_create)
endif()

if(PKG_PHONON)
  add_executable(test_phonon_commands test_phonon_commands.cpp)
  target_link_libraries(test_phonon_commands PRIVATE lammps GTest::GMock)
  add_test(NAME PhononCommands COMMAND test_phonon_commands)
  add_kokkos_test(NAME PhononCommands COMMAND test_phonon_commands)
endif()

if(PKG_VORONOI)
  add_executable(test_compute_voronoi test_compute_voronoi.cpp)
  target_link_libraries(test_compute_voronoi PRIVATE lammps GTest::GMock)
  add_test(NAME ComputeVoronoi COMMAND test_compute_voronoi)
  add_mpi_test(NAME ComputeVoronoiMPI NUM_PROCS 4 COMMAND $<TARGET_FILE:test_compute_voronoi>)
endif()

if(PKG_ML-PACE)
  add_executable(test_compute_pace test_compute_pace.cpp)
  target_compile_definitions(test_compute_pace PRIVATE -DTEST_INPUT_FOLDER=${CMAKE_CURRENT_SOURCE_DIR}/../force-styles/tests)
  target_link_libraries(test_compute_pace PRIVATE lammps GTest::GMock)
  add_test(NAME ComputePACE COMMAND test_compute_pace)
  add_mpi_test(NAME ComputePACEMPI NUM_PROCS 4 COMMAND $<TARGET_FILE:test_compute_pace>)
endif()

if(PKG_REAXFF)
  add_executable(test_reaxff_output test_reaxff_output.cpp)
  target_link_libraries(test_reaxff_output PRIVATE lammps GTest::GMock)
  add_test(NAME ReaxFFOutput COMMAND test_reaxff_output)
  set_tests_properties(ReaxFFOutput PROPERTIES
                       ENVIRONMENT "LAMMPS_POTENTIALS=${LAMMPS_POTENTIALS_DIR}")
  add_kokkos_test(NAME ReaxFFOutput COMMAND test_reaxff_output
                  ENVIRONMENT "LAMMPS_POTENTIALS=${LAMMPS_POTENTIALS_DIR}")
endif()

if(PKG_REAXFF OR PKG_QEQ)
  add_executable(test_qeq_subgroup test_qeq_subgroup.cpp)
  target_link_libraries(test_qeq_subgroup PRIVATE lammps GTest::GMock)
  add_test(NAME QEqSubgroup COMMAND test_qeq_subgroup)
  add_kokkos_test(NAME QEqSubgroup COMMAND test_qeq_subgroup)
endif()

# buffer sizing of Comm::forward_comm(Pair *) and Comm::reverse_comm(Pair *)
# for per-atom widths set at run time with comm styles brick and tiled, with
# periodic self-exchange (one rank), with exchanges between ranks, with ranks
# that only send or only receive (two ranks), and through the KOKKOS host
# communication path
add_executable(test_comm_pair_buffers test_comm_pair_buffers.cpp)
target_link_libraries(test_comm_pair_buffers PRIVATE lammps GTest::GMock)
add_test(NAME CommPairBuffers COMMAND test_comm_pair_buffers)
add_kokkos_test(NAME CommPairBuffers COMMAND test_comm_pair_buffers)
add_mpi_test(NAME CommPairBuffersMPI2 NUM_PROCS 2 COMMAND $<TARGET_FILE:test_comm_pair_buffers>)
add_mpi_test(NAME CommPairBuffersMPI NUM_PROCS 4 COMMAND $<TARGET_FILE:test_comm_pair_buffers>)
# a rank that fails to reject an oversized request would wait forever for data
foreach(_test CommPairBuffersMPI2 CommPairBuffersMPI)
  if(TEST ${_test})
    set_tests_properties(${_test} PROPERTIES TIMEOUT 120)
  endif()
endforeach()

add_executable(test_mpi_load_balancing test_mpi_load_balancing.cpp)
target_link_libraries(test_mpi_load_balancing PRIVATE lammps GTest::GMock)
add_mpi_test(NAME MPILoadBalancing NUM_PROCS 4 COMMAND $<TARGET_FILE:test_mpi_load_balancing>)

if(PKG_SPIN)
  # spin length conservation and keywords of the fix nve/spin integrators,
  # in serial and with 4 MPI processes (error messages are checked in serial only)
  add_executable(test_fix_nve_spin test_fix_nve_spin.cpp)
  target_link_libraries(test_fix_nve_spin PRIVATE lammps GTest::GMock)
  add_test(NAME FixNVESpin COMMAND test_fix_nve_spin)
  set_tests_properties(FixNVESpin PROPERTIES LABELS "spin")
  add_mpi_test(NAME FixNVESpinNormMPI NUM_PROCS 4 COMMAND $<TARGET_FILE:test_fix_nve_spin>
               --gtest_filter=-FixNVESpinTest.InvalidSettings)
  if(TEST FixNVESpinNormMPI)
    set_tests_properties(FixNVESpinNormMPI PROPERTIES LABELS "mpi;spin")
  endif()

  add_executable(test_fix_nve_spin_mpi test_fix_nve_spin_mpi.cpp)
  target_link_libraries(test_fix_nve_spin_mpi PRIVATE lammps GTest::GMock)
  add_mpi_test(NAME FixNVESpinMPI NUM_PROCS 4 COMMAND $<TARGET_FILE:test_fix_nve_spin_mpi>)
  if(TEST FixNVESpinMPI)
    set_tests_properties(FixNVESpinMPI PROPERTIES LABELS "mpi;spin")
  endif()
endif()

add_executable(test_restart_settings test_restart_settings.cpp)
target_link_libraries(test_restart_settings PRIVATE lammps GTest::GMock)
add_test(NAME RestartSettings COMMAND test_restart_settings)
add_kokkos_test(NAME RestartSettings COMMAND test_restart_settings)

add_executable(test_input_validation test_input_validation.cpp)
target_link_libraries(test_input_validation PRIVATE lammps GTest::GMock)
add_test(NAME InputValidation COMMAND test_input_validation)
add_kokkos_test(NAME InputValidation COMMAND test_input_validation)

add_executable(test_press_langevin test_press_langevin.cpp)
target_link_libraries(test_press_langevin PRIVATE lammps GTest::GMock)
add_test(NAME PressLangevin COMMAND test_press_langevin)
# the long ideal gas runs test the sampling by the pistons. the KOKKOS version of
# the fix uses the same code for that, so skip them there: they are slow on GPUs
add_kokkos_test(NAME PressLangevin COMMAND test_press_langevin ENVIRONMENT "GTEST_FILTER=-*IdealGas*")

# Regression tests for MC pre_exchange fixes with changing boxes.
if(PKG_MC)
  add_executable(test_mc_box_change test_mc_box_change.cpp)
  target_link_libraries(test_mc_box_change PRIVATE lammps GTest::GMock)
  add_test(NAME MCBoxChange COMMAND test_mc_box_change)
  add_mpi_test(NAME MCBoxChangeMPI NUM_PROCS 4 COMMAND $<TARGET_FILE:test_mc_box_change>)
endif()
