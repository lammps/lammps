#! /bin/bash

REL_TOL=5e-8
REL_TOL_GPU=1e-7
REL_TOL_NVT=0.005 # "bc -l" does not take scientific notation, unlike awk, so use decimal notation
UNITS=lj
# Set to true by passing serial=, hip=, and/or cuda= (cmake preset files) on the command line
SERIAL_TEST_FLAG=false
HIP_TEST_FLAG=false
CUDA_TEST_FLAG=false
CMAKEDIR_KK_SERIAL=
CMAKEDIR_KK_HIP=
CMAKEDIR_KK_CUDA=

LMPDIR="$(cd ../../../.. && pwd)"
SRCDIR=$LMPDIR/src

DAY=$(grep -e 'LAMMPS_VERSION' $SRCDIR/version.h | awk '{print $3}' | sed 's/"//g') 
MONTH=$(grep -e 'LAMMPS_VERSION' $SRCDIR/version.h | awk '{print $4}' | sed 's/"//g') 
YEAR=$(grep -e 'LAMMPS_VERSION' $SRCDIR/version.h | awk '{print $5}' | sed 's/"//g') 
DATE=$DAY$MONTH$YEAR

BUILDDIR_KK_SERIAL=$LMPDIR/buildtest/oxdnaKK_Serial
BUILDDIR_KK_HIP=$LMPDIR/buildtest/oxdnaKK_HIP
BUILDDIR_KK_CUDA=$LMPDIR/buildtest/oxdnaKK_CUDA

FUNCTIONS_FILE=$LMPDIR/examples/PACKAGES/cgdna/examples/test_KOKKOS_functions.sh
if [ ! -f "$FUNCTIONS_FILE" ]; then
  echo "# Missing functions file: $FUNCTIONS_FILE"
  exit 1
fi
source "$FUNCTIONS_FILE"

if [[ $# -ge 1 ]] && [[ $1 = run ]]; then

  USAGE='# Supported form: ./test_KOKKOS.sh run [serial=CMAKE_FILE] [hip=CMAKE_FILE] [cuda=CMAKE_FILE]'
  shift
  for arg in "$@"; do
    case "$arg" in
      serial=?*) CMAKEDIR_KK_SERIAL="$(realpath "${arg#serial=}")"; SERIAL_TEST_FLAG=true ;;
      hip=?*)    CMAKEDIR_KK_HIP="$(realpath "${arg#hip=}")";       HIP_TEST_FLAG=true ;;
      cuda=?*)   CMAKEDIR_KK_CUDA="$(realpath "${arg#cuda=}")";     CUDA_TEST_FLAG=true ;;
      *)
        echo "# Unknown run option: $arg"
        echo "$USAGE"
        exit 1
        ;;
    esac
  done

  if [ "$SERIAL_TEST_FLAG" != true ] && [ "$HIP_TEST_FLAG" != true ] && [ "$CUDA_TEST_FLAG" != true ]; then
    echo '# At least one of serial=, hip=, or cuda= must be provided'
    echo "$USAGE"
    exit 1
  fi

  if [ $UNITS = lj ]; then 
    EXDIR=$LMPDIR/examples/PACKAGES/cgdna/examples/lj_units
    echo '# Running tests with lj units' | tee -a $EXDIR/test_KOKKOS.$DATE.log

  else
    echo '# oxDNA KOKKOS does not support real units'
    echo '# Choose 'lj' units only for KOKKOS tests'
    exit 1

  fi

  cd $EXDIR

###################################################################################################
  # Start building the KOKKOS executables
  
  if [ "$SERIAL_TEST_FLAG" = true ]; then
    echo '######################################################' | tee -a $EXDIR/test_KOKKOS.$DATE.log
    echo '# KOKKOS - Serial Only Build' | tee -a $EXDIR/test_KOKKOS.$DATE.log
    echo '######################################################' | tee -a $EXDIR/test_KOKKOS.$DATE.log
    echo '# Compiling executable in' $BUILDDIR_KK_SERIAL | tee -a $EXDIR/test_KOKKOS.$DATE.log
    mkdir -p $BUILDDIR_KK_SERIAL
    cd $BUILDDIR_KK_SERIAL
    # rm -rf $BUILDDIR_KK_SERIAL # TOGGLE FOR CLEAN BUILD
    cmake ../../cmake -C "$CMAKEDIR_KK_SERIAL" | tee -a $EXDIR/test_KOKKOS.$DATE.log
    cmake --build . -j 8 | tee -a $EXDIR/test_KOKKOS.$DATE.log

  else
    echo '# Skipping Serial build (serial= not provided)' | tee -a $EXDIR/test_KOKKOS.$DATE.log
  fi

  if [ "$HIP_TEST_FLAG" = true ]; then
    echo '######################################################' | tee -a $EXDIR/test_KOKKOS.$DATE.log
    echo '# KOKKOS - HIP Build' | tee -a $EXDIR/test_KOKKOS.$DATE.log
    echo '######################################################' | tee -a $EXDIR/test_KOKKOS.$DATE.log
    echo '# Compiling executable in' $BUILDDIR_KK_HIP | tee -a $EXDIR/test_KOKKOS.$DATE.log
    mkdir -p $BUILDDIR_KK_HIP
    cd $BUILDDIR_KK_HIP
    # rm -rf $BUILDDIR_KK_HIP # TOGGLE FOR CLEAN BUILD
    cmake ../../cmake -C "$CMAKEDIR_KK_HIP" -DKOKKOS_PREC=double -DKOKKOS_LAYOUT=default | tee -a $EXDIR/test_KOKKOS.$DATE.log
    cmake --build . -j 8 | tee -a $EXDIR/test_KOKKOS.$DATE.log
  else
    echo '# Skipping HIP build (hip= not provided)' | tee -a $EXDIR/test_KOKKOS.$DATE.log
  fi

  if [ "$CUDA_TEST_FLAG" = true ]; then
    echo '######################################################' | tee -a $EXDIR/test_KOKKOS.$DATE.log
    echo '# KOKKOS - CUDA Build' | tee -a $EXDIR/test_KOKKOS.$DATE.log
    echo '######################################################' | tee -a $EXDIR/test_KOKKOS.$DATE.log
    echo '# Compiling executable in' $BUILDDIR_KK_CUDA | tee -a $EXDIR/test_KOKKOS.$DATE.log
    mkdir -p $BUILDDIR_KK_CUDA
    cd $BUILDDIR_KK_CUDA
    # rm -rf $BUILDDIR_KK_CUDA # TOGGLE FOR CLEAN BUILD
    cmake ../../cmake -C "$CMAKEDIR_KK_CUDA" -DKOKKOS_PREC=double -DKOKKOS_LAYOUT=default | tee -a $EXDIR/test_KOKKOS.$DATE.log
    cmake --build . -j 8 | tee -a $EXDIR/test_KOKKOS.$DATE.log
  else
    echo '# Skipping CUDA build (cuda= not provided)' | tee -a $EXDIR/test_KOKKOS.$DATE.log
  fi

  #exit 1 # DEBUG

###################################################################################################
  # Start running the KOKKOS tests

  echo | tee -a $EXDIR/test_KOKKOS.$DATE.log
  echo '######################################################' | tee -a $EXDIR/test_KOKKOS.$DATE.log
  echo '# Starting Tests' | tee -a $EXDIR/test_KOKKOS.$DATE.log
  echo '######################################################' | tee -a $EXDIR/test_KOKKOS.$DATE.log
  echo | tee -a $EXDIR/test_KOKKOS.$DATE.log

  run_nve_case "oxDNA duplex1 NVE test" "oxDNA/duplex1" "in.duplex1" "data.duplex1" "duplex1" "standard"
  run_nve_case "oxDNA duplex2 NVE test" "oxDNA/duplex2" "in.duplex2" "data.duplex2" "duplex2" "standard"
  run_nve_case "oxDNA potential file NVE test" "oxDNA/potential_file" "in.duplex1" "data.duplex1" "duplex1" "standard" "" "oxdna_lj.cgdna" "oxdna_real.cgdna"
  run_nve_case "oxDNA2 duplex1 NVE test" "oxDNA2/duplex1" "in.duplex1" "data.duplex1" "duplex1" "standard"
  run_nve_case "oxDNA2 duplex2 NVE test" "oxDNA2/duplex2" "in.duplex2" "data.duplex2" "duplex2" "standard"
  run_nve_case "oxDNA2 duplex3 NVE test" "oxDNA2/duplex3" "in.duplex3" "data.duplex3" "duplex3" "standard"
  run_nve_case "oxDNA2 dsring NVE test" "oxDNA2/dsring" "in.dsring" "data.dsring" "dsring" "standard"
  run_nve_case "oxDNA2 potential file NVE test" "oxDNA2/potential_file" "in.duplex1" "data.duplex1" "duplex1" "standard" "" "oxdna2_lj.cgdna" "oxdna2_real.cgdna"
  run_nve_case "oxDNA3 duplex2 / potential file NVE test" "oxDNA3/duplex2" "in.duplex2" "data.duplex2" "duplex2" "extended" "oxdna3_lj.cgdna"
  run_oxdna3_nvt_case
  run_nve_case "oxRNA2 duplex2 NVE test" "oxRNA2/duplex2" "in.duplex2" "data.duplex2" "duplex2" "standard"
  run_nve_case "oxRNA2 potential file NVE test" "oxRNA2/potential_file" "in.duplex2" "data.duplex2" "duplex2" "standard" "" "oxrna2_lj.cgdna" "oxrna2_real.cgdna"

 ######################################################

  echo | tee -a $EXDIR/test_KOKKOS.$DATE.log
  echo '# Finished All Tests' | tee -a $EXDIR/test_KOKKOS.$DATE.log
  echo | tee -a $EXDIR/test_KOKKOS.$DATE.log
  echo '# Done' | tee -a $EXDIR/test_KOKKOS.$DATE.log

elif [ $# -eq 1 ] && [ $1 = clean ]; then

  if [ $UNITS = lj ]; then 
    EXDIR=$LMPDIR/examples/PACKAGES/cgdna/examples/lj_units

  else
    echo '# oxDNA KOKKOS only supports 'lj' units'
    echo '# Choose 'lj' units only for KOKKOS tests'
    exit 1

  fi

  echo '# Deleting test directories'
  rm -rf $EXDIR/oxDNA/duplex1/test
  rm -rf $EXDIR/oxDNA/duplex2/test
  rm -rf $EXDIR/oxDNA/potential_file/test
  rm -rf $EXDIR/oxDNA2/duplex1/test
  rm -rf $EXDIR/oxDNA2/duplex2/test
  rm -rf $EXDIR/oxDNA2/duplex3/test
  rm -rf $EXDIR/oxDNA2/dsring/test
  rm -rf $EXDIR/oxDNA2/potential_file/test
  rm -rf $EXDIR/oxDNA3/duplex2/test
  rm -rf $EXDIR/oxDNA3/unique_bp/test
  rm -rf $EXDIR/oxRNA2/duplex2/test
  rm -rf $EXDIR/oxRNA2/potential_file/test
  rm -rf $EXDIR/test_KOKKOS.$DATE.log
  echo '# Done'
  
else 
  echo '# Usage:'
  echo '# ./test_KOKKOS.sh run [serial=CMAKE_FILE] [hip=CMAKE_FILE] [cuda=CMAKE_FILE]'
  echo '#   ... to run test suite; FILE is the cmake preset for each build'
  echo '# ./test_KOKKOS.sh clean ... to delete test directories'
  
fi
