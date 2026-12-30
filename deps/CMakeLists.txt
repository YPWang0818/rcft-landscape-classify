# Dependency superbuild: the pinned libraries of deps/versions.cmake, installed into one prefix
# (RLC_DEPS_PREFIX, default <build>/prefix) that the project then finds through CMAKE_PREFIX_PATH.
#
#   HiGHS      static LP solver (always)
#   RapidJSON  headers                                        \
#   Elemental  MPI dense linear algebra (mpicc/mpicxx)         } only with RLC_DEPS_SDPB=ON
#   SDPB       third_party/sdpb, waf --libs-only, + SDPBConfig.cmake
#
# Taken from the system (apt, conda, ...): an MPI with mpicc/mpicxx, GMP (+gmpxx), MPFR, FLINT 3,
# Boost (program_options, serialization), OpenBLAS (with LAPACK), METIS, a Fortran compiler (only
# Elemental's configure checks need it), Python 3, git.
#
# Standalone:  cmake -S deps -B build/deps && cmake --build build/deps
# or from the top level:  cmake --preset deps && cmake --build --preset deps
cmake_minimum_required(VERSION 3.21)
project(rlc-deps LANGUAGES C CXX)

include(ExternalProject)
include(ProcessorCount)
include("${CMAKE_CURRENT_LIST_DIR}/versions.cmake")
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_LIST_DIR}/../cmake")
set(RLC_SOURCE_ROOT "${CMAKE_CURRENT_LIST_DIR}/..")
file(REAL_PATH "${RLC_SOURCE_ROOT}" RLC_SOURCE_ROOT)

set(RLC_DEPS_PREFIX "${CMAKE_BINARY_DIR}/prefix" CACHE PATH "Install prefix of the pinned dependencies")
option(RLC_DEPS_SDPB "Also build RapidJSON, Elemental and SDPB (needed for voa-sdpb)" ON)

# Parallel jobs of each dependency build: the cores, but at most one per 2 GiB of memory (Elemental
# and SDPB translation units take up to ~2 GiB each). The dependencies are built one after another.
ProcessorCount(_ncpu)
cmake_host_system_information(RESULT _mem_mib QUERY TOTAL_PHYSICAL_MEMORY)
math(EXPR _mem_jobs "${_mem_mib} / 2048")
set(_jobs ${_ncpu})
if(_mem_jobs LESS _jobs)
  set(_jobs ${_mem_jobs})
endif()
if(_jobs LESS 1)
  set(_jobs 1)
endif()
set(RLC_DEPS_JOBS ${_jobs} CACHE STRING "Parallel jobs within each dependency build")

find_package(Python3 REQUIRED COMPONENTS Interpreter)
set(_common_cmake_args
  -DCMAKE_INSTALL_PREFIX=${RLC_DEPS_PREFIX}
  -DCMAKE_INSTALL_LIBDIR=lib
  -DCMAKE_BUILD_TYPE=Release
  -DCMAKE_PREFIX_PATH=${CMAKE_PREFIX_PATH})

# ---------------------------------------------------------------- HiGHS
ExternalProject_Add(highs
  URL "${RLC_HIGHS_URL}"
  URL_HASH SHA256=${RLC_HIGHS_SHA256}
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE
  CMAKE_ARGS ${_common_cmake_args}
    -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER} -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
    -DBUILD_SHARED_LIBS=OFF -DFAST_BUILD=ON -DBUILD_TESTING=OFF -DCMAKE_POSITION_INDEPENDENT_CODE=ON
  BUILD_COMMAND ${CMAKE_COMMAND} --build <BINARY_DIR> -j ${RLC_DEPS_JOBS}
  INSTALL_COMMAND ${CMAKE_COMMAND} --install <BINARY_DIR>)

if(NOT RLC_DEPS_SDPB)
  return()
endif()

# ---------------------------------------------------------------- RapidJSON (headers)
ExternalProject_Add(rapidjson
  URL "${RLC_RAPIDJSON_URL}"
  URL_HASH SHA256=${RLC_RAPIDJSON_SHA256}
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE
  CONFIGURE_COMMAND ""
  BUILD_COMMAND ""
  INSTALL_COMMAND ${CMAKE_COMMAND} -E copy_directory <SOURCE_DIR>/include/rapidjson ${RLC_DEPS_PREFIX}/include/rapidjson
  DEPENDS highs)

# ---------------------------------------------------------------- Elemental
find_program(RLC_MPICC NAMES mpicc DOC "MPI C compiler wrapper")
find_program(RLC_MPICXX NAMES mpicxx mpic++ DOC "MPI C++ compiler wrapper")
if(NOT RLC_MPICC OR NOT RLC_MPICXX)
  message(FATAL_ERROR "mpicc/mpicxx not found: install an MPI (e.g. libopenmpi-dev) or set RLC_MPICC/RLC_MPICXX")
endif()
# Elemental's configure enables Fortran and fails obscurely without a compiler
include(CheckLanguage)
check_language(Fortran)
if(NOT CMAKE_Fortran_COMPILER)
  message(FATAL_ERROR "Elemental's configure needs a Fortran compiler (gfortran)")
endif()
find_package(GMP REQUIRED)
find_package(MPFR REQUIRED)
find_package(FLINT 3.0 REQUIRED)
if(NOT GMP_GMPXX_FOUND)
  message(FATAL_ERROR "gmpxx (GMP's C++ interface) not found")
endif()
find_library(RLC_OPENBLAS NAMES openblas DOC "OpenBLAS (BLAS + LAPACK) for Elemental and SDPB")
if(NOT RLC_OPENBLAS)
  message(FATAL_ERROR "OpenBLAS not found (libopenblas-dev / conda openblas); or set RLC_OPENBLAS")
endif()
set(RLC_MATH_LIBS "${RLC_OPENBLAS}" CACHE STRING "BLAS/LAPACK libraries for Elemental (its MATH_LIBS)")

ExternalProject_Add(elemental
  GIT_REPOSITORY "${RLC_ELEMENTAL_REPOSITORY}"
  GIT_TAG ${RLC_ELEMENTAL_COMMIT}
  GIT_PROGRESS FALSE
  UPDATE_COMMAND ""
  CMAKE_ARGS ${_common_cmake_args}
    -DCMAKE_C_COMPILER=${RLC_MPICC} -DCMAKE_CXX_COMPILER=${RLC_MPICXX}
    -DCMAKE_POLICY_VERSION_MINIMUM=3.5
    -DMATH_LIBS=${RLC_MATH_LIBS}
    -DGMP_INCLUDES=${GMP_INCLUDE_DIR} -DGMP_LIBRARIES=${GMP_LIBRARY}
    -DGMPXX_INCLUDES=${GMPXX_INCLUDE_DIR} -DGMPXX_LIBRARIES=${GMPXX_LIBRARY}
    -DMPFR_INCLUDES=${MPFR_INCLUDE_DIR} -DMPFR_LIBRARIES=${MPFR_LIBRARY}
    # METIS from the system; never download an unpinned copy
    -DEL_PREVENT_METIS_DOWNLOAD=ON -DEL_PREVENT_PARMETIS_DOWNLOAD=ON
    -DEL_EXAMPLES=OFF -DEL_TESTS=OFF -DEL_EXPERIMENTAL=OFF -DINSTALL_PYTHON_PACKAGE=OFF
  BUILD_COMMAND ${CMAKE_COMMAND} --build <BINARY_DIR> -j ${RLC_DEPS_JOBS}
  INSTALL_COMMAND ${CMAKE_COMMAND} --install <BINARY_DIR>
  DEPENDS rapidjson)

# ---------------------------------------------------------------- SDPB
# The submodule is copied into the build tree (waf writes into its source directory), checked against
# the pin, and given a one-commit git repository tagged with the short pin so that SDPB's
# `git describe` reports it. Configured with --libs-only: only the four embedding libraries.
find_package(Git REQUIRED)
set(RLC_DEPS_SYSTEM_PREFIX "" CACHE PATH
  "Prefix holding GMP, MPFR, FLINT, Boost and OpenBLAS for SDPB's waf configure (e.g. $CONDA_PREFIX); empty: compiler defaults")
option(RLC_SDPB_ALLOW_UNPINNED "Build third_party/sdpb even when it is not at the pinned commit" OFF)
set(_sdpb_src "${CMAKE_BINARY_DIR}/sdpb-src")
set(_waf_flags --libs-only --elemental-dir=${RLC_DEPS_PREFIX} --rapidjson-dir=${RLC_DEPS_PREFIX})
if(RLC_DEPS_SYSTEM_PREFIX)
  foreach(p boost gmpxx mpfr flint cblas)
    list(APPEND _waf_flags --${p}-dir=${RLC_DEPS_SYSTEM_PREFIX})
  endforeach()
endif()
set(SDPB_WAF_EXTRA_FLAGS "" CACHE STRING "Extra options for SDPB's `waf configure` (a ;-list)")
list(APPEND _waf_flags ${SDPB_WAF_EXTRA_FLAGS})
string(SUBSTRING "${RLC_SDPB_COMMIT}" 0 8 _sdpb_short)

ExternalProject_Add(sdpb
  SOURCE_DIR "${_sdpb_src}"
  DOWNLOAD_COMMAND ${CMAKE_COMMAND}
    -DSRC=${RLC_SOURCE_ROOT}/third_party/sdpb -DDST=${_sdpb_src} -DPIN=${RLC_SDPB_COMMIT}
    -DALLOW_UNPINNED=${RLC_SDPB_ALLOW_UNPINNED} -DGIT=${GIT_EXECUTABLE}
    -P ${CMAKE_CURRENT_LIST_DIR}/sdpb-prepare.cmake
  UPDATE_COMMAND ""
  BUILD_IN_SOURCE TRUE
  CONFIGURE_COMMAND ${CMAKE_COMMAND} -E env CC=${RLC_MPICC} CXX=${RLC_MPICXX} "CXXFLAGS=-O2 -fPIC"
    PYTHONDONTWRITEBYTECODE=1 ${Python3_EXECUTABLE} ./waf configure ${_waf_flags}
  BUILD_COMMAND ${CMAKE_COMMAND} -E env PYTHONDONTWRITEBYTECODE=1
    ${Python3_EXECUTABLE} ./waf build -j ${RLC_DEPS_JOBS} --targets=sdp_solve,pmp2sdp_lib,pmp,sdpb_util
  INSTALL_COMMAND ${CMAKE_COMMAND} -DSRC=<SOURCE_DIR> -DPREFIX=${RLC_DEPS_PREFIX}
    -DPYTHON=${Python3_EXECUTABLE} -DSCRIPT=${CMAKE_CURRENT_LIST_DIR}/sdpb-config.py
    -DMPI_CXX_COMPILER=${RLC_MPICXX} -DMPI_C_COMPILER=${RLC_MPICC}
    -P ${CMAKE_CURRENT_LIST_DIR}/sdpb-install.cmake
  DEPENDS elemental)
