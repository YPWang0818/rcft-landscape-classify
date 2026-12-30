# rcft-landscape-classify: the C++ engine (static libraries in lib/, programs in src/).
#
# Pinned dependencies (HiGHS, and for the SDP solver child voa-sdpb: Elemental, RapidJSON, SDPB) are
# built once by the superbuild in deps/ (`cmake --preset deps`, or -DRLC_DEPS_ONLY=ON); the project
# finds them through CMAKE_PREFIX_PATH. See CMakePresets.json for the standard configurations.
cmake_minimum_required(VERSION 3.21)
project(rcft-landscape-classify VERSION 1.1.0 LANGUAGES C CXX)

option(RLC_DEPS_ONLY "Configure the dependency superbuild of deps/ instead of the project" OFF)
if(RLC_DEPS_ONLY)
  add_subdirectory(deps)
  return()
endif()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(GNUInstallDirs)

set(RLC_WITH_SDPB AUTO CACHE STRING "Build voa-sdpb, the SDPB child process (ON, OFF, AUTO = when SDPB is found)")
set_property(CACHE RLC_WITH_SDPB PROPERTY STRINGS AUTO ON OFF)
option(RLC_SANITIZE "Instrument with AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
option(RLC_BUILD_TESTS "Build the unit (and, with voa-sdpb, golden) tests" ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type" FORCE)
endif()
set(CMAKE_CXX_EXTENSIONS OFF)
# build/<preset>/bin/<prog>, build/<preset>/lib/libvoa_<name>.a
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/bin")
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/lib")
# installed binaries keep the paths of the shared libraries they were linked against (deps prefix, conda)
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)

# ---------------------------------------------------------------- dependencies
find_package(Python3 REQUIRED COMPONENTS Interpreter)
find_package(Git QUIET)
find_package(Threads REQUIRED)
find_package(GMP REQUIRED)
find_package(MPFR REQUIRED)
find_package(FLINT 3.0 REQUIRED)
find_package(BZip2 REQUIRED)
find_package(ZSTD REQUIRED)
find_package(highs CONFIG QUIET)  # static HiGHS from the deps prefix
if(NOT highs_FOUND)
  message(FATAL_ERROR "HiGHS not found: build the pinned dependencies first "
    "(cmake --preset deps && cmake --build --preset deps, or the deps-highs preset) and put their "
    "prefix on CMAKE_PREFIX_PATH (the presets do)")
endif()

if(RLC_WITH_SDPB STREQUAL "AUTO")
  find_package(SDPB CONFIG QUIET)
elseif(RLC_WITH_SDPB)
  find_package(SDPB CONFIG REQUIRED)
endif()
if(SDPB_FOUND)
  set(RLC_BUILD_VOA_SDPB ON)
  message(STATUS "voa-sdpb: ON (SDPB ${SDPB_VERSION_STRING} from ${SDPB_DIR})")
else()
  set(RLC_BUILD_VOA_SDPB OFF)
  message(STATUS "voa-sdpb: OFF (RLC_WITH_SDPB=${RLC_WITH_SDPB}; the golden tests need it)")
endif()

# ---------------------------------------------------------------- common flags
add_library(rlc_flags INTERFACE)
target_compile_features(rlc_flags INTERFACE cxx_std_20)
# release = RelWithDebInfo (-O2 -g -DNDEBUG); Debug gets no optimisation and full debug information
target_compile_options(rlc_flags INTERFACE
  -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wno-sign-conversion
  "$<$<CONFIG:Debug>:-O0;-g3;-fno-omit-frame-pointer>")
set(RLC_GEN_DIR "${CMAKE_CURRENT_BINARY_DIR}/gen")
target_include_directories(rlc_flags INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/lib" "${RLC_GEN_DIR}")
target_include_directories(rlc_flags SYSTEM INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/third_party")
if(RLC_SANITIZE)
  set(RLC_SANITIZER_FLAGS -fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer)
  target_compile_options(rlc_flags INTERFACE ${RLC_SANITIZER_FLAGS})
  target_link_options(rlc_flags INTERFACE ${RLC_SANITIZER_FLAGS})
endif()

# SQLite amalgamation: always optimised, never instrumented, fixed compile-time options.
add_library(rlc_sqlite3 STATIC third_party/sqlite3/sqlite3.c)
target_include_directories(rlc_sqlite3 SYSTEM INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/third_party")
target_compile_definitions(rlc_sqlite3 PRIVATE
  SQLITE_THREADSAFE=1 SQLITE_DEFAULT_WAL_SYNCHRONOUS=1 SQLITE_OMIT_LOAD_EXTENSION
  SQLITE_DEFAULT_FOREIGN_KEYS=1 SQLITE_DQS=0)
target_compile_options(rlc_sqlite3 PRIVATE -O2 -g)
set_target_properties(rlc_sqlite3 PROPERTIES OUTPUT_NAME voa_sqlite3 POSITION_INDEPENDENT_CODE ON)
target_link_libraries(rlc_sqlite3 PUBLIC Threads::Threads ${CMAKE_DL_LIBS} m)

# ---------------------------------------------------------------- generated headers
# schema/*.sql and data/charlib/*.json embedded as raw string literals: the binaries need no data files.
function(rlc_embed out script glob)
  file(GLOB inputs CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/${glob}")
  list(SORT inputs)
  string(JOIN "|" joined ${inputs})
  add_custom_command(
    OUTPUT "${RLC_GEN_DIR}/${out}"
    COMMAND "${CMAKE_COMMAND}" "-DOUTPUT=${RLC_GEN_DIR}/${out}" "-DPYTHON=${Python3_EXECUTABLE}"
            "-DSCRIPT=${CMAKE_CURRENT_SOURCE_DIR}/scripts/${script}" "-DINPUTS=${joined}"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/RunToFile.cmake"
    DEPENDS ${inputs} "${CMAKE_CURRENT_SOURCE_DIR}/scripts/${script}" "${CMAKE_CURRENT_SOURCE_DIR}/cmake/RunToFile.cmake"
    COMMENT "Generating ${out}"
    VERBATIM)
endfunction()
rlc_embed(schema_sql.hpp embed-sql.py "schema/*.sql")
rlc_embed(charlib_data.hpp embed-data.py "data/charlib/*.json")
# data/voa/*.json likewise: what is known about VOAs beyond their constructions (identities between constructions,
# decisions on character vectors with several VOAs). Read by lib/charlib/naming.cpp and by voa-admin; not part of the
# charlib hash (cmake/BuildStamps.cmake): recording an identity or a decision changes no character.
rlc_embed(voa_data.hpp embed-data.py "data/voa/*.json")
add_custom_target(rlc_voa_data DEPENDS "${RLC_GEN_DIR}/voa_data.hpp")

# Version string and charlib cache key, refreshed at every build (cmake/BuildStamps.cmake).
add_custom_target(rlc_stamps
  COMMAND "${CMAKE_COMMAND}" "-DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}" "-DGEN_DIR=${RLC_GEN_DIR}"
          "-DGIT=${GIT_EXECUTABLE}" -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/BuildStamps.cmake"
  BYPRODUCTS "${RLC_GEN_DIR}/voa_version.h" "${RLC_GEN_DIR}/charlib_hash.h"
  COMMENT "Updating version and charlib hash"
  VERBATIM)

# ---------------------------------------------------------------- libraries
# lib/<name>/ -> static library rlc_<name> (output libvoa_<name>.a); headers are included as "<name>/x.hpp".
function(rlc_library name)
  cmake_parse_arguments(A "" "" "DEPS;PRIVATE_DEPS;EXTRA_SOURCES" ${ARGN})
  file(GLOB srcs CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/lib/${name}/*.cpp")
  add_library(rlc_${name} STATIC ${srcs} ${A_EXTRA_SOURCES})
  set_target_properties(rlc_${name} PROPERTIES OUTPUT_NAME voa_${name})
  target_link_libraries(rlc_${name} PUBLIC rlc_flags ${A_DEPS} PRIVATE ${A_PRIVATE_DEPS})
endfunction()

# The include graph is acyclic; each library lists the libraries whose headers it includes.
rlc_library(core      DEPS FLINT::FLINT)
rlc_library(blocks    PRIVATE_DEPS BZip2::BZip2 ZSTD::ZSTD)
rlc_library(vvmf      DEPS rlc_core)
rlc_library(engine    DEPS rlc_core Threads::Threads PRIVATE_DEPS rlc_sqlite3
                      EXTRA_SOURCES "${RLC_GEN_DIR}/schema_sql.hpp")
rlc_library(lp        DEPS rlc_core PRIVATE_DEPS highs::highs)
rlc_library(charlib   DEPS rlc_core rlc_vvmf EXTRA_SOURCES "${RLC_GEN_DIR}/charlib_data.hpp")
rlc_library(sdp       DEPS rlc_core rlc_vvmf Threads::Threads)
rlc_library(mlde      DEPS rlc_vvmf)
rlc_library(catalogue DEPS rlc_charlib rlc_core rlc_engine rlc_vvmf)
rlc_library(rh        DEPS rlc_catalogue rlc_lp rlc_sdp rlc_vvmf)
rlc_library(polar     DEPS rlc_rh rlc_sdp rlc_vvmf)
rlc_library(exclude   DEPS rlc_catalogue rlc_charlib rlc_core rlc_engine rlc_lp rlc_vvmf)
rlc_library(ident     DEPS rlc_catalogue rlc_charlib rlc_core rlc_engine)

add_dependencies(rlc_core rlc_stamps)
add_dependencies(rlc_charlib rlc_stamps rlc_voa_data)
set_source_files_properties(lib/core/version.cpp PROPERTIES
  COMPILE_OPTIONS "-include;${RLC_GEN_DIR}/voa_version.h"
  OBJECT_DEPENDS "${RLC_GEN_DIR}/voa_version.h")
set_source_files_properties(lib/charlib/charlib.cpp PROPERTIES OBJECT_DEPENDS "${RLC_GEN_DIR}/charlib_hash.h")

# per-file flags: very long embedded literals; the character core uses __int128
set_source_files_properties(
  lib/charlib/kind_catalogue.cpp lib/charlib/kind_manual.cpp lib/charlib/kind_basic.cpp
  PROPERTIES COMPILE_OPTIONS -Wno-overlength-strings)
file(GLOB RLC_INT128_SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/lib/charlib/native_*.cpp")
list(APPEND RLC_INT128_SOURCES lib/charlib/kind_affine.cpp lib/charlib/lattice.cpp lib/charlib/branching.cpp
  lib/charlib/e16.cpp lib/charlib/inner_orbifold.cpp)
set_source_files_properties(${RLC_INT128_SOURCES} PROPERTIES COMPILE_OPTIONS -Wno-pedantic)

# ---------------------------------------------------------------- programs
# src/<prog>/*.cpp -> bin/<prog>
function(rlc_program name)
  file(GLOB srcs CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/${name}/*.cpp")
  add_executable(${name} ${srcs})
  target_link_libraries(${name} PRIVATE rlc_flags ${ARGN})
  install(TARGETS ${name} RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/src/${name}/defaults.yaml")
    install(FILES "src/${name}/defaults.yaml"
            DESTINATION "${CMAKE_INSTALL_DATADIR}/${PROJECT_NAME}/defaults" RENAME "${name}.yaml")
  endif()
endfunction()

rlc_program(character-exclude         rlc_core rlc_engine rlc_exclude)
rlc_program(mlde-extensions           rlc_core rlc_engine rlc_mlde rlc_vvmf)
rlc_program(polar-char-sdp            rlc_catalogue rlc_core rlc_engine rlc_polar rlc_rh rlc_vvmf)
rlc_program(rh-polar-char-sdp         rlc_catalogue rlc_core rlc_engine rlc_rh rlc_vvmf)
rlc_program(simple-voa-identification rlc_core rlc_engine rlc_ident)
rlc_program(voa-sleep                 rlc_engine)
rlc_program(voa-admin                 rlc_blocks rlc_catalogue rlc_charlib rlc_core rlc_engine rlc_exclude
                                      rlc_ident rlc_mlde rlc_polar rlc_rh rlc_vvmf)
add_dependencies(voa-admin rlc_voa_data)  # src/voa-admin/{same_characters,voas}.cpp include voa_data.hpp

# voa-sdpb: the SDPB child process (C++17, compiled against SDPB's headers; MPI singleton).
if(RLC_BUILD_VOA_SDPB)
  add_executable(voa-sdpb src/voa-sdpb/main.cpp src/voa-sdpb/shim/sdpb_wrapper.cxx)
  set_target_properties(voa-sdpb PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
  target_include_directories(voa-sdpb PRIVATE src/voa-sdpb)
  target_include_directories(voa-sdpb SYSTEM PRIVATE third_party)
  target_compile_options(voa-sdpb PRIVATE -Wall)
  if(RLC_SANITIZE)
    target_compile_options(voa-sdpb PRIVATE ${RLC_SANITIZER_FLAGS})
    target_link_options(voa-sdpb PRIVATE ${RLC_SANITIZER_FLAGS})
  endif()
  target_link_libraries(voa-sdpb PRIVATE SDPB::SDPB Threads::Threads)
  install(TARGETS voa-sdpb RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  # Elemental's shared libraries from the deps prefix go along, so the installed tree does not
  # depend on the build directory
  option(RLC_INSTALL_SDPB_RUNTIME "Install the shared libraries of the deps prefix that voa-sdpb needs" ON)
  if(RLC_INSTALL_SDPB_RUNTIME)
    # (their own RUNPATH, which names the deps prefix, is replaced by $ORIGIN)
    foreach(lib IN LISTS SDPB_RUNTIME_LIBRARIES)
      get_filename_component(name "${lib}" NAME)
      install(CODE "
        set(_dir \"\${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}\")
        file(INSTALL DESTINATION \"\${_dir}\" TYPE SHARED_LIBRARY FOLLOW_SYMLINK_CHAIN FILES \"${lib}\")
        file(REAL_PATH \"\$ENV{DESTDIR}\${_dir}/${name}\" _file)
        file(RPATH_SET FILE \"\${_file}\" NEW_RPATH \"$ORIGIN\")")
    endforeach()
    set_target_properties(voa-sdpb PROPERTIES INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
  endif()
endif()

# ---------------------------------------------------------------- tests
if(RLC_BUILD_TESTS)
  enable_testing()
  set(RLC_ALL_LIBS rlc_blocks rlc_catalogue rlc_charlib rlc_core rlc_engine rlc_exclude rlc_ident rlc_lp
      rlc_mlde rlc_polar rlc_rh rlc_sdp rlc_vvmf)
  # Runtime environment of every test: fixtures, sanitizer options, one BLAS/OpenMP thread per process.
  set(RLC_TEST_ENV
    "VOA_GOLDEN_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/golden"
    "UBSAN_OPTIONS=print_stacktrace=1"
    "OPENBLAS_NUM_THREADS=1" "OMP_NUM_THREADS=1" "HWLOC_COMPONENTS=-gl")

  file(GLOB RLC_UNIT_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/tests/unit/*.cpp")
  add_executable(unit-tests ${RLC_UNIT_SOURCES})
  target_link_libraries(unit-tests PRIVATE rlc_flags ${RLC_ALL_LIBS})
  # GCC >= 13 flags `const T& x = f("name")` (a reference into a registry, the temporary is the
  # argument) as possibly dangling: a known false positive
  target_compile_options(unit-tests PRIVATE
    "$<$<AND:$<CXX_COMPILER_ID:GNU>,$<VERSION_GREATER_EQUAL:$<CXX_COMPILER_VERSION>,13>>:-Wno-dangling-reference>")
  # one CTest test per source file (doctest --source-file filter), so `ctest -j` runs them in parallel
  foreach(src IN LISTS RLC_UNIT_SOURCES)
    get_filename_component(stem "${src}" NAME_WE)
    if(stem STREQUAL "main")
      continue()
    endif()
    add_test(NAME unit.${stem} COMMAND unit-tests "--source-file=*/${stem}.cpp" --no-intro=true
             WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
    set_tests_properties(unit.${stem} PROPERTIES LABELS unit ENVIRONMENT "${RLC_TEST_ENV};ASAN_OPTIONS=detect_leaks=1;LSAN_OPTIONS=suppressions=${CMAKE_CURRENT_SOURCE_DIR}/tests/asan.supp")
  endforeach()

  # Golden tests replay recorded SDPB solves through the real voa-sdpb.
  if(RLC_BUILD_VOA_SDPB)
    file(GLOB RLC_GOLDEN_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/tests/golden/*.cpp")
    add_executable(golden-tests ${RLC_GOLDEN_SOURCES} tests/unit/main.cpp)
    target_link_libraries(golden-tests PRIVATE rlc_flags ${RLC_ALL_LIBS} MPFR::MPFR Threads::Threads)
    add_dependencies(golden-tests voa-sdpb)
    add_test(NAME golden COMMAND golden-tests --no-intro=true WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
    set_tests_properties(golden PROPERTIES LABELS golden TIMEOUT 3600
      ENVIRONMENT "${RLC_TEST_ENV};ASAN_OPTIONS=detect_leaks=0;VOA_SDPB=$<TARGET_FILE:voa-sdpb>")
  endif()

  # Python tests of scripts/ (label scripts): one test per file of tests/scripts, with a Python that has pytest and
  # pyyaml (requirements.txt; -DRLC_TEST_PYTHON=... to choose it).
  set(RLC_TEST_PYTHON "${Python3_EXECUTABLE}" CACHE FILEPATH "Python with pytest and pyyaml, for tests/scripts and tests/e2e")
  execute_process(COMMAND "${RLC_TEST_PYTHON}" -c "import pytest, yaml" RESULT_VARIABLE _rlc_no_pytest OUTPUT_QUIET ERROR_QUIET)
  set(RLC_SCRIPT_ENV "${RLC_TEST_ENV};VOA_ADMIN=$<TARGET_FILE:voa-admin>;PYTHON=${RLC_TEST_PYTHON}")
  if(_rlc_no_pytest EQUAL 0)
    file(GLOB RLC_SCRIPT_TESTS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/tests/scripts/test_*.py")
    foreach(t IN LISTS RLC_SCRIPT_TESTS)
      get_filename_component(stem "${t}" NAME_WE)
      add_test(NAME scripts.${stem} COMMAND "${RLC_TEST_PYTHON}" -m pytest -q -p no:cacheprovider "${t}"
               WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
      set_tests_properties(scripts.${stem} PROPERTIES LABELS scripts TIMEOUT 1800 ENVIRONMENT "${RLC_SCRIPT_ENV}")
    endforeach()
  else()
    message(STATUS "tests/scripts and tests/e2e: ${RLC_TEST_PYTHON} lacks pytest or pyyaml (set RLC_TEST_PYTHON); not registered")
  endif()

  # End-to-end tests (labels smoke and e2e; the test presets release / debug / no-sdpb run only unit, golden and scripts:
  # `ctest --preset smoke`, `ctest --preset e2e`, or `ctest --test-dir build/release -L smoke`). The smoke test runs the
  # whole pipeline in ${CMAKE_BINARY_DIR}/e2e-smoke; the e2e tests reuse that work directory (a CTest fixture: selecting
  # an e2e test runs the smoke test first).
  set(RLC_BIN_DIR "$<TARGET_FILE_DIR:voa-admin>")
  add_test(NAME e2e.engine-faults COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/e2e/engine-faults.sh" "${RLC_BIN_DIR}")
  set_tests_properties(e2e.engine-faults PROPERTIES LABELS e2e TIMEOUT 600 ENVIRONMENT "${RLC_TEST_ENV}")
  if(RLC_BUILD_VOA_SDPB AND _rlc_no_pytest EQUAL 0)
    set(RLC_SMOKE_WORK "${CMAKE_BINARY_DIR}/e2e-smoke")
    add_test(NAME smoke COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/e2e/smoke.sh" "${RLC_SMOKE_WORK}")
    set_tests_properties(smoke PROPERTIES LABELS smoke TIMEOUT 7200 FIXTURES_SETUP rlc_smoke_work RESOURCE_LOCK rlc_cpu
      ENVIRONMENT "${RLC_SCRIPT_ENV};BIN=${RLC_BIN_DIR}")
    foreach(t rcft-merge rcft-seed rh-resume polar-resume exclude-regression)
      add_test(NAME e2e.${t} COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/e2e/${t}.sh" "${RLC_SMOKE_WORK}")
    endforeach()
    add_test(NAME e2e.vvmf-space-once COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/e2e/vvmf-space-once.sh" "${RLC_SMOKE_WORK}/db/mtc.json")
    add_test(NAME e2e.voa-names COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/e2e/voa-names.sh" "${RLC_SMOKE_WORK}/db/rcft.db"
             "${RLC_SMOKE_WORK}/db/catalogue/current.db" "${RLC_SMOKE_WORK}/voa-names")
    foreach(t rcft-merge rcft-seed rh-resume polar-resume exclude-regression vvmf-space-once voa-names)
      set_tests_properties(e2e.${t} PROPERTIES LABELS e2e TIMEOUT 3600 FIXTURES_REQUIRED rlc_smoke_work
        ENVIRONMENT "${RLC_SCRIPT_ENV};BIN=${RLC_BIN_DIR}")
    endforeach()
    set_tests_properties(e2e.rh-resume e2e.polar-resume PROPERTIES RESOURCE_LOCK rlc_cpu)
  endif()
endif()
