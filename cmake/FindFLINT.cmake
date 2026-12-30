# FindFLINT: FLINT 3 (which contains Arb, Antic and Calcium).
#   FLINT::FLINT  libflint (flint/flint.h); depends on MPFR::MPFR and GMP::GMP
# Hints: pkg-config (flint), CMAKE_PREFIX_PATH, FLINT_ROOT.
include(FindPackageHandleStandardArgs)
include(CMakeFindDependencyMacro)
find_dependency(GMP)
find_dependency(MPFR)
find_package(PkgConfig QUIET)
if(PKG_CONFIG_FOUND)
  pkg_check_modules(PC_FLINT QUIET flint)
endif()

find_path(FLINT_INCLUDE_DIR flint/flint.h HINTS ${PC_FLINT_INCLUDEDIR} ${PC_FLINT_INCLUDE_DIRS})
find_library(FLINT_LIBRARY NAMES flint HINTS ${PC_FLINT_LIBDIR} ${PC_FLINT_LIBRARY_DIRS})

set(FLINT_VERSION ${PC_FLINT_VERSION})
if(NOT FLINT_VERSION AND FLINT_INCLUDE_DIR AND EXISTS "${FLINT_INCLUDE_DIR}/flint/flint.h")
  file(STRINGS "${FLINT_INCLUDE_DIR}/flint/flint.h" _flint_v REGEX "^#define __FLINT_VERSION(_MINOR|_PATCHLEVEL)?[ \t]+[0-9]+")
  string(REGEX REPLACE ".*__FLINT_VERSION[ \t]+([0-9]+).*" "\\1" _major "${_flint_v}")
  string(REGEX REPLACE ".*__FLINT_VERSION_MINOR[ \t]+([0-9]+).*" "\\1" _minor "${_flint_v}")
  string(REGEX REPLACE ".*__FLINT_VERSION_PATCHLEVEL[ \t]+([0-9]+).*" "\\1" _patch "${_flint_v}")
  set(FLINT_VERSION "${_major}.${_minor}.${_patch}")
endif()

find_package_handle_standard_args(FLINT
  REQUIRED_VARS FLINT_LIBRARY FLINT_INCLUDE_DIR
  VERSION_VAR FLINT_VERSION)

if(FLINT_FOUND AND NOT TARGET FLINT::FLINT)
  add_library(FLINT::FLINT UNKNOWN IMPORTED)
  set_target_properties(FLINT::FLINT PROPERTIES
    IMPORTED_LOCATION "${FLINT_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${FLINT_INCLUDE_DIR}"
    INTERFACE_LINK_LIBRARIES "MPFR::MPFR;GMP::GMP")
endif()
mark_as_advanced(FLINT_INCLUDE_DIR FLINT_LIBRARY)
