# cmake -DSOURCE_DIR=<repo> -DGEN_DIR=<dir> [-DGIT=<git>] -P BuildStamps.cmake
# Run at every build; each header is rewritten only when its content changes, so nothing recompiles
# needlessly.
#   voa_version.h   VOA_VERSION = `git describe --always --dirty --tags` of SOURCE_DIR, else "unknown"
#   charlib_hash.h  VOA_CHARLIB_HASH = the first 16 hex digits of the sha256 of the concatenation of
#                   every file under lib/charlib, lib/core and data/charlib in byte-sorted path order
#                   (the key of the on-disk character cache: it changes whenever that code or data does)

set(version "unknown")
if(GIT)
  execute_process(
    COMMAND "${GIT}" -C "${SOURCE_DIR}" describe --always --dirty --tags
    OUTPUT_VARIABLE v OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE rc ERROR_QUIET)
  # only when SOURCE_DIR is the top of its own checkout (not a directory inside some other repository)
  execute_process(
    COMMAND "${GIT}" -C "${SOURCE_DIR}" rev-parse --show-toplevel
    OUTPUT_VARIABLE top OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE rc2 ERROR_QUIET)
  if(rc EQUAL 0 AND rc2 EQUAL 0 AND NOT v STREQUAL "")
    file(REAL_PATH "${top}" top)
    file(REAL_PATH "${SOURCE_DIR}" src)
    if(top STREQUAL src)
      set(version "${v}")
    endif()
  endif()
endif()

set(files)
foreach(dir lib/charlib lib/core data/charlib)
  file(GLOB_RECURSE f LIST_DIRECTORIES false "${SOURCE_DIR}/${dir}/*")
  list(APPEND files ${f})
endforeach()
list(SORT files)  # byte order, as `LC_ALL=C sort`
file(MAKE_DIRECTORY "${GEN_DIR}")
set(cat "${GEN_DIR}/charlib_hash.input")
file(REMOVE "${cat}")
execute_process(COMMAND "${CMAKE_COMMAND}" -E cat ${files} OUTPUT_FILE "${cat}" RESULT_VARIABLE rc)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "charlib hash: cannot read the sources")
endif()
file(SHA256 "${cat}" hash)
file(REMOVE "${cat}")
string(SUBSTRING "${hash}" 0 16 hash)

foreach(pair "voa_version.h|#define VOA_VERSION \"${version}\"" "charlib_hash.h|#define VOA_CHARLIB_HASH \"${hash}\"")
  string(FIND "${pair}" "|" bar)
  string(SUBSTRING "${pair}" 0 ${bar} name)
  math(EXPR bar "${bar} + 1")
  string(SUBSTRING "${pair}" ${bar} -1 line)
  set(path "${GEN_DIR}/${name}")
  set(old "")
  if(EXISTS "${path}")
    file(READ "${path}" old)
  endif()
  if(NOT old STREQUAL "${line}\n")
    file(WRITE "${path}" "${line}\n")
  endif()
endforeach()
