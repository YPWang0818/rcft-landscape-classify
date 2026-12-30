# cmake -DSRC=<sdpb copy, built> -DPREFIX=<prefix> -DPYTHON=<python3> -DSCRIPT=<sdpb-config.py>
#       -DMPI_C_COMPILER=<mpicc> -DMPI_CXX_COMPILER=<mpicxx> -P sdpb-install.cmake
# Installs SDPB's embedding libraries and headers and writes the CMake package SDPB::SDPB.
set(libs sdp_solve pmp2sdp_lib pmp sdpb_util)
foreach(l IN LISTS libs)
  if(NOT EXISTS "${SRC}/build/lib${l}.a")
    message(FATAL_ERROR "${SRC}/build/lib${l}.a was not built")
  endif()
  file(INSTALL "${SRC}/build/lib${l}.a" DESTINATION "${PREFIX}/lib/sdpb")
endforeach()
file(REMOVE_RECURSE "${PREFIX}/include/sdpb")
file(INSTALL "${SRC}/src/" DESTINATION "${PREFIX}/include/sdpb"
  FILES_MATCHING PATTERN "*.hxx" PATTERN "*.hpp" PATTERN "*.h")
execute_process(
  COMMAND "${PYTHON}" "${SCRIPT}" "${SRC}" "${PREFIX}" "${MPI_C_COMPILER}" "${MPI_CXX_COMPILER}"
  RESULT_VARIABLE rc)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "sdpb-config.py failed")
endif()
