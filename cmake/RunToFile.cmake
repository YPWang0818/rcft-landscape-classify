# cmake -DOUTPUT=<file> -DPYTHON=<python3> -DSCRIPT=<script.py> -DINPUTS=<a|b|...> -P RunToFile.cmake
# Runs `PYTHON SCRIPT INPUTS...` and writes its standard output to OUTPUT (rewritten only when it changed).
# INPUTS is '|'-separated: a ';'-list would be split into separate arguments on the way here.
string(REPLACE "|" ";" INPUTS "${INPUTS}")
execute_process(
  COMMAND "${PYTHON}" "${SCRIPT}" ${INPUTS}
  OUTPUT_VARIABLE out
  RESULT_VARIABLE rc)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "${SCRIPT} failed (${rc})")
endif()
file(WRITE "${OUTPUT}.tmp" "${out}")
execute_process(COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${OUTPUT}.tmp" "${OUTPUT}")
file(REMOVE "${OUTPUT}.tmp")
