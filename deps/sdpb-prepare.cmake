# cmake -DSRC=<third_party/sdpb> -DDST=<copy> -DPIN=<commit> -DALLOW_UNPINNED=<bool> -DGIT=<git> -P sdpb-prepare.cmake
# Copies the SDPB submodule into the build tree, after checking that it is at the pinned commit.
if(NOT EXISTS "${SRC}/wscript")
  message(FATAL_ERROR "${SRC} is empty: run `git submodule update --init third_party/sdpb`")
endif()

execute_process(COMMAND "${GIT}" -C "${SRC}" rev-parse HEAD
  OUTPUT_VARIABLE head OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE rc ERROR_QUIET)
execute_process(COMMAND "${GIT}" -C "${SRC}" rev-parse --show-toplevel
  OUTPUT_VARIABLE top OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE rc2 ERROR_QUIET)
set(is_checkout FALSE)
if(rc EQUAL 0 AND rc2 EQUAL 0)
  file(REAL_PATH "${top}" top)
  file(REAL_PATH "${SRC}" src_real)
  if(top STREQUAL src_real)
    set(is_checkout TRUE)
  endif()
endif()
if(is_checkout)
  if(NOT head STREQUAL PIN)
    if(ALLOW_UNPINNED)
      message(WARNING "third_party/sdpb is at ${head}, deps/versions.cmake pins ${PIN}")
    else()
      message(FATAL_ERROR "third_party/sdpb is at ${head}, deps/versions.cmake pins ${PIN}: "
        "run `git submodule update third_party/sdpb` (or set RLC_SDPB_ALLOW_UNPINNED=ON)")
    endif()
  endif()
  execute_process(COMMAND "${GIT}" -C "${SRC}" status --porcelain --untracked-files=no
    OUTPUT_VARIABLE dirty OUTPUT_STRIP_TRAILING_WHITESPACE)
  if(dirty)
    message(WARNING "third_party/sdpb has local modifications:\n${dirty}")
  endif()
else()
  message(WARNING "${SRC} is not a git checkout; cannot verify that it is SDPB ${PIN}")
endif()

file(REMOVE_RECURSE "${DST}")
file(COPY "${SRC}/" DESTINATION "${DST}"
  PATTERN ".git" EXCLUDE
  PATTERN ".lock-waf*" EXCLUDE
  PATTERN ".waf*-*" EXCLUDE
  PATTERN "build" EXCLUDE)

# SDPB's wscript runs `git describe --tags --always --dirty`: a one-commit repository tagged with the
# short pin makes it report the pin.
string(SUBSTRING "${PIN}" 0 8 short)
foreach(cmd
    "init;-q"
    "-c;user.name=rlc;-c;user.email=rlc@localhost;-c;commit.gpgsign=false;commit;-q;--allow-empty;-m;SDPB ${PIN}"
    "-c;tag.gpgsign=false;tag;${short}")
  execute_process(COMMAND "${GIT}" ${cmd} WORKING_DIRECTORY "${DST}" RESULT_VARIABLE rc)
  if(NOT rc EQUAL 0)
    message(FATAL_ERROR "git ${cmd} failed in ${DST}")
  endif()
endforeach()
