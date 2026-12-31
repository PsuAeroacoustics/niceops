# Every script the tests run with cmake -P sets its policies (cmake_minimum_required): without that CMake 3
# reads it under its oldest ones, where IN_LIST is no operator and a quoted name in if() is a variable.
# cmake -P tests/check_scripts.cmake, from the source root.
cmake_minimum_required(VERSION 3.19)

file(GLOB scripts tests/*.cmake)
list(FILTER scripts EXCLUDE REGEX "/extended\\.cmake$") # included by CMakeLists.txt, whose policies it has
list(LENGTH scripts count)
if(count LESS 5)
  message(FATAL_ERROR "found ${count} scripts: run from the source root")
endif()
set(faults "")
foreach(script ${scripts})
  file(STRINGS ${script} minimum REGEX "^cmake_minimum_required\\(")
  if(NOT minimum)
    string(APPEND faults "${script} has no cmake_minimum_required\n")
  endif()
endforeach()
if(faults)
  message(FATAL_ERROR "${faults}")
endif()
message(STATUS "${count} scripts")
