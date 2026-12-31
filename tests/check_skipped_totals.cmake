# A trajectory skipped part way through its observers leaves the run's totals as
# they were.  The second track's last history file cannot be written (a folder
# stands at its name), so its other observers have been added when it fails.
# cmake -DNICEOPS=<program> -DOUT=<folder> -P tests/check_skipped_totals.cmake,
# from the source root.
cmake_minimum_required(VERSION 3.19)

file(REMOVE_RECURSE "${OUT}")
file(MAKE_DIRECTORY "${OUT}/h_197405AC_i15.csv")
set(run -d databases/B407_fixed_load_factor.nod -v databases/B407.json --humidity 20 --gridstep 2500 -j 1
  -L warn -l "${OUT}/log" -t tracks/S-76D/197421AC.csv)
execute_process(COMMAND "${NICEOPS}" ${run} -o "${OUT}/one.csv" -D "${OUT}/one_dnl.csv"
  --lamax_file "${OUT}/one_lamax.csv" --coverage_file "${OUT}/one_coverage.csv" RESULT_VARIABLE status
  ERROR_VARIABLE summary)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "the run of one track failed (${status}): ${summary}")
endif()
execute_process(COMMAND "${NICEOPS}" ${run} -t tracks/S-76D/197405AC.csv -i "${OUT}/h"
  -o "${OUT}/a.csv" -o "${OUT}/b.csv" -D "${OUT}/two_dnl.csv" --lamax_file "${OUT}/two_lamax.csv"
  --coverage_file "${OUT}/two_coverage.csv" RESULT_VARIABLE status ERROR_VARIABLE summary)
if(NOT status EQUAL 1 OR NOT summary MATCHES "Skipping tracks/S-76D/197405AC.csv: Unable to open file")
  message(FATAL_ERROR "expected the second track to be skipped, got ${status}: ${summary}")
endif()
foreach(metric dnl lamax coverage)
  execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files "${OUT}/one_${metric}.csv" "${OUT}/two_${metric}.csv"
    RESULT_VARIABLE differ)
  if(differ)
    message(FATAL_ERROR "the skipped track moved the ${metric} total")
  endif()
endforeach()
