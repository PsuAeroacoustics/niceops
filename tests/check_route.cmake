# niceops_route end to end: a short search on the synthetic problem, then its first finalist re-flown by
# niceops_procedure from its procedure file, and scored by niceops at the points: the track and the levels
# are the route tool's byte for byte (the search's scores are niceops's own, not a proxy).
#   -DROUTE -DPROCEDURE -DNICEOPS -DOUT
cmake_minimum_required(VERSION 3.19)

set(args -d databases/B407_fixed_load_factor.nod -v databases/B407.json --no-spectral -L warn)
file(REMOVE_RECURSE ${OUT})
execute_process(COMMAND ${ROUTE} tests/data/route_problem.json -o ${OUT} -- ${args} RESULT_VARIABLE status)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "niceops_route failed (${status})")
endif()
foreach(f report.json route_1.json route_1.csv route_1_points.csv route_1_LAE.csv)
  if(NOT EXISTS ${OUT}/${f})
    message(FATAL_ERROR "niceops_route wrote no ${f}")
  endif()
endforeach()
execute_process(COMMAND ${PROCEDURE} ${OUT}/route_1.json -o ${OUT}/refly.csv RESULT_VARIABLE status OUTPUT_QUIET)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "niceops_procedure could not re-fly route_1.json")
endif()
execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files ${OUT}/refly.csv ${OUT}/route_1.csv RESULT_VARIABLE differ)
if(differ)
  message(FATAL_ERROR "route_1.json re-flown is not route_1.csv")
endif()
# The landing site of tests/data/route_problem.json is the frame's origin.
execute_process(COMMAND ${NICEOPS} ${args} -t ${OUT}/refly.csv -b ${OUT}/scratch/points.csv --origin 40 -75
    --ground_elevation 0 -o ${OUT}/refly_LAE.csv RESULT_VARIABLE status OUTPUT_QUIET)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "niceops could not score the re-flown track")
endif()
execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files ${OUT}/refly_LAE.csv ${OUT}/route_1_LAE.csv RESULT_VARIABLE differ)
if(differ)
  message(FATAL_ERROR "niceops's levels for the re-flown route are not the route tool's")
endif()
# Each finalist's published version reports its search on the publishing grid.
file(READ ${OUT}/report.json report)
if(NOT report MATCHES "\"grid_candidates\"" OR NOT report MATCHES "\"nearest_values_feasible\"")
  message(FATAL_ERROR "the report gives no publishing-grid search")
endif()
# The published routes stay in the ranges, whose approach angle ends at 9 degrees, where both finalists sit.
string(JSON finalists LENGTH ${report} finalists)
math(EXPR last "${finalists} - 1")
foreach(i RANGE ${last})
  string(JSON angle GET ${report} finalists ${i} published design approach_angle_deg)
  if(angle GREATER 9.000001)
    message(FATAL_ERROR "finalist ${i} is published at ${angle} degrees, past the range's 9")
  endif()
endforeach()
