# niceops_route on ranges past the Be206L3 database's top speed, after a climb at more than the takeoff power: the
# route is returned, and warned of on stderr and in the report, though the search silences niceops's own
# warnings.  The count is niceops's own for the route's track.
#   -DROUTE -DNICEOPS -DOUT
cmake_minimum_required(VERSION 3.19)

set(args -d databases/Be206L3_fixed_load_factor.nod -v databases/Be206L3.json --no-spectral -L warn)
file(REMOVE_RECURSE ${OUT})
execute_process(COMMAND ${ROUTE} tests/data/route_problem_outside.json -o ${OUT} -- ${args}
  RESULT_VARIABLE status OUTPUT_QUIET ERROR_VARIABLE err)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "niceops_route failed (${status}): ${err}")
endif()
if(NOT err MATCHES "Route 1: ([0-9]+) of ([0-9]+) states are outside the source database's range \\(advance ratio ([0-9]+)")
  message(FATAL_ERROR "no warning of the clamped states: ${err}")
endif()
set(clamped ${CMAKE_MATCH_3})
set(states ${CMAKE_MATCH_2})
if(NOT err MATCHES "Route 1 needs up to 1\\.[0-9]+ of the vehicle's takeoff power")
  message(FATAL_ERROR "no warning of the power: ${err}")
endif()
file(READ ${OUT}/report.json report)
string(JSON warned LENGTH "${report}" finalists 0 warnings)
string(JSON counted GET "${report}" finalists 0 source_coverage advance_ratio_clamped)
string(JSON power GET "${report}" finalists 0 power of_takeoff)
if(warned LESS 2 OR NOT counted EQUAL clamped OR NOT power GREATER 1)
  message(FATAL_ERROR "the report has ${warned} warnings, ${counted} states clamped and ${power} of takeoff power")
endif()
execute_process(COMMAND ${NICEOPS} ${args} -t ${OUT}/route_1.csv -b ${OUT}/scratch/points.csv --origin 40 -75
    --ground_elevation 0 -o ${OUT}/plain_LAE.csv RESULT_VARIABLE status OUTPUT_QUIET ERROR_VARIABLE err)
if(NOT status EQUAL 0 OR NOT err MATCHES "advance ratio ${clamped}, .* of ${states} states")
  message(FATAL_ERROR "niceops's own count for the track is not ${clamped} of ${states} (${status}): ${err}")
endif()
