# niceops_route on a problem with no baseline whose middle of the ranges fly() refuses (it misses a fix's
# speed): the search runs, finds a route, and names that refusal among its unflyable candidates.
#   -DROUTE -DOUT
file(REMOVE_RECURSE ${OUT})
execute_process(COMMAND ${ROUTE} tests/data/route_problem_unflyable_middle.json -o ${OUT} --
    -d databases/B407_fixed_load_factor.nod -v databases/B407.json --no-spectral -L warn
  RESULT_VARIABLE status OUTPUT_QUIET)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "niceops_route failed (${status})")
endif()
if(NOT EXISTS ${OUT}/route_1.json)
  message(FATAL_ERROR "no route was found")
endif()
file(READ ${OUT}/report.json report)
if(NOT report MATCHES "unflyable: misses a fix's speed")
  message(FATAL_ERROR "no candidate missed a fix's speed: the problem no longer tests this")
endif()
